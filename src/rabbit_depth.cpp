// rabbit_depth.cpp — summarize per-contig coverage depth from sorted BAM files.

#include <cassert>
#include <charconv>
#include <chrono>
#include <climits>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <sstream>
#include <stdexcept>

#include "rabbit_depth.h"
#include "rabbit_depth_fuse.h"
#include "impl/rb_fragment_depth.h"
#include "impl/rb_input_pool.h"
#include "impl/rb_threads.h"
#include "version.h"

#include "IOThreadBuffer.h"
#include "KseqReader.h"
#include "RunningStats.h"
#include "SafeOfstream.hpp"

#ifdef USE_RABBITBAM
// RabbitBAM parallel BAM reader: decompresses BGZF blocks of a single bam with
// a pool of worker threads, then hands back bam1_t records in file order via
// getBam1_t() — a drop-in for sam_read1() that removes the serial-decompress
// bottleneck of the depth stage. Record order is identical to sam_read1, so the
// emitted depth table is unchanged.
#include "BamReader.h"
#endif

ThreadBlocker tb;

static struct option long_options[] = {{"help", 0, 0, 0},
                                       {"outputDepth", 1, 0, 0},
                                       {"percentIdentity", 1, 0, 0},
                                       {"pairedContigs", 1, 0, 0},
                                       {"unmappedFastq", 1, 0, 0},
                                       {"referenceFasta", 1, 0, 0},
                                       {"shredLength", 1, 0, 0},
                                       {"shredDepth", 1, 0, 0},
                                       {"minContigLength", 1, 0, 0},
                                       {"minContigDepth", 1, 0, 0},
                                       {"minMapQual", 1, 0, 0},
                                       {"weightMapQual", 1, 0, 0},
                                       {"noIntraDepthVariance", 0, 0, 0},
                                       {"showDepth", 0, 0, 0},
                                       {"includeEdgeBases", 0, 0, 0},
                                       {"maxEdgeBases", 1, 0, 0},
                                       {"outputReadStats", 1, 0, 0},
                                       {"outputGC", 1, 0, 0},
                                       {"gcWindow", 1, 0, 0},
                                       {"outputKmers", 1, 0, 0},
                                       {"checkpoint", 0, 0, 0}};

void usage() {
  fprintf(
      stderr,
      "rabbit_depth %s %s\n"
      "Usage: rabbit_depth <options> sortedBam1 [ "
      "sortedBam2 ...]\n"
      "where options include:\n"
      "\t--outputDepth       arg  The file to put the contig by bam depth "
      "matrix (default: STDOUT)\n"
      "\t--checkpoint             The write checkpoints for every bam "
      "processed (default: off)\n"
      "\t--percentIdentity   arg  The minimum end-to-end %% identity of "
      "qualifying reads (default: 97)\n"
      "\t--pairedContigs     arg  The file to output the sparse matrix of "
      "contigs which paired reads span (default: none)\n"
      "\t--unmappedFastq     arg  The prefix to output unmapped reads from "
      "each bam file suffixed by 'bamfile.bam.fastq.gz'\n"
      "\t--noIntraDepthVariance   Do not include variance from mean depth "
      "along the contig\n"
      "\t--showDepth              Output a .depth file per bam for each contig "
      "base\n"
      "\t--minMapQual        arg  The minimum mapping quality necessary to "
      "count the read as mapped (default: 0)\n"
      "\t--weightMapQual     arg  Weight per-base depth based on the MQ of the "
      "read (i.e uniqueness) (default: 0.0 (disabled))\n"
      "\t--includeEdgeBases       When calculating depth & variance, include "
      "the 1-readlength edges (off by default)\n"
      "\t--maxEdgeBases           When calculating depth & variance, and not "
      "--includeEdgeBases, the maximum length (default:75)\n"
      "\t--referenceFasta    arg  The reference file.  (It must be the same "
      "fasta that bams used)\n"
      "\nOptions that require a --referenceFasta\n"
      "\t--outputGC          arg  The file to print the gc coverage histogram\n"
      "\t--gcWindow          arg  The sliding window size for GC calculations\n"
      "\t--outputReadStats   arg  The file to print the per read statistics\n"
      "\t--outputKmers       arg  The file to print the perfect kmer counts\n"
      "\nOptions to control shredding contigs that are under represented by "
      "the reads\n"
      "\t--shredLength       arg  The maximum length of the shreds\n"
      "\t--shredDepth        arg  The depth to generate overlapping shreds\n"
      "\t--minContigLength   arg  The mimimum length of contig to include for "
      "mapping and shredding\n"
      "\t--minContigDepth    arg  The minimum depth along contig at which to "
      "break the contig\n"
      "\n",
      RabbitBin_VERSION, RabbitBin_BUILD_DATE);
}

void abortMe(string msg) {
  cerr << msg << endl;
  exit(1);
}

bool file_exists(const string fname) {
  ifstream ifs(fname, std::ios_base::binary);
  return ifs.is_open();
}

string get_basename(const string fname) {
  string basename(fname);
  auto pos = basename.find_last_of('/');
  if (pos != string::npos)
    basename = basename.substr(pos + 1);
  pos = basename.find_last_of('.');
  if (pos != string::npos)
    basename = basename.substr(0, pos);
  return basename;
}

void printDepthTableHeader(ostream &of, const vector<string> &names,
                           bool intraDepthVariance) {
  of << "contigName\tcontigLen\ttotalAvgDepth";
  for (int bamIdx = 0; bamIdx < (int)names.size(); bamIdx++) {
    string shortName = get_basename(names[bamIdx]);
    of << "\t" << shortName;
    if (intraDepthVariance) {
      of << "\t" << shortName << "-var";
    }
  }
  of << "\n";
}

class ContigDepth {
public:
  int numSamples, contigLen;
  bool includeEdgeBases;
  int maxEdgeBases;
  double mean, variance;
  double weightedSum = 0.0;
  uint64_t totalCorrectedLength = 0;
  vector<double> means;
  vector<double> variances;
  ContigDepth() = default;
  ContigDepth(int numSamples, int contigLen, bool includeEdgeBases,
              int maxEdgeBases, bool intraDepthVariance)
      : numSamples(numSamples), contigLen(contigLen),
        includeEdgeBases(includeEdgeBases), maxEdgeBases(maxEdgeBases), mean{},
        variance{}, weightedSum{}, totalCorrectedLength{}, means{},
        variances{} {
    means.reserve(numSamples);
    if (intraDepthVariance)
      variances.resize(numSamples);
  }
  void addDepth(int averageReadSize, CountType &contigDepth) {
    if (!variances.empty())
      throw;
    auto correctedLen = getCorrectedLen(averageReadSize);
    totalCorrectedLength += correctedLen;
    double mean = contigDepth / correctedLen;
    if (mean < 0.0 || correctedLen < 0) {
      std::stringstream ss;
      ss << "WARNING: calculated a negative mean=" << mean
         << ". correctedLen=" << correctedLen << " contigDepth=" << contigDepth
         << "\nPlease report this BAM file to the RabbitBin maintainers\n";
      std::cerr << ss.str() << std::flush;
      contigDepth = 0;
      mean = 0;
    }
    if (mean > 1000000) {
      std::stringstream ss;
      ss << "WARNING: calculated a huge mean=" << mean
         << ". correctedLen=" << correctedLen << " contigDepth=" << contigDepth
         << "\nPlease report this BAM file to the RabbitBin maintainers\n";
      std::cerr << ss.str() << std::flush;
      contigDepth = 0;
      mean = 0;
    }

    weightedSum += mean * correctedLen;
    means.push_back(mean);
  }
  void addDepth(int averageReadSize, VarianceType &variance) {
    if (variances.empty())
      throw;
    auto correctedLen = getCorrectedLen(averageReadSize);
    if (variance.mean < 0.0 || variance.variance < 0.0 || correctedLen < 0) {
      std::stringstream ss;
      ss << "WARNING: received a negative mean=" << variance.mean
         << " or variance=" << variance.variance
         << ". correctedLen=" << correctedLen
         << "\nPlease report this BAM file to the RabbitBin maintainers\n";
      std::cerr << ss.str() << std::flush;
      variance.mean = 0;
      variance.variance = 0;
    }
    if (variance.mean > 1000000) {
      std::stringstream ss;
      ss << "WARNING: received a huge mean=" << variance.mean
         << " or variance=" << variance.variance
         << ". correctedLen=" << correctedLen
         << "\nPlease report this BAM file to the RabbitBin maintainers\n";
      std::cerr << ss.str() << std::flush;
      variance.mean = 0;
      variance.variance = 0;
    }
    totalCorrectedLength += correctedLen;
    variances[means.size()] = variance.variance;
    means.push_back(variance.mean);
    weightedSum += variance.mean * correctedLen;
  }
  int getCorrectedLen(int averageReadSize) {
    int x = 2 * std::min(maxEdgeBases, averageReadSize / 3);
    int correctedLen =
        (includeEdgeBases | (x >= contigLen)) ? contigLen : contigLen - x;
    assert(correctedLen > 0);
    return correctedLen;
  }
  double getTotalCorrectedDepth() const {
    double totalCorrectedDepth = 0.0;
    if (totalCorrectedLength > 0.0) {
      totalCorrectedDepth = weightedSum / totalCorrectedLength;
    }
    totalCorrectedDepth *= numSamples; // scale back up because we did not
                                       // divide by avgCorrectedLength
    return totalCorrectedDepth;
  }
  // Append "<float>" using snprintf("%g"), which is byte-identical to
  // ostream's `<< (float)x` (defaultfloat, precision 6) but avoids the C++
  // locale facet lookup that dominated the serial output tail (~2% of the
  // depth stage). The value is cast through float exactly as before.
  static void appendFloat(std::string &out, double v) {
    char b[64];
    int n = snprintf(b, sizeof(b), "%g", (double)(float)v);
    out.append(b, n);
  }
  static void appendInt(std::string &out, long v) {
    char b[24];
    auto r = std::to_chars(b, b + sizeof(b), v);
    out.append(b, r.ptr - b);
  }
  // Append one TSV row directly to a string buffer (no per-contig stringstream
  // allocation/copy). Output bytes are identical to the previous ostream path.
  bool printDepth(std::string &out, const char *name, float minContigDepth) {
    auto totalAverageDepth = getTotalCorrectedDepth();
    size_t namelen = strcspn(name, " \t");
    out.append(name, namelen);
    out.push_back('\t');
    appendInt(out, contigLen);
    out.push_back('\t');
    appendFloat(out, totalAverageDepth);
    for (int i = 0; i < numSamples; i++) {
      out.push_back('\t');
      appendFloat(out, means[i]);
      if (variances.size()) {
        out.push_back('\t');
        appendFloat(out, variances[i]);
      }
    }
    out.push_back('\n');
    return totalAverageDepth >= minContigDepth;
  }
};

void printDepthTable(ostream &of, const vector<string> &names,
                     bool intraDepthVariance, CountTypeMatrix &bamContigDepths,
                     const vector<int> &averageReadSize, float percentIdentity,
                     VarianceTypeMatrix &bamContigVariances,
                     bam_header_t *header, BoolVector &contigLengthPass,
                     BoolVector &contigDepthPass, float minContigDepth,
                     bool includeEdgeBases = false, int maxEdgeBases = 0) {

  printDepthTableHeader(of, names, intraDepthVariance);

  // Formatting ~240k rows × 40+ float fields is otherwise a serial tail. Split
  // the contig range into one CONTIGUOUS block per thread, format each block into
  // its own buffer, then emit buffers in order (preserves contig order exactly).
  const int32_t n = header->n_targets;
  const int nthreads = std::max(1, omp_get_max_threads());
  std::vector<std::string> chunks(nthreads);
#pragma omp parallel num_threads(nthreads)
  {
    const int tn = omp_get_thread_num();
    const int32_t lo = (int32_t)((int64_t)tn * n / nthreads);
    const int32_t hi = (int32_t)((int64_t)(tn + 1) * n / nthreads);
    std::string &buf = chunks[tn];
    buf.reserve((size_t)(hi - lo) * 24);
    for (int32_t contigIdx = lo; contigIdx < hi; contigIdx++) {
      if (!contigLengthPass[contigIdx])
        continue;
      int contigLen = header->target_len[contigIdx];
      ContigDepth contigDepth(names.size(), contigLen, includeEdgeBases,
                              maxEdgeBases, intraDepthVariance);
      for (int bamIdx = 0; bamIdx < (int)names.size(); bamIdx++) {
        if (intraDepthVariance)
          contigDepth.addDepth(averageReadSize[bamIdx],
                               bamContigVariances[bamIdx][contigIdx]);
        else
          contigDepth.addDepth(averageReadSize[bamIdx],
                               bamContigDepths[bamIdx].get()[contigIdx]);
      }
      contigDepthPass[contigIdx] =
          contigDepth.printDepth(buf, header->target_name[contigIdx],
                                 minContigDepth);
    }
  }
  for (int t = 0; t < nthreads; t++)
    of << chunks[t];
}

void printPairedContigs(ostream &of, const int numThreads,
                        std::vector<PairedCountTypeMatrix> &bamPairedContigs,
                        bam_header_t *header) {
  of << "contigIdx\tcontigIdxMate\tAvgCoverage\n";
  for (int32_t contigIdx = 0; contigIdx < header->n_targets; contigIdx++) {
    float len = header->target_len[contigIdx];
    PairedCountType sums;
    for (int threadNum = 0; threadNum < numThreads; threadNum++) {
      PairedCountTypeMatrix &pairedContigs = bamPairedContigs[threadNum];
      PairedCountType &pairedCounts = pairedContigs[contigIdx];
      if (pairedCounts.empty())
        continue;

      for (PairedCountType::const_iterator it = pairedCounts.begin();
           it != pairedCounts.end(); it++) {
        sums[it->first] += it->second;
      }
    }
    for (PairedCountType::const_iterator it = sums.begin(); it != sums.end();
         it++) {
      of << contigIdx << "\t" << it->first << "\t" << it->second / len << "\n";
    }
  }
}

int getGC(const char *seq, int len, bool isbam = false) {
  int count = 0, gc = 0;
  for (int i = 0; i < len; i++) {
    switch (isbam ? bam_nt16_rev_table[bam1_seqi((const uint8_t *)seq, i)]
                  : seq[i]) {
    case 'G':
    case 'C':
    case 'g':
    case 'c':
      gc++;
    case 'A':
    case 'T':
    case 'a':
    case 't':
      count++;
      break;
    }
  }
  if (count > 0) {
    return (int)((100.0 * (float)gc / (float)count) + 0.5);
  } else {
    return 0;
  }
}

int getGC(const bam1_t *b) {
  return getGC((const char *)bam1_seq(b), b->core.l_qseq, true);
}

ostream &writeReadStatsHeader(ostream &os) {
  ReadStatistics::writeHeader(os);
  os << "\tReadGC\tMappedGC\n";
  os.flush();
  return os;
}

ostream &writeReadStats(ostream &os, const bam1_t *b, ReadStatistics readstats,
                        const char *refseq, int refLen) {
  if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP || !readstats.isValid() ||
      refseq == NULL)
    return os;
  if (b->core.pos < 0 ||
      (int64_t)b->core.pos + (int64_t)readstats.alignlen > refLen) {
    warnMalformedBamRead(
        b, "skipping read-stats output because the aligned span is outside "
           "the reference sequence");
    return os;
  }

  stringstream &ss = IOThreadBuffer::getMyBuffer(os);
  readstats.write(ss) << "\t" << getGC(b) << "\t"
                      << getGC(refseq + b->core.pos, readstats.alignlen, false)
                      << "\n";

  return os;
}

void writeUnmapedFastqFile(BamFile &myBam, string unmappedFastqFile,
                           BamHeaderT header, BoolVector &contigLengthPass,
                           BoolVector &contigDepthPass,
                           gzipFileBufPtr &bamUnmappedFastqof,
                           NameBamMap &bamReadIds) {
  cerr << "Sequestering reads to unmappedFastq files for " << myBam.getBamFile()
       << endl;
  // write any reads from low depth contigs

  cerr << "Sequestering reads on low abundance contigs for "
       << myBam.getBamName() << endl;
  for (int32_t contigIdx = 0; contigIdx < header->n_targets; contigIdx++) {
    if (contigLengthPass[contigIdx] && (!contigDepthPass[contigIdx])) {
      // for each bam find and write all reads on these newly failed contigs

      ostream os(bamUnmappedFastqof.get());
      BamUtils::writeFastqByContig(os, bamReadIds, myBam, contigIdx);
    }
  }

  cerr << "Sequestering read mates not yet output for " << myBam.getBamName()
       << endl;
  // for each bam write all orphans...

  string name = unmappedFastqFile + "-" + myBam.getBamName() + "-single.fastq";
  {

    SafeOfstream singles(name.c_str());
    ostream pairs(bamUnmappedFastqof.get());
    BamUtils::writeFastqOrphans(pairs, singles, bamReadIds, myBam);
    cerr << "Closing pair and single unmaps for " << myBam.getBamName() << endl;
    // close the two files now
    bamUnmappedFastqof.reset();
    cerr << "Closed pair and single unmaps for " << myBam.getBamName() << endl;
  }
  struct stat filestatus;
  stat(name.c_str(), &filestatus);

  if (filestatus.st_size <= 20) {
    unlink(name.c_str());
  } else {
    cerr << "Additional orphaned reads are output as singles to: " << name
         << endl;
  }

  cerr << "Freeing up memory for " << myBam.getBamName() << endl;
  bamReadIds.clear();
}

// ── Contig-sharded parallel depth (plain depth case; means only) ────────────
// The per-bam consumer is serial, so with only num_bams files the box tops out
// at ~num_bams busy cores. Coordinate-sorted BAMs let us shard each file by
// contig (tid) range and process ranges concurrently: a contig's reads live
// entirely in one shard, so each shard owns a DISJOINT set of contigs and
// writes its own per-contig depth with no locks and no cross-shard merge.
//
// Profiling showed the per-read time was dominated by (a) the RabbitBAM reader's
// mutex contention and (b) calculateVarianceContig + the per-base depthCounts
// array — and RabbitBin never reads the variance columns. So this fast path:
//   • reads raw records via header-free hts_open + bam_read1 (no reader locks,
//     no re-parsing a potentially large @SQ header per shard),
//   • computes ONLY the scalar per-contig depth (one caldepth() pass per read;
//     caldepth's return value is independent of the per-base buffer, so the mean
//     is byte-identical to the serial path), and
//   • leaves the variance columns at 0 (RabbitBin ignores them; see
//     rb_env_depth_parse_var()).
// avgRead is fixed per bam (reads are fixed length here) so the edge trim — and
// thus the depth — matches the serial path exactly.
struct DepthShard {
  int      bamIdx;
  int32_t  lo, hi;     // contig (tid) range [lo, hi)
  uint64_t startVoff;  // BGZF virtual offset of first record in the range
  bool     hasData;
  // >0 → enable htslib multi-threaded BGZF decompression (bgzf_mt) on this
  // shard's handle. Used by the whole-file route: the shard spans every contig
  // (lo=0, hi=n_targets) and parallelises decode while parsing stays serial.
  // The default byte-range route leaves this at 0 because it already spreads
  // compressed ranges across workers.
  int      bgzfThreads = 0;
};

// Optional per-shard diagnostics for the fused BAM path.  A profile object is
// owned by exactly one OpenMP iteration, so the hot read loop only performs
// thread-local increments and never adds profiling atomics or locks.
struct DepthShardProfile {
  double openSeekMs = 0.0;
  double scanMs = 0.0;
  uint64_t records = 0;
  uint64_t accepted = 0;
  bool openOk = false;
  bool seekOk = false;
};

// ── SNV pileup helpers (feature #5) ─────────────────────────────────────────
// Accumulate one already-filtered read's aligned bases into a per-position
// 4-allele counter (A,C,G,T at index 0..3) for the current contig.  Walks the
// CIGAR exactly like caldepth's reference-coordinate bookkeeping but only needs
// the query bases (reference-free / consensus variant model).
static inline void snv_accumulate_read(const bam1_t *b, uint32_t *cnt,
                                       int32_t reflen, int minBaseQ) {
  const uint32_t *cigar = bam_get_cigar(b);
  const uint8_t *seq = bam_get_seq(b);
  const uint8_t *qual = bam_get_qual(b);
  const bool haveQual = (minBaseQ > 0) && qual && (qual[0] != 0xff);
  int32_t refpos = b->core.pos;
  int32_t seqpos = 0;
  const int ncig = b->core.n_cigar;
  for (int i = 0; i < ncig; ++i) {
    const int op = bam_cigar_op(cigar[i]);
    const int oplen = bam_cigar_oplen(cigar[i]);
    switch (op) {
    case BAM_CMATCH:
    case BAM_CEQUAL:
    case BAM_CDIFF:
      for (int j = 0; j < oplen; ++j) {
        const int32_t rp = refpos + j;
        if (rp < 0 || rp >= reflen)
          continue;
        if (haveQual && qual[seqpos + j] < minBaseQ)
          continue;
        const int base = seq_nt16_int[bam_seqi(seq, seqpos + j)]; // 0..3, 4=N
        if (base < 4)
          cnt[(size_t)rp * 4 + base]++;
      }
      refpos += oplen;
      seqpos += oplen;
      break;
    case BAM_CINS:
    case BAM_CSOFT_CLIP:
      seqpos += oplen;
      break;
    case BAM_CDEL:
    case BAM_CREF_SKIP:
      refpos += oplen;
      break;
    default: // hard clip / pad consume neither
      break;
    }
  }
}

// Reduce one contig's finished per-position pileup to the three SNV scalars and
// (optionally) the capped list of its most-covered polymorphic sites for strain
// resolution.  When sitesOut != nullptr we keep up to maxSites sites, preferring
// the deepest ones (most reliable allele frequencies).
static inline void snv_finalize_contig(const uint32_t *cnt, int32_t reflen,
                                       int minDepth, double minAf,
                                       SnvContigStat &out,
                                       std::vector<SnvSite> *sitesOut = nullptr,
                                       int maxSites = 0) {
  uint32_t covered = 0, nsnv = 0;
  double pisum = 0.0;
  for (int32_t p = 0; p < reflen; ++p) {
    const uint32_t *c = cnt + (size_t)p * 4;
    const uint32_t tot = c[0] + c[1] + c[2] + c[3];
    if (tot < (uint32_t)minDepth)
      continue;
    covered++;
    // Top-2 alleles (consensus + second) for orientation and freq.
    int a1 = 0;
    for (int a = 1; a < 4; ++a)
      if (c[a] > c[a1])
        a1 = a;
    int a2 = -1;
    for (int a = 0; a < 4; ++a)
      if (a != a1 && (a2 < 0 || c[a] > c[a2]))
        a2 = a;
    const uint32_t mx = c[a1];
    const uint32_t minor = tot - mx;
    const double invtot = 1.0 / (double)tot;
    double sumsq = 0.0;
    for (int a = 0; a < 4; ++a) {
      const double pa = c[a] * invtot;
      sumsq += pa * pa;
    }
    // Unbiased per-site nucleotide diversity: n/(n-1) * (1 - sum p_a^2).
    pisum += (tot > 1) ? ((double)tot / (tot - 1.0)) * (1.0 - sumsq) : 0.0;
    if ((double)minor * invtot >= minAf && minor >= 2) {
      nsnv++;
      if (sitesOut)
        sitesOut->push_back(SnvSite{(uint32_t)p, (uint8_t)a1, (uint8_t)a2,
                                    c[a2 < 0 ? a1 : a2], tot});
    }
  }
  out.covered = covered;
  out.nsnv = nsnv;
  out.pi_sum = pisum;
  // Cap: keep the deepest maxSites sites (partial sort by total descending).
  if (sitesOut && maxSites > 0 && (int)sitesOut->size() > maxSites) {
    std::nth_element(sitesOut->begin(), sitesOut->begin() + maxSites,
                     sitesOut->end(),
                     [](const SnvSite &x, const SnvSite &y) {
                       return x.total > y.total;
                     });
    sitesOut->resize(maxSites);
    std::sort(sitesOut->begin(), sitesOut->end(),
              [](const SnvSite &x, const SnvSite &y) { return x.pos < y.pos; });
  }
}

// Coalesce compressed input across BGZF blocks. The default hFILE buffer may
// be smaller than a compressed block, causing a header read and a payload read
// to become separate system calls for every block. A bounded batch of 16
// maximum-sized BGZF blocks amortises that cost without any device-specific
// settings. HTSlib retains ownership of buffering, seeks, decoding and CRCs;
// if resizing fails it keeps the existing buffer and reports a warning.
static htsFile *open_depth_bam(const std::string &path) {
  htsFile *fp = hts_open(path.c_str(), "rb");
  if (fp)
    hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, 16 * BGZF_MAX_BLOCK_SIZE);
  return fp;
}

static void process_depth_shard(const DepthShard &sh,
                                const std::string &bamPath,
                                const BamHeaderT &header,
                                CountType *contigDepths, float percentIdentity,
                                int maxEdgeBases, bool includeEdgeBases,
                                int avgRead, int minMapQual,
                                SnvContigStat *snvBam = nullptr,
                                int snvMinDepth = 5, double snvMinAf = 0.05,
                                int snvMinBaseQ = 0,
                                std::vector<SnvSite> *snvSitesBam = nullptr,
                                int snvMaxSites = 0,
                                const int32_t *tid2compact = nullptr,
                                CountType *contigDepthsU = nullptr, int dualQ = 0,
                                DepthShardProfile *profile = nullptr) {
  using ProfileClock = std::chrono::steady_clock;
  const auto openStart = profile ? ProfileClock::now()
                                 : ProfileClock::time_point{};
  if (!sh.hasData)
    return;
  htsFile *fp = open_depth_bam(bamPath);
  if (!fp) {
    if (profile)
      profile->openSeekMs = std::chrono::duration<double, std::milli>(
          ProfileClock::now() - openStart).count();
    return;
  }
  if (profile) profile->openOk = true;
  BGZF *bgzf = fp->fp.bgzf;
  // BAM-only route A: parallel-decompress this whole-file shard. Decode is the
  // bottleneck; record parsing below stays serial, so per-contig depth is
  // unchanged. No-op for byte-range shards (bgzfThreads == 0).
  if (sh.bgzfThreads > 0)
    bgzf_mt(bgzf, sh.bgzfThreads, 256);
  if (bgzf_seek(bgzf, (int64_t)sh.startVoff, SEEK_SET) < 0) {
    if (profile)
      profile->openSeekMs = std::chrono::duration<double, std::milli>(
          ProfileClock::now() - openStart).count();
    hts_close(fp);
    return;
  }
  if (profile) {
    profile->seekOk = true;
    profile->openSeekMs = std::chrono::duration<double, std::milli>(
        ProfileClock::now() - openStart).count();
  }
  const auto scanStart = profile ? ProfileClock::now()
                                 : ProfileClock::time_point{};
  bam1_t *b = bam_init1();
  DepthCounts none{};
  const int32_t n_targets = header->n_targets;
  const int edge = includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3);

  // SNV pileup state for the contig currently being scanned (reads are
  // coordinate-sorted and each tid lies entirely within one shard, so we only
  // ever hold ONE contig's per-position buffer per worker thread).
  std::vector<uint32_t> snvCnt;
  int32_t snvCurTid = -1, snvCurLen = 0;
  auto snvFlush = [&]() {
    if (snvBam && snvCurTid >= 0)
      snv_finalize_contig(snvCnt.data(), snvCurLen, snvMinDepth, snvMinAf,
                          snvBam[snvCurTid],
                          snvSitesBam ? &snvSitesBam[snvCurTid] : nullptr,
                          snvMaxSites);
  };

  while (bam_read1(bgzf, b) >= 0) {
    if (profile) ++profile->records;
    int32_t tid = b->core.tid;
    // Coordinate-sorted BAMs place records without a reference/position
    // (tid == -1) after every mapped record. Depth and SNV ignore those
    // records, so once the unmapped tail begins there can be no later
    // contribution from this shard.
    if (tid < 0)
      break;
    int32_t pos = b->core.pos;
    if (tid >= sh.hi)
      break;              // reached the next shard's contigs
    if (tid < sh.lo)
      continue;           // straggler from block-aligned seek, or unmapped(-1)
    // Compact mode: a read on a filtered-out contig contributes nothing to the
    // kept output, so skip it BEFORE the expensive caldepth (pct-id/CIGAR scan).
    if (tid2compact && tid2compact[tid] < 0)
      continue;
    if ((b->core.flag & BAM_FUNMAP) == 0 && (tid >= n_targets || pos < 0))
      continue;
    if ((b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
        (b->core.mtid < 0 || b->core.mtid >= n_targets))
      continue;
    if (BamNameTrackingChooser::unsupportedRead(b))
      continue;
    if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP || b->core.qual < minMapQual)
      continue;
    uint32_t alignEnd;
    if (!CheckRead::checkEnd(b, header.get(), &alignEnd)) {
      b = CheckRead::fixEndClip(b, header.get());
      if (!CheckRead::checkEnd(b, header.get(), &alignEnd))
        continue;
    }
    // Advance the SNV pileup buffer when we cross into a new contig.
    if (snvBam && tid != snvCurTid) {
      snvFlush();
      snvCurTid = tid;
      snvCurLen = (int32_t)header->target_len[tid];
      snvCnt.assign((size_t)snvCurLen * 4, 0u);
    }
    ReadStatistics rs;
    // One pass: caldepth's return (edge-trimmed overlap) is identical with or
    // without a per-base buffer, so this matches the serial depth exactly.
    CountType ov =
        caldepth(b, none, header->target_len[tid], NULL, edge, &rs, &alignEnd);
    if (rs.isValid() && rs.getPctId() >= percentIdentity) {
      if (profile) ++profile->accepted;
      // Compact mode (tid2compact != null): write to the dense index of kept
      // contigs (len >= minContigLength), skipping filtered ones — shrinks the
      // per-bam depth array from n_targets to n_kept (huge with millions of tiny
      // contigs). SNV is disabled in compact mode (snvBam == null).
      const bool uniq = contigDepthsU && b->core.qual >= dualQ;
      if (tid2compact) {
        int32_t ci = tid2compact[tid];
        if (ci >= 0) { contigDepths[ci] += ov; if (uniq) contigDepthsU[ci] += ov; }
      } else {
        contigDepths[tid] += ov;
        if (uniq) contigDepthsU[tid] += ov;
      }
      // SNV uses the IDENTICAL read set as depth (same pct-id / edge filters).
      if (snvBam)
        snv_accumulate_read(b, snvCnt.data(), snvCurLen, snvMinBaseQ);
    }
  }
  if (profile)
    profile->scanMs = std::chrono::duration<double, std::milli>(
        ProfileClock::now() - scanStart).count();
  snvFlush();   // finalize the last contig of this shard
  bam_destroy1(b);
  hts_close(fp);
}

static bool bgzf_read_exact(BGZF *fp, void *dst, size_t len) {
  uint8_t *p = static_cast<uint8_t *>(dst);
  while (len > 0) {
    const size_t chunk = std::min(len, (size_t)INT_MAX);
    const ssize_t n = bgzf_read(fp, p, chunk);
    if (n <= 0)
      return false;
    p += n;
    len -= (size_t)n;
  }
  return true;
}

static bool bgzf_skip_exact(BGZF *fp, uint64_t len) {
  uint8_t scratch[4096];
  while (len > 0) {
    const size_t chunk = std::min<uint64_t>(len, sizeof(scratch));
    if (!bgzf_read_exact(fp, scratch, chunk))
      return false;
    len -= chunk;
  }
  return true;
}

static bool bgzf_read_le_i32(BGZF *fp, int32_t &value) {
  uint8_t b[4];
  if (!bgzf_read_exact(fp, b, sizeof(b)))
    return false;
  const uint32_t u = (uint32_t)b[0] | ((uint32_t)b[1] << 8) |
                     ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
  value = (int32_t)u;
  return true;
}

static void sample_bam_reads(BGZF *bgzf, uint64_t &firstRecVoff, int &avgRead) {
  firstRecVoff = (uint64_t)bgzf_tell(bgzf);
  const int kReadLenSample = 4000;
  bam1_t *b = bam_init1();
  int64_t srs = 0, src = 0;
  while (src < kReadLenSample && bam_read1(bgzf, b) >= 0) {
    if ((b->core.flag & BAM_FUNMAP) == 0) {
      srs += b->core.l_qseq;
      src++;
    }
  }
  avgRead = src ? (int)(srs / src) : 0;
  bam_destroy1(b);
}

// BAM-only prep: stream over the binary header to get the
// virtual offset of the first record without materialising target-name tables.
// This keeps extra memory constant even when many BAMs with large headers are
// prepared concurrently. The following record sample supplies only the mean
// read length needed for edge-base trimming.
static bool bam_header_end_and_avgread(const std::string &path,
                                       int32_t expectedTargets,
                                       uint64_t &firstRecVoff, int &avgRead,
                                       int32_t *actualTargets = nullptr) {
  htsFile *fp = open_depth_bam(path);
  if (!fp)
    return false;
  BGZF *bgzf = fp->fp.bgzf;
  uint8_t magic[4];
  int32_t textLen = 0, nTargets = 0;
  bool ok = bgzf && bgzf_read_exact(bgzf, magic, sizeof(magic)) &&
            memcmp(magic, "BAM\1", sizeof(magic)) == 0 &&
            bgzf_read_le_i32(bgzf, textLen) && textLen >= 0 &&
            bgzf_skip_exact(bgzf, (uint32_t)textLen) &&
            bgzf_read_le_i32(bgzf, nTargets) && nTargets >= 0 &&
            (expectedTargets < 0 || nTargets == expectedTargets);
  for (int32_t i = 0; ok && i < nTargets; ++i) {
    int32_t nameLen = 0, refLen = 0;
    ok = bgzf_read_le_i32(bgzf, nameLen) && nameLen > 0 &&
         bgzf_skip_exact(bgzf, (uint32_t)nameLen) &&
         bgzf_read_le_i32(bgzf, refLen) && refLen >= 0;
  }
  if (!ok) {
    hts_close(fp);
    return false;
  }
  sample_bam_reads(bgzf, firstRecVoff, avgRead);
  if (actualTargets) *actualTargets = nTargets;
  hts_close(fp);
  return true;
}

// ── Index-free byte-range parallel depth (route B2) ─────────────────────────
// A coordinate-sorted BAM can be split into many shards that decode and parse
// in parallel by cutting the compressed
// file at BGZF block boundaries and re-synchronising to the first BAM record in
// each shard. depth is additive, so each shard accumulates its own per-contig
// partial sums (ordered, since reads are sorted) and the caller merges them.

// Find the next BGZF block boundary at/after compressed offset `from`. BGZF
// blocks are gzip members starting with 1f 8b 08 04 and carrying BSIZE in a
// 'BC' extra subfield; we validate that and chain-check the following block's
// magic so a coincidental byte pattern can't be mistaken for a boundary.
static uint64_t find_next_bgzf_block(FILE *f, uint64_t from, uint64_t fsize) {
  const uint64_t SCAN = 1u << 16;
  std::vector<uint8_t> buf;
  for (uint64_t base = from; base + 18 <= fsize;) {
    uint64_t chunk = std::min<uint64_t>(SCAN, fsize - base);
    buf.resize(chunk);
    if (fseeko(f, (off_t)base, SEEK_SET) != 0)
      return fsize;
    size_t got = fread(buf.data(), 1, chunk, f);
    if (got < 18)
      return fsize;
    for (uint64_t i = 0; i + 18 <= got; i++) {
      if (buf[i] != 0x1f || buf[i + 1] != 0x8b || buf[i + 2] != 0x08 ||
          !(buf[i + 3] & 0x04))
        continue;
      uint16_t xlen = buf[i + 10] | (buf[i + 11] << 8);
      uint64_t exend = i + 12 + xlen;
      if (exend > got)
        continue;
      int bsize = -1;
      for (uint64_t j = i + 12; j + 4 <= exend;) {
        uint16_t slen = buf[j + 2] | (buf[j + 3] << 8);
        if (buf[j] == 'B' && buf[j + 1] == 'C' && slen == 2 && j + 6 <= exend) {
          bsize = buf[j + 4] | (buf[j + 5] << 8);
          break;
        }
        j += 4 + slen;
      }
      if (bsize <= 0)
        continue;
      uint64_t coff = base + i;
      uint64_t nextc = coff + (uint64_t)bsize + 1;
      if (nextc >= fsize)
        return coff; // last block
      uint8_t m[2];
      if (fseeko(f, (off_t)nextc, SEEK_SET) == 0 && fread(m, 1, 2, f) == 2 &&
          m[0] == 0x1f && m[1] == 0x8b)
        return coff;
    }
    base += chunk - 17; // overlap so a header straddling the chunk edge is seen
  }
  return fsize;
}

// Validate a BAM alignment record at byte offset `o` of decompressed buffer
// `buf` (len bytes). Returns the record's total length (4 + block_size) on a
// strong match, else -1. Used to re-synchronise to a record boundary.
static long bam_record_len_if_valid(const uint8_t *buf, long len, long o,
                                    int32_t n_ref) {
  if (o + 36 > len)
    return -1;
  auto i32 = [&](long off) -> int32_t {
    int32_t v;
    memcpy(&v, buf + off, 4);
    return v;
  };
  int32_t block_size = i32(o);
  if (block_size < 32 || block_size > (1 << 28))
    return -1;
  int32_t refID = i32(o + 4);
  int32_t pos = i32(o + 8);
  uint8_t l_read_name = buf[o + 12];
  uint16_t n_cigar = buf[o + 16] | (buf[o + 17] << 8);
  int32_t l_seq = i32(o + 20);
  int32_t next_refID = i32(o + 24);
  int32_t next_pos = i32(o + 28);
  if (refID < -1 || refID >= n_ref)
    return -1;
  if (next_refID < -1 || next_refID >= n_ref)
    return -1;
  if (pos < -1 || next_pos < -1)
    return -1;
  if (l_read_name < 1 || l_seq < 0)
    return -1;
  long name_end = o + 36 + (long)l_read_name - 1;
  if (name_end >= len || buf[name_end] != 0)
    return -1;
  long minbody = 32 + (long)l_read_name + 4L * n_cigar + (long)(l_seq + 1) / 2 +
                 (long)l_seq;
  if ((long)block_size < minbody)
    return -1;
  return 4 + (long)block_size;
}

// Scan `buf` for the first offset where a chain of valid BAM records begins.
static long bam_resync_offset(const uint8_t *buf, long len, int32_t n_ref) {
  for (long o = 0; o + 36 <= len; o++) {
    long r1 = bam_record_len_if_valid(buf, len, o, n_ref);
    if (r1 < 0)
      continue;
    long o2 = o + r1;
    long r2 = (o2 + 36 <= len) ? bam_record_len_if_valid(buf, len, o2, n_ref) : 0;
    if (r2 < 0)
      continue;
    if (r2 > 0) {
      long o3 = o2 + r2;
      long r3 =
          (o3 + 36 <= len) ? bam_record_len_if_valid(buf, len, o3, n_ref) : 0;
      if (r3 < 0)
        continue;
    }
    return o;
  }
  return -1;
}

struct B2Shard {
  int      bamIdx;
  uint64_t startVoff; // first byte to read (header-end voff, or block<<16)
  uint64_t endCoff;   // stop once a record STARTS at compressed offset >= this
  bool     needResync;
};

// Let concurrent readers start on different BAMs. Adjacent byte ranges of
// one file can contend in the kernel when every worker starts on that file.
// Preserve each BAM's range order for the boundary merge and failure path.
static std::vector<B2Shard> schedule_bam_ranges(
    const std::vector<std::vector<B2Shard>> &files, int workers) {
  size_t count = 0;
  std::vector<size_t> active;
  for (size_t i = 0; i < files.size(); ++i) {
    count += files[i].size();
    if (!files[i].empty()) active.push_back(i);
  }
  std::vector<B2Shard> ranges;
  ranges.reserve(count);
  if (workers == 1 || active.size() < 2) {
    for (const auto &file : files)
      ranges.insert(ranges.end(), file.begin(), file.end());
    return ranges;
  }
  // Files can have fewer distinct BGZF boundaries than requested. Drop
  // finished files in place, keeping the work linear in total range count.
  for (size_t round = 0; !active.empty(); ++round) {
    size_t next = 0;
    for (size_t i : active) {
      ranges.push_back(files[i][round]);
      if (round + 1 < files[i].size()) active[next++] = i;
    }
    active.resize(next);
  }
  return ranges;
}

// In the fused marker path each interior row is owned by a single shard.
// Convert its final integer sums straight into the output column. Keep
// 64-bit partial sums only for rows that can straddle shard boundaries.
struct DepthSums {
  CountType all = 0, unique = 0;
  RbFragmentCounts halves{};
  void add(const DepthSums &other) {
    all += other.all;
    unique += other.unique;
    for (size_t h = 0; h < halves.size(); ++h) halves[h] += other.halves[h];
  }
};
using DepthBoundaries = std::vector<std::pair<int32_t, DepthSums>>;

struct DepthColumnWriter {
  DepthMatrixOut *matrix;
  float *fragments;
  const int32_t *compact, *fragment;
  const uint32_t *length;
  int sample, samples, edge;

  static float mean(CountType sum, int32_t bases) {
    const float m = bases > 2 ? float(double(sum) / bases) : 0.0f;
    return m > 1000000.0f ? 0.0f : m;
  }
  void write(int32_t tid, const DepthSums &sums) const {
    const int32_t row = compact[tid];
    if (row < 0) return;
    const int32_t len = length[tid];
    const int32_t adj = len > 2 * edge + 1 ? len - 2 * edge : len;
    float *out = matrix->row(row) + sample;
    out[0] = mean(sums.all, adj);
    out[samples] = mean(sums.unique, adj);
    const int32_t fi = fragment[tid];
    if (fi < 0) return;
    for (int h = 0; h < 2; ++h) {
      const int32_t n = (h ? len - len / 2 : len / 2) - 2 * edge;
      float *dst = fragments + (size_t(fi) * 2 + h) * matrix->num_samples + sample;
      dst[0] = mean(sums.halves[h], n);
      dst[samples] = mean(sums.halves[h + 2], n);
    }
  }
};

// Process one byte-range shard: decode+parse serially within the shard, but many
// shards run in parallel. Per-contig partial sums are appended in tid order
// (reads are coordinate-sorted) to `out`; the caller merges. Filtering/caldepth
// mirror process_depth_shard EXACTLY so the merged result is byte-identical.
// Returns false if re-sync fails (caller falls back to a whole-file scan).
static bool process_depth_byterange(
    const std::string &bamPath, const BamHeaderT &header, uint64_t startVoff,
    uint64_t endCoff, bool needResync, float percentIdentity, int maxEdgeBases,
    bool includeEdgeBases, int avgRead, int minMapQual,
    std::vector<std::pair<int32_t, CountType>> &out,
    std::vector<std::pair<int32_t, CountType>> *outU = nullptr, int dualQ = 0,
    const int32_t *tid2compact = nullptr,
    CountType *interiorDepth = nullptr, CountType *interiorDepthU = nullptr,
    const DepthColumnWriter *writer = nullptr,
    DepthBoundaries *boundaries = nullptr) {
  const int32_t *tid2fragment = writer ? writer->fragment : nullptr;
  htsFile *fp = open_depth_bam(bamPath);
  if (!fp)
    return false;
  BGZF *bgzf = fp->fp.bgzf;
  const int32_t n_targets = header->n_targets;
  const int edge = includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3);

  if (bgzf_seek(bgzf, (int64_t)startVoff, SEEK_SET) < 0) {
    hts_close(fp);
    return false;
  }
  if (needResync) {
    const long WIN = 1 << 18; // 256 KB decompressed window
    std::vector<uint8_t> buf(WIN);
    long got = 0;
    while (got < WIN) {
      int r = bgzf_read(bgzf, buf.data() + got, WIN - got);
      if (r <= 0)
        break;
      got += r;
    }
    long k = bam_resync_offset(buf.data(), got, n_targets);
    if (k < 0) {
      hts_close(fp);
      return false;
    }
    // Re-seek and skip the k partial-record bytes so bam_read1 starts clean.
    if (bgzf_seek(bgzf, (int64_t)startVoff, SEEK_SET) < 0) {
      hts_close(fp);
      return false;
    }
    long skipped = 0;
    std::vector<uint8_t> tmp(65536);
    while (skipped < k) {
      int want = (int)std::min((long)tmp.size(), k - skipped);
      int r = bgzf_read(bgzf, tmp.data(), want);
      if (r <= 0) {
        hts_close(fp);
        return false;
      }
      skipped += r;
    }
  }

  bam1_t *b = bam_init1();
  DepthCounts none{};
  int32_t curTid = -1;
  CountType curSum = 0;
  CountType curSumU = 0;   // unique-read (MAPQ>=dualQ) accumulator (dual mode)
  RbFragmentCounts curFragments{{0, 0, 0, 0}};
  bool firstFlushed = false;
  auto flushContig = [&](bool last) {
    if (curTid < 0) return;
    // In a coordinate-sorted BAM, a contig strictly between the first and
    // last accepted contig of a byte range cannot occur in another range.
    // Write that exclusively owned sum directly. Only the two boundary
    // contigs need deferred merging after all workers have finished.
    if (writer) {
      DepthSums sums{curSum, curSumU, curFragments};
      if (firstFlushed && !last) writer->write(curTid, sums);
      else boundaries->emplace_back(curTid, sums);
    } else if (interiorDepth && firstFlushed && !last) {
      const int32_t ci = tid2compact ? tid2compact[curTid] : curTid;
      if (ci >= 0) {
        interiorDepth[ci] = curSum;
        if (interiorDepthU) interiorDepthU[ci] = curSumU;
      }
    } else {
      out.emplace_back(curTid, curSum);
      if (outU) outU->emplace_back(curTid, curSumU);
    }
    firstFlushed = true;
  };
  while (true) {
    uint64_t voffBefore = (uint64_t)bgzf_tell(bgzf);
    if ((voffBefore >> 16) >= endCoff)
      break; // this record's start belongs to the next shard
    if (bam_read1(bgzf, b) < 0)
      break;
    int32_t tid = b->core.tid;
    // Same coordinate-sort invariant as process_depth_shard(): no mapped
    // record can follow the tid==-1 tail, and no depth output uses that tail.
    if (tid < 0)
      break;
    int32_t pos = b->core.pos;
    if ((b->core.flag & BAM_FUNMAP) == 0 &&
        (tid < 0 || tid >= n_targets || pos < 0))
      continue;
    // Compact mode: the caller's merge discards every partial sum whose contig
    // was length-filtered, so drop those reads here instead -- before the
    // pct-id/CIGAR scan. Mirrors process_depth_shard and leaves
    // the merged result unchanged.
    if (tid2compact && (tid < 0 || tid >= n_targets || tid2compact[tid] < 0))
      continue;
    if ((b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
        (b->core.mtid < 0 || b->core.mtid >= n_targets))
      continue;
    if (BamNameTrackingChooser::unsupportedRead(b))
      continue;
    if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP || b->core.qual < minMapQual)
      continue;
    uint32_t alignEnd;
    if (!CheckRead::checkEnd(b, header.get(), &alignEnd)) {
      b = CheckRead::fixEndClip(b, header.get());
      if (!CheckRead::checkEnd(b, header.get(), &alignEnd))
        continue;
    }
    ReadStatistics rs;
    CountType aligned = 0;
    CountType ov = caldepth(b, none, header->target_len[tid], NULL, edge, &rs,
                            &alignEnd, tid2fragment ? &aligned : nullptr);
    if (rs.isValid() && rs.getPctId() >= percentIdentity) {
      if (tid != curTid) {
        flushContig(false);
        curTid = tid;
        curSum = 0;
        curSumU = 0;
        curFragments.fill(0);
      }
      curSum += ov;
      // Same decoded read feeds the unique-read block in one pass — no second
      // BAM scan. Only reads that map uniquely (MAPQ>=dualQ) count here.
      if (outU && b->core.qual >= dualQ) curSumU += ov;
      if (tid2fragment && tid2fragment[tid] >= 0) {
        // Outside the trimmed join the pre-NM overlap is already
        // exact for the one covered half, including indels and outer trims.
        const int32_t mid = header->target_len[tid] / 2;
        const bool unique = outU && b->core.qual >= dualQ;
        if (int64_t(alignEnd) <= int64_t(mid) - edge || pos >= int64_t(mid) + edge) {
          const unsigned side = pos >= mid;
          curFragments[side] += aligned;
          if (unique) curFragments[side + 2] += aligned;
        } else {
          const auto bases = rb_fragment_bases(b, header->target_len[tid], edge);
          curFragments[0] += bases[0]; curFragments[1] += bases[1];
          if (unique) {
            curFragments[2] += bases[0]; curFragments[3] += bases[1];
          }
        }
      }
    }
  }
  flushContig(true);
  bam_destroy1(b);
  hts_close(fp);
  return true;
}

// ── In-memory depth (fused rabbitbin BAM-input path) ────────────────────────
// Produces the EXACT same MetaBAT-format depth TSV that the standalone
// rabbit_depth plain sharded fast path writes, but returns it as a string with
// no temp file. Mirrors main()'s fast path step-for-step using the same
// primitives (openBam header, process_depth_shard/process_depth_byterange,
// printDepthTable) so the bytes are identical by construction. rabbitbin runs
// this inside a std::async so BAM decompression overlaps the binning FASTA/sketch
// pass. It deliberately inspects only BAM files: BGZF byte boundaries are
// derived from each BAM itself, and no sidecar alignment index is consulted.
std::string compute_depth_tsv_inmem(const StringVector &bamFilePaths,
                                    float percentIdentity, int minContigLength,
                                    float minContigDepth, int maxEdgeBases,
                                    bool includeEdgeBases,
                                    bool intraDepthVariance, int numThreads,
                                    SnvResult *snv, DepthMatrixOut *outCols,
                                    int minMapQualArg, int dualMapQual) {
  using DepthProfileClock = std::chrono::steady_clock;
  const bool depthProfileOn = getenv("RB_DEPTH_PROF") != nullptr;
  const auto depthProfileStart = depthProfileOn ? DepthProfileClock::now()
                                                : DepthProfileClock::time_point{};
  auto depthProfileLast = depthProfileStart;
  auto depthProfileMark = [&](const char *stage) {
    if (!depthProfileOn) return;
    const auto now = DepthProfileClock::now();
    const double deltaMs = std::chrono::duration<double, std::milli>(
                               now - depthProfileLast).count();
    const double totalMs = std::chrono::duration<double, std::milli>(
                               now - depthProfileStart).count();
    fprintf(stderr,
            "[RB_DEPTH_PROF] stage=%s delta_ms=%.1f total_ms=%.1f\n",
            stage, deltaMs, totalMs);
    depthProfileLast = now;
  };
  const int num_bams = (int)bamFilePaths.size();
  if (num_bams < 1)
    throw std::runtime_error("compute_depth_tsv_inmem: no BAM files");
  CheckRead::_edgeBases() = maxEdgeBases;
  omp_set_dynamic(0);
  omp_set_num_threads(numThreads);
  const int g_full_threads = numThreads;
  const int minMapQual = minMapQualArg;
  // Dual coverage: when >0, accumulate a SECOND unique-read (MAPQ>=dualMapQual)
  // depth per contig in the SAME scan, emitted as extra columns (all-read block
  // then unique-read block). Only meaningful for the structured outCols path.
  const bool dualOn = (dualMapQual > 0) && (outCols != nullptr) && (snv == nullptr);

  CountTypeMatrix bamContigDepths(num_bams);
  VarianceTypeMatrix bamContigVariances(num_bams);
  std::vector<int> averageReadSize(num_bams, 0);
  std::vector<int> sampledAvgRead(num_bams, 0);

  // The BAM itself is the only alignment input. Header traversal finds the
  // first record, and compressed BGZF block boundaries provide parallel shards.
  // No sidecar index is probed or opened.
  std::vector<DepthShard> shards;
  double shard_mult = 24.0;
  if (const char *e = getenv("RABBIT_DEPTH_SHARD_MULT"))
    shard_mult = atof(e) > 0 ? atof(e) : shard_mult;
  const int shards_per_bam = std::max(
      1, (int)std::lround((double)g_full_threads * shard_mult / num_bams));

  // Two BAM-only routes:
  //   • Route B2 (default for plain depth): cut the compressed file at BGZF
  //     block boundaries and re-sync to record starts, so shards decode and
  //     parse in parallel.
  //   • Route A: one whole-file shard per BAM with bgzf_mt decompression.
  //     Parsing stays serial per BAM, so this is reserved for SNV mode (which
  //     needs whole contigs) or an explicit RABBIT_DEPTH_B2=0 override.
  std::vector<B2Shard> b2shards;
  std::vector<uint64_t> bamHdrVoff(num_bams, 0);

  // Materialise only the first header. Use its already positioned BGZF
  // stream to sample read lengths while the other files are being scanned.
  // Validate all reference counts at the join, before allocating depth rows.
  BamHeaderT header;
  std::vector<int32_t> targets(num_bams, -1);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::min(g_full_threads, num_bams))
  for (int bi = 0; bi < num_bams; ++bi) {
    if (bi == 0) {
      auto *file = open_depth_bam(bamFilePaths[0]);
      if (!file) continue;
      auto fp = BamFile::getSamFileT(file);
      if (fp->format.format != bam) continue;
      header = BamFile::getBamHeaderT(sam_hdr_read(fp.get()));
      if (!header) continue;
      targets[0] = header->n_targets;
      sample_bam_reads(fp->fp.bgzf, bamHdrVoff[0], sampledAvgRead[0]);
    } else {
      bam_header_end_and_avgread(bamFilePaths[bi], -1, bamHdrVoff[bi],
                                 sampledAvgRead[bi], &targets[bi]);
    }
  }
  if (!header || std::any_of(targets.begin(), targets.end(),
                             [&](int32_t n) { return n != header->n_targets; }))
    throw std::runtime_error("compute_depth_tsv_inmem: cannot read a BAM header");

  BoolVector contigLengthPass(header->n_targets, false),
      contigDepthPass(header->n_targets, true);
  for (int32_t i = 0; i < header->n_targets; i++) {
    if (header->target_len[i] > INT32_MAX)
      throw std::runtime_error("compute_depth_tsv_inmem: invalid reference length");
    contigLengthPass[i] = ((int)header->target_len[i] >= minContigLength);
  }
  depthProfileMark("header_and_filter");

  const char *b2env = getenv("RABBIT_DEPTH_B2");
  const bool useB2 = (snv == nullptr) && (!b2env || atoi(b2env) != 0);
  const bool fragmentsOn = outCols && (outCols->fragment_means || !outCols->fragment_output_prefix.empty());
  if (fragmentsOn && (!useB2 || !dualOn || intraDepthVariance ||
                      outCols->fragment_min_length == 0))
    throw std::runtime_error("fragment depth requires B2, dual depth, means-only structured output");
  if (!useB2) {
    int budget = std::max(1, g_full_threads / num_bams);
    if (const char *e = getenv("RABBIT_DEPTH_BAM_MT")) {
      int v = atoi(e);
      if (v > 0)
        budget = v;
    }
    fprintf(stderr,
            "[depth] BAM-only route A whole-file scan "
            "(%d BAMs, bgzf_mt=%d each)\n",
            num_bams, budget);
    for (int bi = 0; bi < num_bams; bi++)
      shards.push_back(
          DepthShard{bi, 0, header->n_targets, bamHdrVoff[bi], true, budget});
  } else {
    int sper = shards_per_bam;
    if (const char *e = getenv("RABBIT_DEPTH_B2_SHARDS")) {
      int v = atoi(e);
      if (v > 0)
        sper = v;
    }
    // Discover boundaries independently before scheduling the ranges.
    std::vector<std::vector<B2Shard>> perBamB2(num_bams);
    std::atomic<bool> boundaryOk{true};
    omp_set_num_threads(std::min(g_full_threads, num_bams));
#pragma omp parallel for schedule(dynamic, 1)
    for (int bi = 0; bi < num_bams; bi++) {
      FILE *f = fopen(bamFilePaths[bi].c_str(), "rb");
      if (!f) {
        boundaryOk = false;
        continue;
      }
      fseeko(f, 0, SEEK_END);
      uint64_t fsize = (uint64_t)ftello(f);
      const uint64_t hdrCoff = bamHdrVoff[bi] >> 16;
      if (fsize <= hdrCoff) {
        fclose(f);
        boundaryOk = false;
        continue;
      }
      std::vector<uint64_t> bnd{hdrCoff};
      for (int k = 1; k < sper; k++) {
        uint64_t target =
            hdrCoff + (uint64_t)((double)k / sper * (double)(fsize - hdrCoff));
        uint64_t c = find_next_bgzf_block(f, target, fsize);
        if (c < fsize && c > bnd.back())
          bnd.push_back(c);
      }
      fclose(f);
      std::vector<B2Shard> sv;
      sv.reserve(bnd.size());
      for (size_t i = 0; i < bnd.size(); i++) {
        uint64_t svoff = (i == 0) ? bamHdrVoff[bi] : (bnd[i] << 16);
        uint64_t ec = (i + 1 < bnd.size()) ? bnd[i + 1] : fsize;
        sv.push_back(B2Shard{bi, svoff, ec, /*needResync=*/i != 0});
      }
      perBamB2[bi] = std::move(sv);
    }
    if (!boundaryOk)
      throw std::runtime_error(
          "compute_depth_tsv_inmem: cannot build BAM byte ranges");
    omp_set_num_threads(g_full_threads);
    b2shards = schedule_bam_ranges(perBamB2, g_full_threads);
    fprintf(stderr,
            "[depth] BAM-only route B2 byte-range parallel scan "
            "(%d BAMs, %zu shards, ~%d/BAM)\n",
            num_bams, b2shards.size(), sper);
  }
  if (depthProfileOn)
    fprintf(stderr,
            "[RB_DEPTH_PROF] bam_only=1 shards=%zu shards_per_bam_target=%d "
            "shard_mult=%.3f\n",
            shards.size() + b2shards.size(), shards_per_bam, shard_mult);
  depthProfileMark("bam_only_shard_prep");

  // Compact-index mode: when emitting the structured matrix without SNV, keep
  // depth only for contigs that pass the length filter (the only ones ever
  // output), shrinking each per-bam array from n_targets to n_kept.  With
  // millions of tiny contigs this reduces memory to a small fraction of the
  // full num_bams×n_targets allocation.
  const bool compactMode = (outCols != nullptr) && (snv == nullptr);
  std::vector<int32_t> tid2compact;
  int32_t n_kept = header->n_targets;
  if (compactMode) {
    tid2compact.assign(header->n_targets, -1);
    n_kept = 0;
    for (int32_t t = 0; t < header->n_targets; ++t)
      if (contigLengthPass[t]) tid2compact[t] = n_kept++;
  }
  const int32_t depthN = compactMode ? n_kept : header->n_targets;
  const int32_t *t2c = compactMode ? tid2compact.data() : nullptr;

  std::vector<int32_t> tid2fragment, fragmentTids;
  std::vector<float> fragmentMeans;
  std::vector<DepthColumnWriter> writers;
  if (fragmentsOn) {
    tid2fragment.assign(header->n_targets, -1);
    for (int32_t t = 0; t < header->n_targets; ++t) {
      if (contigLengthPass[t] &&
          header->target_len[t] / 2 >= outCols->fragment_min_length) {
        tid2fragment[t] = (int32_t)fragmentTids.size();
        fragmentTids.push_back(t);
      }
    }
    outCols->num_samples = size_t(num_bams) * 2;
    outCols->means.assign(size_t(depthN) * outCols->num_samples, 0.f);
    fragmentMeans.resize(fragmentTids.size() * 2 * outCols->num_samples);
    writers.reserve(num_bams);
    for (int bi = 0; bi < num_bams; ++bi) {
      const int edge = includeEdgeBases ? 0 : std::min(maxEdgeBases, sampledAvgRead[bi] / 3);
      writers.push_back({outCols, fragmentMeans.data(), t2c, tid2fragment.data(),
                         header->target_len, bi, num_bams, edge});
    }
    fprintf(stderr, "[fragment] %zu parents, two halves >=%zu bp, same BAM pass\n",
            fragmentTids.size(), outCols->fragment_min_length);
  }

  CountTypeMatrix bamContigDepthsU(dualOn ? num_bams : 0);
  int minAvgRead = INT_MAX;
#pragma omp parallel for schedule(static) \
    num_threads(std::min(g_full_threads, num_bams)) reduction(min : minAvgRead)
  for (int bi = 0; bi < num_bams; bi++) {
    if (!fragmentsOn) {
      bamContigDepths[bi].reset(new CountType[depthN]());
      if (dualOn) bamContigDepthsU[bi].reset(new CountType[depthN]());
    }
    if (intraDepthVariance)
      bamContigVariances[bi].assign(header->n_targets, VarianceType());
    averageReadSize[bi] = sampledAvgRead[bi];
    if (minAvgRead > averageReadSize[bi])
      minAvgRead = averageReadSize[bi];
  }
  // SNV output channel (feature #5): allocate one [num_bams * n_targets] stat
  // grid up front so each shard writes its disjoint tid range lock-free.
  const bool snvOn = (snv != nullptr);
  const bool snvSitesOn = snvOn && snv->resolve;
  if (snvOn) {
    snv->n_targets = header->n_targets;
    snv->num_bams = num_bams;
    snv->names.resize(header->n_targets);
    for (int32_t t = 0; t < header->n_targets; ++t)
      snv->names[t] = header->target_name[t];
    snv->stats.assign((size_t)num_bams * header->n_targets, SnvContigStat{});
    if (snvSitesOn)
      snv->sites.assign((size_t)num_bams * header->n_targets,
                        std::vector<SnvSite>{});
  }
  if (depthProfileOn)
    fprintf(stderr,
            "[RB_DEPTH_PROF] depth_rows=%d kept_rows=%d samples=%d compact=%d "
            "dual=%d\n",
            header->n_targets, depthN, num_bams, compactMode ? 1 : 0,
            dualOn ? 1 : 0);
  depthProfileMark("depth_storage_alloc");

  std::vector<DepthShardProfile> shardProfile(
      depthProfileOn ? shards.size() : 0);
  omp_set_num_threads(g_full_threads);
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < (int)shards.size(); s++) {
    const int bi = shards[s].bamIdx;
    const size_t base = (size_t)bi * header->n_targets;
    SnvContigStat *snvBam = snvOn ? (snv->stats.data() + base) : nullptr;
    std::vector<SnvSite> *snvSitesBam =
        snvSitesOn ? (snv->sites.data() + base) : nullptr;
    process_depth_shard(shards[s], bamFilePaths[bi], header,
                        bamContigDepths[bi].get(),
                        percentIdentity, maxEdgeBases, includeEdgeBases,
                        averageReadSize[bi], minMapQual, snvBam,
                        snvOn ? snv->minDepth : 5,
                        snvOn ? snv->minAf : 0.05,
                        snvOn ? snv->minBaseQ : 0, snvSitesBam,
                        snvSitesOn ? snv->maxSites : 0, t2c,
                        dualOn ? bamContigDepthsU[bi].get() : nullptr, dualMapQual,
                        depthProfileOn ? &shardProfile[s] : nullptr);
  }
  if (depthProfileOn) {
    double openSeekMs = 0.0, scanMs = 0.0, maxScanMs = 0.0;
    uint64_t records = 0, accepted = 0;
    size_t openOk = 0, seekOk = 0;
    for (const auto &p : shardProfile) {
      openSeekMs += p.openSeekMs;
      scanMs += p.scanMs;
      maxScanMs = std::max(maxScanMs, p.scanMs);
      records += p.records;
      accepted += p.accepted;
      openOk += p.openOk ? 1 : 0;
      seekOk += p.seekOk ? 1 : 0;
    }
    fprintf(stderr,
            "[RB_DEPTH_PROF] shard_scan shards=%zu open_ok=%zu seek_ok=%zu "
            "records=%llu accepted=%llu worker_open_seek_ms=%.1f "
            "worker_scan_ms=%.1f max_shard_scan_ms=%.1f\n",
            shardProfile.size(), openOk, seekOk,
            (unsigned long long)records, (unsigned long long)accepted,
            openSeekMs, scanMs, maxScanMs);
    std::vector<size_t> slowShard(shardProfile.size());
    for (size_t i = 0; i < slowShard.size(); ++i) slowShard[i] = i;
    const size_t nSlow = std::min((size_t)8, slowShard.size());
    std::partial_sort(
        slowShard.begin(), slowShard.begin() + nSlow, slowShard.end(),
        [&](size_t a, size_t b) {
          return shardProfile[a].scanMs > shardProfile[b].scanMs;
        });
    for (size_t rank = 0; rank < nSlow; ++rank) {
      const size_t s = slowShard[rank];
      const DepthShard &sh = shards[s];
      const DepthShardProfile &p = shardProfile[s];
      fprintf(stderr,
              "[RB_DEPTH_PROF] slow_shard rank=%zu shard=%zu bam=%d lo=%d hi=%d "
              "records=%llu scan_ms=%.1f open_seek_ms=%.1f\n",
              rank + 1, s, sh.bamIdx, sh.lo, sh.hi,
              (unsigned long long)p.records, p.scanMs, p.openSeekMs);
    }
  }
  depthProfileMark("bam_whole_file_scan");

  // Route B2: write exclusively owned interior contigs directly into each
  // BAM's dense depth column; keep only shard-boundary sums for the merge.
  // No atomics are needed: interior contigs have one owner, and boundary
  // contributions are merged only after the parallel scan barrier.
  if (!b2shards.empty()) {
    std::vector<std::vector<std::pair<int32_t, CountType>>> b2local(
        b2shards.size());
    std::vector<std::vector<std::pair<int32_t, CountType>>> b2localU(
        dualOn ? b2shards.size() : 0);
    std::vector<DepthBoundaries> boundaries(fragmentsOn ? b2shards.size() : 0);
    // Each worker owns one status byte. Reduce to per-BAM failure flags after
    // the parallel region instead of racing concurrent writes to bamFailed.
    std::vector<char> shardOk(b2shards.size(), 0);
    auto scan_shard = [&](size_t s) {
      const B2Shard &sh = b2shards[s];
      bool ok = process_depth_byterange(
          bamFilePaths[sh.bamIdx], header, sh.startVoff, sh.endCoff,
          sh.needResync, percentIdentity, maxEdgeBases, includeEdgeBases,
          averageReadSize[sh.bamIdx], minMapQual, b2local[s],
          dualOn ? &b2localU[s] : nullptr, dualMapQual, t2c,
          bamContigDepths[sh.bamIdx].get(),
          dualOn ? bamContigDepthsU[sh.bamIdx].get() : nullptr,
          fragmentsOn ? &writers[sh.bamIdx] : nullptr,
          fragmentsOn ? &boundaries[s] : nullptr);
      shardOk[s] = ok ? 1 : 0;
    };
    if (fragmentsOn && outCols->pool) {
      outCols->pool->submit(rb_tasks::InputPool::depth, b2shards.size(), scan_shard).get();
    } else if (fragmentsOn && !outCols->thread_budget_file.empty() &&
               outCols->thread_limit > g_full_threads) {
      // External coordination uses a per-invocation budget file.
      // Worker zero samples the published budget and always remains active.
      // All workers contribute to the same ordered, one-pass shard merge.
      std::atomic<size_t> next{0};
      std::mutex lock;
      std::condition_variable wake;
      std::atomic<int> active{g_full_threads};
      const int limit = outCols->thread_limit;
#pragma omp parallel num_threads(limit)
      {
        const int worker = omp_get_thread_num();
        for (;;) {
          if (worker >= active.load()) {
            std::unique_lock<std::mutex> guard(lock);
            wake.wait(guard, [&] { return worker < active.load() || next.load() >= b2shards.size(); });
          }
          const size_t s = next.fetch_add(1);
          if (s >= b2shards.size()) break;
          scan_shard(s);
          if (worker == 0) {
            int budget = 0;
            std::ifstream input(outCols->thread_budget_file);
            if (!(input >> budget)) budget = 0;
            if (budget > 0 && budget <= limit && budget != active.load()) {
              {
                std::lock_guard<std::mutex> guard(lock);
                active = budget;
              }
              fprintf(stderr, "[depth] Phase thread budget: scan = %d\n", budget);
              wake.notify_all();
            }
          }
        }
        if (worker == 0) {
          std::lock_guard<std::mutex> guard(lock);
          wake.notify_all();
        }
      }
    } else {
#pragma omp parallel for schedule(dynamic, 1) num_threads(g_full_threads)
      for (size_t s = 0; s < b2shards.size(); ++s) scan_shard(s);
    }
    std::vector<char> bamFailed(num_bams, 0);
    for (size_t s = 0; s < b2shards.size(); ++s)
      if (!shardOk[s]) bamFailed[b2shards[s].bamIdx] = 1;
    // Merge successful BAMs' boundary sums (at most two entries per shard).
    // CountType is an unsigned integer, so regrouped additions are identical.
#pragma omp parallel for schedule(dynamic, 1) \
    num_threads(std::min(g_full_threads, num_bams))
    for (int bi = 0; bi < num_bams; bi++) {
      if (bamFailed[bi])
        continue;
      if (fragmentsOn) {
        std::map<int32_t, DepthSums> merged;
        for (size_t s = 0; s < b2shards.size(); ++s)
          if (b2shards[s].bamIdx == bi)
            for (const auto &partial : boundaries[s])
              merged[partial.first].add(partial.second);
        for (const auto &row : merged) writers[bi].write(row.first, row.second);
        continue;
      }
      CountType *cd = bamContigDepths[bi].get();
      CountType *cdU = dualOn ? bamContigDepthsU[bi].get() : nullptr;
      for (int s = 0; s < (int)b2shards.size(); s++) {
        if (b2shards[s].bamIdx != bi)
          continue;
        for (const auto &kv : b2local[s]) {
          if (t2c) {
            int32_t ci = t2c[kv.first];
            if (ci >= 0) cd[ci] += kv.second;
          } else {
            cd[kv.first] += kv.second;
          }
        }
        if (cdU) {
          for (const auto &kv : b2localU[s]) {
            if (t2c) {
              int32_t ci = t2c[kv.first];
              if (ci >= 0) cdU[ci] += kv.second;
            } else {
              cdU[kv.first] += kv.second;
            }
          }
        }
      }
    }
    // Whole-file fallback (route A) for any BAM whose re-sync failed.
    std::vector<int> failedBams;
    for (int bi = 0; bi < num_bams; bi++)
      if (bamFailed[bi])
        failedBams.push_back(bi);
    if (!failedBams.empty()) {
      fprintf(stderr,
              "[depth] B2 re-sync failed on %zu BAM(s); whole-file fallback\n",
              failedBams.size());
      const int budget = std::max(1, g_full_threads / (int)failedBams.size());
      std::atomic<bool> fragmentFallbackOk{true};
      omp_set_num_threads(std::min(g_full_threads, (int)failedBams.size()));
#pragma omp parallel for schedule(dynamic, 1)
      for (int fi = 0; fi < (int)failedBams.size(); fi++) {
        int bi = failedBams[fi];
        // Other shards of this BAM may already have written interior sums.
        // Discard them before the complete fallback scan to avoid counting
        // any read twice. Failed shards' deferred boundaries were not merged.
        if (fragmentsOn) {
          // Other columns may be processing their own fallback in parallel.
          for (int32_t t = 0; t < header->n_targets; ++t) writers[bi].write(t, {});
          std::vector<std::pair<int32_t, CountType>> boundary, boundaryU;
          DepthBoundaries pending;
          const bool ok = process_depth_byterange(
              bamFilePaths[bi], header, bamHdrVoff[bi], UINT64_MAX, false,
              percentIdentity, maxEdgeBases, includeEdgeBases, averageReadSize[bi],
              minMapQual, boundary, &boundaryU, dualMapQual, t2c,
              nullptr, nullptr, &writers[bi], &pending);
          if (!ok) { fragmentFallbackOk = false; continue; }
          for (const auto &row : pending) writers[bi].write(row.first, row.second);
          continue;
        }
        std::fill_n(bamContigDepths[bi].get(), depthN, CountType(0));
        if (dualOn) std::fill_n(bamContigDepthsU[bi].get(), depthN, CountType(0));
        process_depth_shard(
            DepthShard{bi, 0, header->n_targets, bamHdrVoff[bi], true, budget},
            bamFilePaths[bi], header, bamContigDepths[bi].get(), percentIdentity,
            maxEdgeBases, includeEdgeBases, averageReadSize[bi], minMapQual,
            nullptr, 5, 0.05, 0, nullptr, 0, t2c,
            dualOn ? bamContigDepthsU[bi].get() : nullptr, dualMapQual);
      }
      if (!fragmentFallbackOk)
        throw std::runtime_error("fragment depth whole-file fallback failed");
    }
  }
  if (!b2shards.empty()) depthProfileMark("bam_byte_range_scan_and_merge");
  if (intraDepthVariance) {
#pragma omp parallel for schedule(static)
    for (int bi = 0; bi < num_bams; bi++) {
      const int edge =
          includeEdgeBases ? 0 : std::min(maxEdgeBases, averageReadSize[bi] / 3);
      const CountType *cd = bamContigDepths[bi].get();
      auto &vars = bamContigVariances[bi];
      for (int32_t t = 0; t < header->n_targets; t++) {
        int32_t cl = header->target_len[t];
        int32_t adj = (cl > 2 * edge + 1) ? (cl - 2 * edge) : cl;
        vars[t].mean = (adj > 2) ? (float)((double)cd[t] / adj) : 0.0f;
        vars[t].variance = 0.0f;
      }
    }
    depthProfileMark("variance_fill");
  }

  // Structured (means-only) output: skip the TSV format+parse round-trip for the
  // fused binning path.  Per-sample mean = bamContigVariances[bi][t].mean (the
  // exact value printDepthTable would emit), with the same huge-value clamp; the
  // emitted contig set is contigLengthPass (length >= minContigLength), matching
  // the TSV rows.  Returns "" (no formatting).
  if (outCols) {
    const int32_t nt2 = header->n_targets;
    // Collect the kept tids first so names/lens/means can be filled in
    // parallel.  Each output row is computed independently from the same
    // inputs and formula as the serial version, so the values are unchanged.
    std::vector<int32_t> keptTids;
    keptTids.reserve((size_t)nt2);
    for (int32_t t = 0; t < nt2; ++t)
      if (contigLengthPass[t]) keptTids.push_back(t);
    const size_t keep = keptTids.size();
    outCols->names.assign(keep, std::string());
    outCols->lens.assign(keep, 0);
    outCols->num_samples = (size_t)num_bams * (dualOn ? 2 : 1);
    outCols->means.resize(keep * outCols->num_samples);
    // The per-BAM edge trim is contig-independent; hoist it out of the 6M-row
    // loop instead of recomputing it for every contig/BAM pair.
    std::vector<int> bamEdge(num_bams);
    for (int bi = 0; bi < num_bams; ++bi)
      bamEdge[bi] =
          includeEdgeBases ? 0 : std::min(maxEdgeBases, averageReadSize[bi] / 3);
#pragma omp parallel for schedule(static) num_threads(g_full_threads)
    for (size_t r = 0; r < keep; ++r) {
      const int32_t t = keptTids[r];
      const int32_t di = compactMode ? tid2compact[t] : t; // depth-array index
      outCols->names[r] = header->target_name[t];
      outCols->lens[r] = (int32_t)header->target_len[t];
      if (fragmentsOn) continue;  // finalized, including boundary rows
      // Dual mode: 2*num_bams columns = [all-read block | unique-read block].
      float *mv = outCols->row(r);
      const int32_t cl = (int32_t)header->target_len[t];
      for (int bi = 0; bi < num_bams; ++bi) {
        const int edge = bamEdge[bi];
        int32_t adj = (cl > 2 * edge + 1) ? (cl - 2 * edge) : cl;
        float m;
        if (intraDepthVariance) {
          m = (float)bamContigVariances[bi][t].mean;
        } else {
          m = (adj > 2) ? (float)((double)bamContigDepths[bi].get()[di] / adj) : 0.0f;
        }
        if (m > 1000000.0f) m = 0.0f; // match printDepth's huge-value clamp
        mv[bi] = m;
        if (dualOn) {
          float mu = (adj > 2)
                         ? (float)((double)bamContigDepthsU[bi].get()[di] / adj)
                         : 0.0f;
          if (mu > 1000000.0f) mu = 0.0f;
          mv[(size_t)num_bams + bi] = mu;
        }
      }
    }
    depthProfileMark("matrix_materialize");
    if (fragmentsOn) {
      if (!outCols->fragment_output_prefix.empty()) {
        const std::string prefix = outCols->fragment_output_prefix;
        std::ofstream nodes(prefix + ".depth.nodes.tsv");
        std::ofstream samples(prefix + ".depth.samples.tsv");
        std::ofstream binary(prefix + ".depth.f32", std::ios::binary);
        if (!nodes || !samples || !binary) throw std::runtime_error("cannot open fragment depth outputs");
        nodes << "index\tcontig\tlength_bp\tleft_bp\tright_bp\n";
        samples << "sample\tbam\tedge_trim\n";
        for (int bi = 0; bi < num_bams; ++bi)
          samples << bi << '\t' << bamFilePaths[bi] << '\t' << bamEdge[bi] << '\n';
        for (size_t r = 0; r < fragmentTids.size(); ++r) {
          const int32_t t = fragmentTids[r], cl = header->target_len[t];
          nodes << r << '\t' << header->target_name[t] << '\t' << cl << '\t'
                << cl / 2 << '\t' << cl - cl / 2 << '\n';
        }
        binary.write(reinterpret_cast<const char *>(fragmentMeans.data()),
                     fragmentMeans.size() * sizeof(float));
        nodes.flush(); samples.flush(); binary.flush();
        if (!nodes || !samples || !binary) throw std::runtime_error("fragment depth write failed");
      }
      if (outCols->fragment_means) {
        *outCols->fragment_means = std::move(fragmentMeans);
        outCols->fragment_names->reserve(fragmentTids.size());
        for (int t : fragmentTids)
          outCols->fragment_names->emplace_back(header->target_name[t]);
      }
      depthProfileMark("fragment_depth_output");
    }
    // Self-check hook: dump the structured matrix (name, length, per-sample
    // means) so a run can be diffed against one taken with a different
    // --min-contig-length.  Rows are emitted in tid order, so two dumps differ
    // only by which contigs were kept -- the surviving rows must match exactly.
    if (const char *dp = getenv("RABBIT_FUSE_DUMP_DEPTH")) {
      std::ofstream f(dp);
      f.precision(9);
      for (size_t i = 0; i < outCols->names.size(); ++i) {
        f << outCols->names[i] << '\t' << outCols->lens[i];
        const float *mv = outCols->row(i);
        for (size_t j = 0; j < outCols->num_samples; ++j)
          f << '\t' << mv[j];
        f << '\n';
      }
    }
    depthProfileMark("structured_output_done");
    return std::string();
  }

  std::ostringstream out;
  printDepthTable(out, bamFilePaths, intraDepthVariance, bamContigDepths,
                  averageReadSize, percentIdentity, bamContigVariances,
                  header.get(), contigLengthPass, contigDepthPass,
                  minContigDepth, includeEdgeBases,
                  std::min(maxEdgeBases, minAvgRead / 3));
  std::string tsv = out.str();
  depthProfileMark("tsv_materialize");
  // Optional self-check hook: dump the in-memory depth to verify it is
  // byte-identical to the standalone rabbit_depth file.
  if (const char *dp = getenv("RABBIT_FUSE_DUMP_DEPTH")) {
    std::ofstream f(dp);
    f << tsv;
  }
  return tsv;
}

// ── Fused depth from in-memory records (rabbitbin map --fused-depth) ─────────
// `map` produces each sample's coordinate-sorted bam1_t records in memory; we
// accumulate that sample's per-contig depth column directly (no BAM written,
// no re-read), free the records, and at the end format the same MetaBAT depth
// TSV as the BAM path. The per-record filter/overlap logic mirrors
// process_depth_shard EXACTLY (caldepth + pctid + edge), so the output is
// byte-identical to writing the BAM and running depth on it. Accumulation is
// commutative, so processing in sorted order matches the sharded path.

// Accumulate one sample's column. Returns the depth array + sampled avg read.
DepthColumn depth_accumulate_sample(const std::vector<bam1_t *> &recs,
                                    bam_header_t *header, float percentIdentity,
                                    int maxEdgeBases, bool includeEdgeBases,
                                    int minMapQual) {
  CheckRead::_edgeBases() = maxEdgeBases;
  const int32_t n_targets = header->n_targets;
  DepthColumn col;
  col.depth.reset(new CountType[n_targets]());
  // Average read length from the first ~4000 mapped reads (matches the BAM path
  // which samples the first records after the first record voff; both are in
  // coordinate-sorted order).
  int64_t srs = 0, src = 0;
  for (auto *b : recs) {
    if (src >= 4000) break;
    if ((b->core.flag & BAM_FUNMAP) == 0) { srs += b->core.l_qseq; ++src; }
  }
  col.avgRead = src ? (int)(srs / src) : 0;

  const int edge =
      includeEdgeBases ? 0 : std::min(maxEdgeBases, col.avgRead / 3);
  CountType *contigDepths = col.depth.get();

  // Parallelise over CONTIGUOUS record ranges snapped to tid boundaries: the
  // records are coordinate-sorted, so each range owns a disjoint set of tids and
  // writes to disjoint contigDepths[] entries -- no locks, no per-thread copies.
  const size_t N = recs.size();
  int T = omp_get_max_threads();
  if (T < 1) T = 1;
  std::vector<size_t> bounds;
  bounds.push_back(0);
  for (int s = 1; s < T && N > 0; ++s) {
    size_t tgt = (size_t)((double)s / T * N);
    if (tgt <= bounds.back()) continue;
    int32_t tg = recs[tgt]->core.tid;
    while (tgt < N && recs[tgt]->core.tid == tg) ++tgt;  // next tid start
    if (tgt < N && tgt > bounds.back()) bounds.push_back(tgt);
  }
  bounds.push_back(N);
  const int nshard = (int)bounds.size() - 1;

#pragma omp parallel for schedule(dynamic, 1)
  for (int si = 0; si < nshard; ++si) {
    size_t lo = bounds[si], hi = bounds[si + 1];
    DepthCounts none{};
    for (size_t r = lo; r < hi; ++r) {
      bam1_t *b = recs[r];
      int32_t tid = b->core.tid;
      int32_t pos = b->core.pos;
      if ((b->core.flag & BAM_FUNMAP) == 0 && (tid >= n_targets || pos < 0))
        continue;
      if ((b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
          (b->core.mtid < 0 || b->core.mtid >= n_targets))
        continue;
      if (BamNameTrackingChooser::unsupportedRead(b)) continue;
      if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP || b->core.qual < minMapQual)
        continue;
      bam1_t *bb = b;
      if (!CheckRead::checkEnd(bb, header)) {
        bb = CheckRead::fixEndClip(bb, header);
        if (!CheckRead::checkEnd(bb, header)) continue;
      }
      ReadStatistics rs;
      CountType ov =
          caldepth(bb, none, header->target_len[tid], NULL, edge, &rs);
      if (rs.isValid() && rs.getPctId() >= percentIdentity)
        contigDepths[tid] += ov;  // disjoint tid per shard => race-free
    }
  }
  return col;
}

// Format the MetaBAT depth TSV from per-sample columns (after all samples done).
std::string depth_format_table(const std::vector<DepthColumn> &cols,
                               const std::vector<std::string> &sampleNames,
                               bam_header_t *header, float percentIdentity,
                               int minContigLength, float minContigDepth,
                               int maxEdgeBases, bool includeEdgeBases,
                               bool intraDepthVariance) {
  const int num_bams = (int)cols.size();
  const int32_t n_targets = header->n_targets;
  BoolVector contigLengthPass(n_targets, false), contigDepthPass(n_targets, true);
  for (int32_t i = 0; i < n_targets; i++)
    contigLengthPass[i] = ((int)header->target_len[i] >= minContigLength);

  CountTypeMatrix bamContigDepths(num_bams);
  VarianceTypeMatrix bamContigVariances(num_bams);
  std::vector<int> averageReadSize(num_bams, 0);
  int minAvgRead = INT_MAX;
  for (int bi = 0; bi < num_bams; bi++) {
    bamContigDepths[bi] = cols[bi].depth;
    averageReadSize[bi] = cols[bi].avgRead;
    if (minAvgRead > averageReadSize[bi]) minAvgRead = averageReadSize[bi];
    if (intraDepthVariance)
      bamContigVariances[bi].assign(n_targets, VarianceType());
  }
  if (intraDepthVariance) {
    for (int bi = 0; bi < num_bams; bi++) {
      const int edge =
          includeEdgeBases ? 0 : std::min(maxEdgeBases, averageReadSize[bi] / 3);
      const CountType *cd = bamContigDepths[bi].get();
      auto &vars = bamContigVariances[bi];
      for (int32_t t = 0; t < n_targets; t++) {
        int32_t cl = header->target_len[t];
        int32_t adj = (cl > 2 * edge + 1) ? (cl - 2 * edge) : cl;
        vars[t].mean = (adj > 2) ? (float)((double)cd[t] / adj) : 0.0f;
        vars[t].variance = 0.0f;
      }
    }
  }
  std::ostringstream out;
  printDepthTable(out, sampleNames, intraDepthVariance, bamContigDepths,
                  averageReadSize, percentIdentity, bamContigVariances, header,
                  contigLengthPass, contigDepthPass, minContigDepth,
                  includeEdgeBases, std::min(maxEdgeBases, minAvgRead / 3));
  return out.str();
}

// ── Generic depth (BAM or CRAM), reference-aware ────────────────────────────
// The fast in-mem path above reads raw BGZF records and is BAM-only. CRAM needs
// the htslib codec + a reference, so this path uses the standard sam_open /
// sam_read1 loop (per file, parallel across files). Slower than the sharded BAM
// path but correct for CRAM and reference-validated BAM. Produces the same
// MetaBAT/JGI depth table format.
std::string compute_depth_tsv_generic(const StringVector &bamFilePaths,
                                      float percentIdentity, int minContigLength,
                                      float minContigDepth, int maxEdgeBases,
                                      bool includeEdgeBases,
                                      bool intraDepthVariance, int numThreads,
                                      const std::string &referenceFasta) {
  const int num_bams = (int)bamFilePaths.size();
  if (num_bams < 1)
    throw std::runtime_error("compute_depth_tsv_generic: no input files");
  CheckRead::_edgeBases() = maxEdgeBases;
  omp_set_dynamic(0);
  const int minMapQual = 0;

  auto open_with_ref = [&](const std::string &path) -> htsFile * {
    htsFile *fp = sam_open(path.c_str(), "r");
    if (fp && !referenceFasta.empty())
      hts_set_fai_filename(fp, referenceFasta.c_str());
    return fp;
  };

  // Consolidated header from the first file.
  htsFile *hf0 = open_with_ref(bamFilePaths[0]);
  if (!hf0) throw std::runtime_error("compute_depth_tsv_generic: cannot open " + bamFilePaths[0]);
  bam_hdr_t *H = sam_hdr_read(hf0);
  if (!H) { hts_close(hf0); throw std::runtime_error("compute_depth_tsv_generic: cannot read header"); }
  const int32_t n_targets = H->n_targets;

  BoolVector contigLengthPass(n_targets, false), contigDepthPass(n_targets, true);
  for (int32_t i = 0; i < n_targets; i++)
    contigLengthPass[i] = ((int)H->target_len[i] >= minContigLength);

  CountTypeMatrix bamContigDepths(num_bams);
  VarianceTypeMatrix bamContigVariances(num_bams);
  std::vector<int> averageReadSize(num_bams, 0);
  for (int bi = 0; bi < num_bams; bi++) {
    bamContigDepths[bi].reset(new CountType[n_targets]());
    if (intraDepthVariance) bamContigVariances[bi].assign(n_targets, VarianceType());
  }

  omp_set_num_threads(std::min(numThreads, num_bams));
#pragma omp parallel for schedule(dynamic, 1)
  for (int bi = 0; bi < num_bams; bi++) {
    // Pass 1: sample average read length.
    int avgRead = 0;
    {
      htsFile *fp = open_with_ref(bamFilePaths[bi]);
      if (fp) {
        bam_hdr_t *h = sam_hdr_read(fp);
        if (h) {
          bam1_t *b = bam_init1();
          int64_t srs = 0, src = 0; const int kSample = 4000;
          while (src < kSample && sam_read1(fp, h, b) >= 0)
            if ((b->core.flag & BAM_FUNMAP) == 0) { srs += b->core.l_qseq; ++src; }
          bam_destroy1(b);
          avgRead = src ? (int)(srs / src) : 0;
          bam_hdr_destroy(h);
        }
        hts_close(fp);
      }
    }
    averageReadSize[bi] = avgRead;
    const int edge = includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3);

    // Pass 2: accumulate per-contig depth.
    htsFile *fp = open_with_ref(bamFilePaths[bi]);
    if (!fp) continue;
    bam_hdr_t *h = sam_hdr_read(fp);
    if (!h) { hts_close(fp); continue; }
    CountType *cd = bamContigDepths[bi].get();
    DepthCounts none{};
    bam1_t *b = bam_init1();
    while (sam_read1(fp, h, b) >= 0) {
      int32_t tid = b->core.tid;
      if (tid < 0 || tid >= n_targets) continue;
      if ((b->core.flag & BAM_FUNMAP) == 0 && b->core.pos < 0) continue;
      if ((b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
          (b->core.mtid < 0 || b->core.mtid >= n_targets)) continue;
      if (BamNameTrackingChooser::unsupportedRead(b)) continue;
      if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP || b->core.qual < minMapQual) continue;
      if (!CheckRead::checkEnd(b, h)) {
        b = CheckRead::fixEndClip(b, h);
        if (!CheckRead::checkEnd(b, h)) continue;
      }
      ReadStatistics rs;
      CountType ov = caldepth(b, none, h->target_len[tid], NULL, edge, &rs);
      if (rs.isValid() && rs.getPctId() >= percentIdentity) cd[tid] += ov;
    }
    bam_destroy1(b);
    bam_hdr_destroy(h);
    hts_close(fp);
  }

  int minAvgRead = INT_MAX;
  for (int bi = 0; bi < num_bams; bi++)
    if (averageReadSize[bi] && minAvgRead > averageReadSize[bi]) minAvgRead = averageReadSize[bi];
  if (minAvgRead == INT_MAX) minAvgRead = 0;

  if (intraDepthVariance) {
    for (int bi = 0; bi < num_bams; bi++) {
      const int edge = includeEdgeBases ? 0 : std::min(maxEdgeBases, averageReadSize[bi] / 3);
      const CountType *cd = bamContigDepths[bi].get();
      auto &vars = bamContigVariances[bi];
      for (int32_t t = 0; t < n_targets; t++) {
        int32_t cl = H->target_len[t];
        int32_t adj = (cl > 2 * edge + 1) ? (cl - 2 * edge) : cl;
        vars[t].mean = (adj > 2) ? (float)((double)cd[t] / adj) : 0.0f;
        vars[t].variance = 0.0f;
      }
    }
  }

  std::ostringstream out;
  printDepthTable(out, bamFilePaths, intraDepthVariance, bamContigDepths,
                  averageReadSize, percentIdentity, bamContigVariances,
                  H, contigLengthPass, contigDepthPass, minContigDepth,
                  includeEdgeBases, std::min(maxEdgeBases, minAvgRead / 3));
  bam_hdr_destroy(H);
  hts_close(hf0);
  return out.str();
}

#ifndef RABBIT_DEPTH_NO_MAIN
int main(int argc, char *argv[]) {

  // set and parse options
  float percentIdentity = (float)97 / (float)100.0;
  string outputTableFile, pairedContigsFile, unmappedFastqFile,
      referenceFastaFile;
  string outputReadStatsFile, outputGCFile, outputKmersFile;
  int gcWindow = 100;
  int shredLength = 16000, shredDepth = 5, minContigLength = 1, minMapQual = 0;
  float weightMapQual = 0.0;
  bool normalizeWeightMapQual = false;
  float minContigDepth = 0;
  bool intraDepthVariance = true;
  bool showDepth = false;
  bool includeEdgeBases = false;
  int maxEdgeBases = 75;
  bool checkpoint = false;

  while (1) {
    int option_index = 0;
    int c = getopt_long(argc, argv, "h", long_options, &option_index);
    if (c == -1)
      break;
    switch (c) {
    case 0:
      if (strcmp(long_options[option_index].name, "help") == 0) {
        usage();
        exit(0);
      } else if (strcmp(long_options[option_index].name, "percentIdentity") ==
                 0) {
        percentIdentity = atoi(optarg) / 100.0;
        cerr << "Minimum percent identity for a mapped read: "
             << percentIdentity << endl;
      } else if (strcmp(long_options[option_index].name, "outputDepth") == 0) {
        outputTableFile = optarg;
        cerr << "Output depth matrix to " << outputTableFile << endl;
      } else if (strcmp(long_options[option_index].name, "checkpoint") == 0) {
        checkpoint = true;
      } else if (strcmp(long_options[option_index].name, "outputReadStats") ==
                 0) {
        outputReadStatsFile = optarg;
        cerr << "Output Read Stats file to " << outputReadStatsFile << endl;
      } else if (strcmp(long_options[option_index].name, "outputGC") == 0) {
        outputGCFile = optarg;
        cerr << "Output GC stats file to " << outputGCFile << endl;
      } else if (strcmp(long_options[option_index].name, "gcWindow") == 0) {
        gcWindow = atoi(optarg);
        cerr << "GC sliding window: " << gcWindow << endl;
      } else if (strcmp(long_options[option_index].name, "outputKmers") == 0) {
        outputKmersFile = optarg;
        cerr << "Output Perfect Kmers file to " << outputKmersFile << endl;
      } else if (strcmp(long_options[option_index].name, "pairedContigs") ==
                 0) {
        pairedContigsFile = optarg;
        cerr << "Output pairedContigs lower triangle to " << pairedContigsFile
             << endl;
      } else if (strcmp(long_options[option_index].name, "unmappedFastq") ==
                 0) {
        unmappedFastqFile = optarg;
        cerr << "Output Unmapped Fastq to " << unmappedFastqFile << endl;
      } else if (strcmp(long_options[option_index].name, "referenceFasta") ==
                 0) {
        referenceFastaFile = optarg;
        cerr << "Reference fasta file " << referenceFastaFile << endl;
      } else if (strcmp(long_options[option_index].name, "shredLength") == 0) {
        shredLength = atoi(optarg);
        cerr << "shredLength: " << shredLength << endl;
      } else if (strcmp(long_options[option_index].name, "shredDepth") == 0) {
        shredDepth = atoi(optarg);
        cerr << "shredDepth: " << shredDepth << endl;
      } else if (strcmp(long_options[option_index].name, "minContigLength") ==
                 0) {
        minContigLength = atoi(optarg);
        cerr << "minContigLength: " << minContigLength << endl;
      } else if (strcmp(long_options[option_index].name, "minMapQual") == 0) {
        minMapQual = atoi(optarg);
        cerr << "minMapQual: " << minMapQual << endl;
      } else if (strcmp(long_options[option_index].name, "weightMapQual") ==
                 0) {
        weightMapQual = atof(optarg);
        cerr << "weightMapQual: " << weightMapQual << endl;
      } else if (strcmp(long_options[option_index].name, "minContigDepth") ==
                 0) {
        minContigDepth = atof(optarg);
        cerr << "minContigDepth: " << minContigDepth << endl;
      } else if (strcmp(long_options[option_index].name,
                        "noIntraDepthVariance") == 0) {
        intraDepthVariance = false;
        cerr << "Calculating intra contig depth variance\n";
      } else if (strcmp(long_options[option_index].name, "showDepth") == 0) {
        showDepth = true;
        cerr << "Outputing a .depth file for each bam\n";
      } else if (strcmp(long_options[option_index].name, "includeEdgeBases") ==
                 0) {
        includeEdgeBases = true;
        cerr << "Edge bases will be included in all calculations\n";
      } else if (strcmp(long_options[option_index].name, "maxEdgeBases") == 0) {
        maxEdgeBases = atoi(optarg);
        cerr << "Edge bases will be included up to " << maxEdgeBases
             << " bases\n";
      } else {
        usage();
        cerr << "Unrecognized option: " << long_options[option_index].name
             << endl;
        exit(1);
      }
      break;
    default:
      usage();
      exit(0);
    };
  }
  if (argc - optind < 1) {
    usage();
    if (argc - optind < 1)
      cerr << "You must specify one or more bam files\n\n";
    return 0;
  }
  CheckRead::_edgeBases() = maxEdgeBases;

  cerr << "rabbit_depth " << RabbitBin_VERSION << " "
       << RabbitBin_BUILD_DATE << endl;
  // The standalone depth tool accepts its explicit limit via the environment.
  rb_threads::configure(getenv("OMP_NUM_THREADS") ? omp_get_max_threads() : 0);
  cerr << "Running with " << omp_get_max_threads()
       << " threads to save memory you can reduce the number of threads with "
          "the OMP_NUM_THREADS variable"
       << endl;
  cerr << "Output matrix to "
       << (outputTableFile.empty() ? "STDOUT" : outputTableFile.c_str())
       << endl;
  if (checkpoint)
    cerr << "Writing checkpoints as each bam has been processed" << endl;
  else
    cerr << "Not writing checkpoints, all depths will be in memory -- You can "
            "save memory by using --checkpoint"
         << endl;

  // assign names and allocate samfile handles
  BamFileVector bams;
  StringVector bamFilePaths;
  for (int i = optind; i < argc; i++) {
    bamFilePaths.push_back(argv[i]);
  }
  int num_bams = bamFilePaths.size();
  int largest_contig = 0;

  bool store_sequences = !outputGCFile.empty() | !outputKmersFile.empty() |
                         !outputReadStatsFile.empty();
  std::vector<string> referenceSequences;
  std::vector<int> referenceSequenceLens;
  std::vector<string> referenceSequenceNames;
  // The reference FASTA is read only to VALIDATE the contig set/lengths against
  // the BAM header (the depth math uses header->target_len). For the plain
  // sharded fast path we can skip the multi-second serial 3.8GB parse entirely.
  bool skip_fasta = pairedContigsFile.empty() && unmappedFastqFile.empty() &&
                    !checkpoint && !store_sequences && !showDepth &&
                    getenv("RABBIT_DEPTH_NO_SHARD") == NULL;
  if (!referenceFastaFile.empty() && !skip_fasta) {
    cout << "Reading reference fasta file: " << referenceFastaFile << endl;
    KseqReader reference(referenceFastaFile);
    while (reference.hasNext()) {
      auto seq = reference.getSeq();
      auto sz = seq.length();
      referenceSequenceLens.push_back(sz);
      if (sz > largest_contig)
        largest_contig = sz;
      if (store_sequences)
        referenceSequences.push_back(seq);
      referenceSequenceNames.push_back(reference.getName());
    }
    cout << "... " << referenceSequenceLens.size() << " sequences" << endl;
    if (referenceSequenceLens.empty()) {
      cerr << "ERROR: the reference was empty!: " << referenceFastaFile << endl;
      exit(1);
    }
  }

  SafeOfstream *readStats = NULL;
  if (!outputReadStatsFile.empty()) {
    readStats = new SafeOfstream(outputReadStatsFile.c_str());
    writeReadStatsHeader(*readStats);
  }

  std::vector<float> refGC;
  ReadGCStats readGCStats;

  std::vector<std::vector<uint8_t>> refGCWindows;
  if (!outputGCFile.empty() && !referenceSequences.empty()) {
    if (gcWindow <= 0) {
      cerr << "ERROR: gcWindow must be greater than 0" << endl;
      exit(1);
    }
    refGC.resize(101, 0);
    readGCStats.resize(101, RunningStats());
    refGCWindows.resize(referenceSequences.size());
    int skippedShortContigs = 0;
    for (long i = 0; i < (long)referenceSequences.size(); i++) {
      std::vector<uint8_t> &refGCs = refGCWindows[i];
      const size_t seqLen = referenceSequences[i].length();
      if (seqLen < (size_t)gcWindow) {
        skippedShortContigs++;
        continue;
      }
      const size_t numWindows = seqLen - gcWindow + 1;
      refGCs.reserve(numWindows);
      for (size_t j = 0; j < numWindows; j++) {
        int gc = getGC(referenceSequences[i].c_str() + j, gcWindow, false);
        refGCs.push_back(gc);
      }
    }
    if (skippedShortContigs > 0) {
      cerr << "Skipping GC window calculations for " << skippedShortContigs
           << " contigs shorter than gcWindow=" << gcWindow << endl;
    }
  }

  // open first bam
  bams.resize(num_bams);
  BamFile &firstBam = bams[0];
  BamHeaderT header;
  bool preprocess_complete = false;
  if (checkpoint) {
    cerr << "Opening the first bam file for a baseline header: "
         << bamFilePaths[0] << endl;
    firstBam = BamUtils::openBam(bamFilePaths[0], false);
    header = firstBam.header;
  } else if (skip_fasta) {
    // Fast (sharded) path: only the consolidated header is needed (each shard
    // opens its own handle), so parse ONE header instead of all num_bams.
    cerr << "Opening first bam for header (sharded fast path)" << endl;
    firstBam = BamUtils::openBam(bamFilePaths[0], false);
    header = firstBam.header;
    preprocess_complete = true;
  } else {
    cerr << "Opening all bam files and validating headers" << endl;
    header = BamUtils::openBamsAndConsolidateHeaders(bamFilePaths, bams, false);
    preprocess_complete = true;
  }

  assert(header.get() != NULL);
  BoolVector contigLengthPass, contigDepthPass;
  contigLengthPass.resize(header->n_targets);
  contigDepthPass.resize(header->n_targets, true);
  if (!referenceSequenceLens.empty() &&
      header->n_targets != (long)referenceSequenceLens.size()) {
    cerr << "Error: referenceFile: " << referenceFastaFile
         << " is not the same as in the bam headers! (targets: "
         << header->n_targets << " from the bam vs "
         << referenceSequenceLens.size() << " from the ref)" << endl;
    if (referenceSequenceLens.empty())
      cerr << "no reference was loaded for " << referenceFastaFile << endl;
    exit(1);
  }
  for (int32_t i = 0; i < header->n_targets; i++) {
    if ((int)header->target_len[i] >= minContigLength) {
      contigLengthPass[i] = true;
    } else {
      contigLengthPass[i] = false;
    }
    if (!referenceSequenceLens.empty() &&
        header->target_len[i] != referenceSequenceLens[i]) {
      cerr << "Error: referenceFile: " << referenceFastaFile << " contig " << i
           << " is not the same as in the bam headers (bam reports "
           << header->target_name[i] << " with " << header->target_len[i]
           << " len, reference loaded " << referenceSequenceNames[i] << " with "
           << referenceSequenceLens[i] << " len)! " << endl;
      exit(1);
    }
  }

  // make vector of unmappedFastq files, to reuse
  std::vector<gzipFileBufPtr> bamUnmappedFastqof;
  bamUnmappedFastqof.resize(num_bams);

  // allocate memory for depth and optionally variance matrixes
  CountTypeMatrix bamContigDepths;
  bamContigDepths.resize(num_bams);
  vector<int> averageReadSize;
  averageReadSize.resize(num_bams, 0);

  VarianceTypeMatrix bamContigVariances;
  if (intraDepthVariance) {
    bamContigVariances.resize(num_bams);
    if (!checkpoint) {
      VarianceType dummy;
      for (int i = 0; i < (int)num_bams; i++) {
        bamContigVariances[i].resize(header->n_targets, dummy);
      }
    }
  }

  std::vector<NameBamMap> bamReadIds;
  bamReadIds.resize(num_bams);

  int numThreads = 1;
#pragma omp parallel
  {
    if (omp_get_thread_num() == 0)
      numThreads = omp_get_num_threads();
#pragma omp for reduction(max : largest_contig)
    for (int64_t i = 0; i < (int64_t)header->n_targets; i++)
      if (header->target_len[i] > largest_contig)
        largest_contig = header->target_len[i];
  }
  // Full online-core count, captured before the per-bam cap below; the
  // contig-sharded fast path uses ALL cores, not just num_bams.
  const int g_full_threads = numThreads;
#ifdef USE_RABBITBAM
  const int rbam_total_threads = numThreads;
  int rbam_read_threads =
      std::max(1, rbam_total_threads / std::max(1, (int)num_bams));
#endif
  if (numThreads > (int)num_bams) {
    numThreads = num_bams;
    omp_set_num_threads(numThreads);
  }
  std::vector<PairedCountTypeMatrix> bamPairedContigs;
  bamPairedContigs.resize(numThreads);

  if (!pairedContigsFile.empty()) {
    cerr << "Allocating pairedContigs matrix: "
         << (numThreads * header->n_targets * sizeof(PairedCountType) / 1024 /
             1024)
         << " MB over " << numThreads << " threads" << endl;

#pragma omp parallel for schedule(static, 1)
    for (int threadNum = 0; threadNum < numThreads; threadNum++) {

      PairedCountTypeMatrix &pairedContigs = bamPairedContigs[threadNum];
      PairedCountType empty;
      pairedContigs.resize(header->n_targets, empty);
      assert((int)pairedContigs.size() == header->n_targets);
      for (int64_t i = 0; i < (int64_t)header->n_targets; i++) {
        if (!pairedContigs[i].empty())
          throw;
      }
    }
  }

  cerr << "Processing bam files with largest_contig=" << largest_contig << endl;
  bool hasAnyPairedContigs = false;

  // preallocate all forking for unmapped fastq, so we do not fork when memory
  // is tight
  if (!unmappedFastqFile.empty()) {
#pragma omp parallel for
    for (int bamIdx = 0; bamIdx < (int)num_bams; bamIdx++) {
      string name =
          unmappedFastqFile + "-" + bamFilePaths[bamIdx] + ".fastq.gz";
      bamUnmappedFastqof[bamIdx] = gzipOutputFile(name);
#pragma omp critical(OUTPUT)
      cerr << "Outputting any unmapped reads to " << name << endl;
    }
  }
  MappedKmersStats *ourMappedKmersStats = NULL;
  if (!outputKmersFile.empty() && !referenceSequences.empty()) {
    ourMappedKmersStats = new MappedKmersStats();
  }
  // Shared by both code paths (used after the consumer loop and at output).
  bool isSorted = true;
  int minAvgRead = maxEdgeBases * 3;
  vector<string> partialFiles(num_bams);

  // ── Fast path: contig-sharded means-only depth (see process_depth_shard) ──
  bool plain_mode = pairedContigsFile.empty() && unmappedFastqFile.empty() &&
                    !checkpoint && readGCStats.empty() &&
                    outputKmersFile.empty() && outputReadStatsFile.empty() &&
                    !showDepth && referenceSequences.empty() && weightMapQual == 0.0;
  bool use_sharded = plain_mode && getenv("RABBIT_DEPTH_NO_SHARD") == NULL;
  std::vector<DepthShard> shards;
  std::vector<int> sampledAvgRead(num_bams, 0);
  std::vector<B2Shard> b2shards;
  std::vector<uint64_t> bamHdrVoff(num_bams, 0);
  if (use_sharded) {
    // Many shards, balanced by COMPRESSED BYTES (≈ read count ≈ decode work),
    // not contig length: high-coverage contigs hold far more reads per base, so
    // length-balanced shards leave decode badly skewed (→ idle cores). Shards
    // are cut directly at compressed BGZF block boundaries in the BAM.
    double shard_mult = 24.0;
    if (const char *e = getenv("RABBIT_DEPTH_SHARD_MULT"))
      shard_mult = atof(e) > 0 ? atof(e) : shard_mult;
    const int shards_per_bam =
        std::max(1, (int)std::lround((double)g_full_threads * shard_mult / num_bams));

    // BAM-only byte-range parallel scan by default; route A is available as an
    // explicit whole-file fallback.
    // Parallel, bounded-memory header traversal for every BAM.
    std::atomic<bool> hdrOk{true};
    omp_set_num_threads(std::min(g_full_threads, (int)num_bams));
#pragma omp parallel for schedule(dynamic, 1)
    for (int bi = 0; bi < (int)num_bams; bi++) {
      uint64_t voff = 0;
      int ar = 0;
      if (!bam_header_end_and_avgread(bamFilePaths[bi], header->n_targets,
                                      voff, ar)) {
        hdrOk = false;
        continue;
      }
      sampledAvgRead[bi] = ar;
      bamHdrVoff[bi] = voff;
    }
    if (!hdrOk) {
      cerr << "Some BAMs could not be read; using the per-BAM fallback" << endl;
      use_sharded = false;
    } else {
      const char *b2env = getenv("RABBIT_DEPTH_B2");
      const bool useB2 = (!b2env || atoi(b2env) != 0);
      if (!useB2) {
        int budget = std::max(1, g_full_threads / (int)num_bams);
        if (const char *e = getenv("RABBIT_DEPTH_BAM_MT")) {
          int v = atoi(e);
          if (v > 0)
            budget = v;
        }
        cerr << "[depth] BAM-only route A whole-file scan ("
             << num_bams << " BAMs, bgzf_mt=" << budget << " each)" << endl;
        for (int bi = 0; bi < (int)num_bams; bi++)
          shards.push_back(
              DepthShard{bi, 0, header->n_targets, bamHdrVoff[bi], true, budget});
      } else {
        int sper = shards_per_bam;
        if (const char *e = getenv("RABBIT_DEPTH_B2_SHARDS")) {
          int v = atoi(e);
          if (v > 0)
            sper = v;
        }
        std::vector<std::vector<B2Shard>> perBamB2(num_bams);
        std::atomic<bool> boundaryOk{true};
        omp_set_num_threads(std::min(g_full_threads, (int)num_bams));
#pragma omp parallel for schedule(dynamic, 1)
        for (int bi = 0; bi < (int)num_bams; bi++) {
          FILE *f = fopen(bamFilePaths[bi].c_str(), "rb");
          if (!f) {
            boundaryOk = false;
            continue;
          }
          fseeko(f, 0, SEEK_END);
          uint64_t fsize = (uint64_t)ftello(f);
          const uint64_t hdrCoff = bamHdrVoff[bi] >> 16;
          if (fsize <= hdrCoff) {
            fclose(f);
            boundaryOk = false;
            continue;
          }
          std::vector<uint64_t> bnd{hdrCoff};
          for (int k = 1; k < sper; k++) {
            uint64_t target =
                hdrCoff + (uint64_t)((double)k / sper *
                                     (double)(fsize - hdrCoff));
            uint64_t c = find_next_bgzf_block(f, target, fsize);
            if (c < fsize && c > bnd.back())
              bnd.push_back(c);
          }
          fclose(f);
          std::vector<B2Shard> sv;
          sv.reserve(bnd.size());
          for (size_t i = 0; i < bnd.size(); i++) {
            uint64_t start =
                (i == 0) ? bamHdrVoff[bi] : (bnd[i] << 16);
            uint64_t end = (i + 1 < bnd.size()) ? bnd[i + 1] : fsize;
            sv.push_back(
                B2Shard{bi, start, end, /*needResync=*/i != 0});
          }
          perBamB2[bi] = std::move(sv);
        }
        if (!boundaryOk) {
          cerr << "Some BAM byte ranges could not be built; using the per-BAM "
                  "fallback"
               << endl;
          use_sharded = false;
        } else {
          b2shards = schedule_bam_ranges(perBamB2, g_full_threads);
          cerr << "[depth] BAM-only route B2 byte-range parallel scan ("
               << num_bams << " BAMs, " << b2shards.size()
               << " shards, ~" << sper << "/BAM)" << endl;
        }
      }
    }
  }

  if (use_sharded) {
    cerr << "BAM-sharded depth (means-only): "
         << (shards.size() + b2shards.size())
         << " shards over " << g_full_threads << " threads" << endl;
    for (int bi = 0; bi < (int)num_bams; bi++) {
      bamContigDepths[bi].reset(new CountType[header->n_targets]());
      if (intraDepthVariance)
        bamContigVariances[bi].assign(header->n_targets, VarianceType());
      averageReadSize[bi] = sampledAvgRead[bi];
      if (minAvgRead > averageReadSize[bi])
        minAvgRead = averageReadSize[bi];
    }
    omp_set_num_threads(g_full_threads);
#pragma omp parallel for schedule(dynamic, 1)
    for (int s = 0; s < (int)shards.size(); s++) {
      process_depth_shard(shards[s], bamFilePaths[shards[s].bamIdx], header,
                          bamContigDepths[shards[s].bamIdx].get(),
                          percentIdentity, maxEdgeBases, includeEdgeBases,
                          averageReadSize[shards[s].bamIdx], minMapQual);
    }

    // BAM-only route B2: byte-range shards decode+parse in parallel into
    // ordered per-contig partial sums, merged serially. A shard that fails to
    // re-sync marks its BAM for a whole-file (route A) fallback scan.
    if (!b2shards.empty()) {
      std::vector<std::vector<std::pair<int32_t, CountType>>> b2local(
          b2shards.size());
      std::vector<char> shardOk(b2shards.size(), 0);
      omp_set_num_threads(g_full_threads);
#pragma omp parallel for schedule(dynamic, 1)
      for (int s = 0; s < (int)b2shards.size(); s++) {
        const B2Shard &sh = b2shards[s];
        bool ok = process_depth_byterange(
            bamFilePaths[sh.bamIdx], header, sh.startVoff, sh.endCoff,
            sh.needResync, percentIdentity, maxEdgeBases, includeEdgeBases,
            averageReadSize[sh.bamIdx], minMapQual, b2local[s]);
        shardOk[s] = ok ? 1 : 0;
      }
      std::vector<char> bamFailed(num_bams, 0);
      for (size_t s = 0; s < b2shards.size(); ++s)
        if (!shardOk[s]) bamFailed[b2shards[s].bamIdx] = 1;
      for (int s = 0; s < (int)b2shards.size(); s++) {
        if (bamFailed[b2shards[s].bamIdx])
          continue;
        CountType *cd = bamContigDepths[b2shards[s].bamIdx].get();
        for (const auto &kv : b2local[s])
          cd[kv.first] += kv.second;
      }
      std::vector<int> failedBams;
      for (int bi = 0; bi < (int)num_bams; bi++)
        if (bamFailed[bi])
          failedBams.push_back(bi);
      if (!failedBams.empty()) {
        cerr << "[depth] B2 re-sync failed on " << failedBams.size()
             << " BAM(s); whole-file fallback" << endl;
        const int budget = std::max(1, g_full_threads / (int)failedBams.size());
        omp_set_num_threads(std::min(g_full_threads, (int)failedBams.size()));
#pragma omp parallel for schedule(dynamic, 1)
        for (int fi = 0; fi < (int)failedBams.size(); fi++) {
          int bi = failedBams[fi];
          process_depth_shard(
              DepthShard{bi, 0, header->n_targets, bamHdrVoff[bi], true, budget},
              bamFilePaths[bi], header, bamContigDepths[bi].get(),
              percentIdentity, maxEdgeBases, includeEdgeBases,
              averageReadSize[bi], minMapQual);
        }
      }
    }
    // Output reads the per-bam mean from VarianceType.mean. Fill it from the
    // scalar depth sum using calculateVarianceContig's exact formula
    // (mean = sum(edge-trimmed coverage) / adjustedContigLength); variance stays
    // 0 (RabbitBin ignores it). This makes the mean depth byte-identical to the
    // serial path without ever building the per-base array.
    if (intraDepthVariance) {
#pragma omp parallel for schedule(static)
      for (int bi = 0; bi < (int)num_bams; bi++) {
        const int edge =
            includeEdgeBases ? 0 : std::min(maxEdgeBases, averageReadSize[bi] / 3);
        const CountType *cd = bamContigDepths[bi].get();
        auto &vars = bamContigVariances[bi];
        for (int32_t t = 0; t < header->n_targets; t++) {
          int32_t cl = header->target_len[t];
          int32_t adj = (cl > 2 * edge + 1) ? (cl - 2 * edge) : cl;
          vars[t].mean = (adj > 2) ? (float)((double)cd[t] / adj) : 0.0f;
          vars[t].variance = 0.0f;
        }
      }
    }
  } else {
  DepthCounts noDepthCounts{};
  vector<DepthCounts> workingDepthCounts(omp_get_max_threads());
#pragma omp parallel for schedule(dynamic, 1)
  for (int threadIdx = 0; threadIdx < workingDepthCounts.size(); threadIdx++)
    workingDepthCounts[threadIdx].resetBaseCounts(largest_contig + 1,
                                                  weightMapQual > 0.0);

  std::mutex m;
  std::condition_variable cv;
  CountTypeMatrix threadWorkingContigDepths(omp_get_max_threads());
  VarianceTypeMatrix threadWorkingVariance(omp_get_max_threads());

#pragma omp parallel for schedule(static, 1)
  for (int bamIdx = 0; bamIdx < (int)num_bams; bamIdx++) {

    int threadNum = omp_get_thread_num();
    string baseName = get_basename(bamFilePaths[bamIdx]);

    if (checkpoint && bamIdx == 0) {
      // block processing all bam file alignments until preprocessing of contig
      // name 2 id map
      std::lock_guard<std::mutex> lk(m);
#pragma omp critical(OUTPUT)
      cerr << "Thread " << threadNum << " preprocessing contig2id map" << endl;
      BamUtils::preprocessContigNames(header);
      preprocess_complete = true;
      cv.notify_all();
    }

    string checkpoint_depth = partialFiles[bamIdx] =
        outputTableFile + ".partial-" + baseName + ".data";
    if (checkpoint && file_exists(checkpoint_depth)) {
#pragma omp critical(OUTPUT)
      cerr << "partial output for bam " << bamIdx << ": " << baseName
           << " already checkpointed." << endl;
      continue;
    }

    BamFile &myBam = bams[bamIdx];
#pragma omp critical(OUTPUT)
    cerr << "Thread " << threadNum
         << " opening and reading the header for file: " << bamFilePaths[bamIdx]
         << endl;
    if (bamIdx > 0)
      myBam = BamUtils::openBam(bamFilePaths[bamIdx], false, header);
#pragma omp critical(OUTPUT)
    cerr << "Thread " << threadNum
         << " opened the file: " << bamFilePaths[bamIdx] << endl;
    if (checkpoint && !preprocess_complete) {
#pragma omp critical(OUTPUT)
      cerr << "Thread " << threadNum
           << " waiting for preprocessing to complete before reading "
              "alignments in : "
           << bamFilePaths[bamIdx] << endl;
      std::unique_lock<std::mutex> lk(m);
      if (!preprocess_complete) {
        cv.wait(lk, [&preprocess_complete] { return preprocess_complete; });
      }
    }
    ostream *unmappedFastq = NULL;
    if (!unmappedFastqFile.empty()) {
      unmappedFastq = new std::ostream(bamUnmappedFastqof[bamIdx].get());
    }

#pragma omp critical(OUTPUT)
    cerr << "Thread " << threadNum << " processing bam " << bamIdx << ": "
         << myBam.getBamName() << endl;

    // initialize and allocate memory structures
    if (!checkpoint)
      bamContigDepths[bamIdx].swap(threadWorkingContigDepths[threadNum]);
    if (!bamContigDepths[bamIdx])
      bamContigDepths[bamIdx].reset(new CountType[header->n_targets]);
    else
      memset(bamContigDepths[bamIdx].get(), 0,
             header->n_targets * sizeof(CountType));
    if (!bamContigDepths[bamIdx]) {
      cerr << "Could not allocate enough memory to track depth per contig"
           << endl;
      exit(1);
    }

    if (intraDepthVariance) {
      assert(bamContigVariances.size() > bamIdx);
      if (!checkpoint)
        bamContigVariances[bamIdx].swap(threadWorkingVariance[threadNum]);
      if (bamContigVariances[bamIdx].empty()) {
        VarianceType dummy{};
        bamContigVariances[bamIdx].resize(header->n_targets, dummy);
      } else {
        for (auto &x : bamContigVariances[bamIdx])
          x.reset();
      }
    }
    CountType *contigDepths = bamContigDepths[bamIdx].get();
    PairedCountTypeMatrix &pairedContigs = bamPairedContigs[threadNum];
    NameBamMap &readIds = bamReadIds[bamIdx];
    NameBamMap *tempMates = NULL; // new BamNameTrackingChooser();

    int lastMinPos = -1;

    DepthCounts &depthCounts = workingDepthCounts[omp_get_thread_num()];
    std::shared_ptr<std::ofstream> depthFile;
    if (intraDepthVariance || !readGCStats.empty()) {
      depthCounts.resetBaseCounts(largest_contig + 1, weightMapQual > 0.0);
      if (showDepth) {
        depthFile.reset(
            new SafeOfstream(string(myBam.getFilePath() + ".depth").c_str()));
      }
    }

    MappedKmersStats *mappedKmersStats = NULL;
    if (!outputKmersFile.empty() && !referenceSequences.empty()) {
      mappedKmersStats = new MappedKmersStats();
    }
    bam1_t *b = myBam.getBamCache().getBam(),
           *lastBam = myBam.getBamCache().getBam();
    int bytesRead = 0, lastTid = -1, lastPos = 0;
    int64_t readSizes = 0, readCounts = 0, readsWellMapped = 0;
    int &avgRead = averageReadSize[bamIdx];

    CheckRead *check = new CheckRead(avgRead, contigLengthPass, header);
    readIds.setTrackNamer(check); // BamNameMap now manages this memory

    // read the bam file
#ifdef USE_RABBITBAM
    // Per-file parallel reader. Records arrive in file order (== sam_read1
    // order), and b->core.tid is decoded against this file's own @SQ table, the
    // same table sam_read1 would use, so all downstream tid indexing into the
    // consolidated header is identical.
    // 3rd arg (single_parser/is_tgs) MUST be true: it tells BamReader to prime
    // un_comp for the serial getBam1_t() consumer. With false, un_comp is left
    // uninitialised and getBam1_t() dereferences garbage.
    BamReader *rbamReader =
        new BamReader(bamFilePaths[bamIdx], rbam_read_threads, true);
#endif
    while (true) {
      std::swap(b, lastBam);
#ifdef USE_RABBITBAM
      if (!rbamReader->getBam1_t(b))
        break;
      bytesRead = 1;  // success sentinel (matches sam_read1 >= 0)
#elif defined(LEGACY_SAMTOOLS)
      bytesRead = samread(myBam, b);
      if (bytesRead <= 0)
        break;
#else
      bytesRead = sam_read1(myBam, header.get(), b);
      if (bytesRead < 0)
        break;
#endif

      int32_t tid = b->core.tid;
      int32_t pos = b->core.pos;
      readSizes += b->core.l_qseq;
      readCounts++;
      if (tid >= 0) {
        if (lastTid > tid || (lastTid == tid && lastPos > pos)) {
#pragma omp critical(BAM_WARN_UNSORTED)
          cerr << "ERROR: the bam file '" << myBam.getBamName()
               << "' is not sorted!" << endl;
          isSorted = false;
          break;
        }
      }

      if (!isSorted) // to show all unsorted bams at once
        break;

      assert(tid == -1 || lastTid <= tid); // ensure this is a sorted bam!
      if ((b->core.flag & BAM_FUNMAP) == 0 &&
          (tid < 0 || tid >= header->n_targets || pos < 0)) {
        warnMalformedBamRead(
            b, "mapped read has an invalid target id or negative position");
        continue;
      }
      if ((b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
          (b->core.mtid < 0 || b->core.mtid >= header->n_targets)) {
        warnMalformedBamRead(
            b, "paired mapped read has a mate target id outside the header");
        continue;
      }
      if (check->unsupportedRead(b)) {
        continue;
      }

      bool printed = false;
      if (unmappedFastq != NULL) {
        if (check->failedMapping(b)) {
          // write, no name tracking
          BamUtils::writeFastqOrStorePair(*unmappedFastq, b, readIds);
          printed = true;
        }
      }
      if ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP ||
          b->core.qual < minMapQual) {
        // exclude this read from counts
        continue;
      }

      if (mappedKmersStats != NULL && !referenceSequences.empty()) {
        mappedKmersStats->addKmerStats(b, referenceSequences);
      }

      avgRead =
          readSizes / readCounts; // running avg.  recalculate after every read
      if (depthCounts && lastTid != tid) {
        // calculate statistics for the previous contig

        if (lastTid >= 0) {
          if (intraDepthVariance)
            bamContigVariances[bamIdx][lastTid] = calculateVarianceContig(
                header.get(), lastTid, depthCounts,
                includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3),
                weightMapQual, normalizeWeightMapQual);
          if (!readGCStats.empty() && depthCounts &&
              contigDepths[lastTid] / header->target_len[lastTid] >
                  minContigDepth) {
            addGCCounts(readGCStats, refGCWindows[lastTid], gcWindow,
                        depthCounts);
          }
          if (showDepth)
            *depthFile << getContigDepthByBase(
                header.get(), lastTid, depthCounts,
                includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3),
                weightMapQual);
          while ((tid >= 0 && lastTid < tid) ||
                 (tid < 0 && lastTid < header->n_targets)) {
            if (++lastTid == tid || lastTid >= header->n_targets) {
              lastTid--;
              lastPos = 0;
              break;
            }
            if (intraDepthVariance)
              bamContigVariances[bamIdx][lastTid] = VarianceType();
            if (showDepth) {
              depthCounts.resetBaseCounts(header->target_len[lastTid],
                                          weightMapQual > 0.0);
              *depthFile << getContigDepthByBase(
                  header.get(), lastTid, depthCounts,
                  includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3),
                  weightMapQual);
            }
          }
        }
      } // finish stats for previous contigs

      if (depthCounts && lastTid != tid && tid >= 0) {
        depthCounts.resetBaseCounts(header->target_len[tid],
                                    weightMapQual > 0.0);
      }
      if (lastTid != tid || lastMinPos < pos - 2500) {
        if (lastTid != tid) {
          lastMinPos = -1;
        } else {
          lastMinPos = pos - 2000;
        }
        if (tempMates != NULL)
          tempMates->erase(tid, lastMinPos);
      }
      lastTid = tid;
      lastPos = pos;

      if ((b->core.flag & BAM_FUNMAP) == 0) {
        // check the end soft clip
        if (!CheckRead::checkEnd(b, header.get())) {
          b = CheckRead::fixEndClip(b, header.get());
          if (!CheckRead::checkEnd(b, header.get())) {
            warnMalformedBamRead(
                b, "skipping mapped read because it still extends beyond the "
                   "reference after end clipping");
            continue;
          }
        }
        // This read is mapped, apply its depth
        ReadStatistics rs;
        const char *refseq = referenceSequences.empty() || b->core.tid < 0 ||
                                     ((b->core.flag & BAM_FUNMAP) == BAM_FUNMAP)
                                 ? NULL
                                 : referenceSequences[b->core.tid].data();
        const int refLen =
            (refseq != NULL && b->core.tid >= 0) ? header->target_len[tid] : -1;
        CountType overlapAdjusted,
            overlapRaw = caldepth(b, noDepthCounts, refLen, refseq, 0,
                                  &rs); // just quickly calculate the overlap
        if (readStats != NULL && !referenceSequences.empty() &&
            b->core.tid >= 0 && rs.isValid()) {
          writeReadStats(*readStats, b, rs,
                         referenceSequences[b->core.tid].data(),
                         header->target_len[b->core.tid]);
        }

        bool failedPctId = !rs.isValid() || rs.getPctId() < percentIdentity;
        // validate this read is a good match
        if (failedPctId) {
          if (unmappedFastq != NULL && !printed) {
            // write & track the name
            if ((b->core.flag & BAM_FPAIRED) == BAM_FPAIRED) {
              string baseName = BamUtils::getBaseName(b);
              if (tempMates != NULL) {
                NameBamMap::iterator it = tempMates->find(baseName);
                if (it != tempMates->end()) {
                  BamUtils::writeFastq(*unmappedFastq, b, it->second);
                  tempMates->erase(it);
                  readIds.erase(baseName);
                  printed = true;
                }
              }
            }
            if (!printed) {
              BamUtils::writeFastqOrStorePair(*unmappedFastq, b, readIds);
              printed = true;
            }
          }
          continue;
        }

        if (depthCounts || !includeEdgeBases) {
          // now apply the overlap to baseCounts and adjust for edges
          overlapAdjusted = caldepth(
              b, depthCounts, header->target_len[tid], refseq,
              includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3));
        } else {
          overlapAdjusted = overlapRaw;
        }
        contigDepths[tid] += overlapAdjusted;
        readsWellMapped++;

        // check for edge read
        if (unmappedFastq != NULL && !printed && check->edgeRead(b)) {
          // print out any edge reads, no name tracking
          BamUtils::writeFastqOrStorePair(*unmappedFastq, b, readIds);
          printed = true;
        }

        if (unmappedFastq != NULL &&
            (b->core.flag & BAM_FPAIRED) == BAM_FPAIRED) {

          string baseName = BamUtils::getBaseName(b);
          // check for mate edge effects
          if (!printed && check->edgeMateRead(b)) {
            // mate is edge and will be printed, not name tracking

            if (tempMates != NULL) {
              NameBamMap::iterator it = tempMates->find(baseName);
              if (it != tempMates->end()) {
                BamUtils::writeFastq(*unmappedFastq, b, it->second);
                tempMates->erase(it);
                readIds.erase(baseName);
                printed = true;
              }
            }
            if (!printed) {
              BamUtils::writeFastqOrStorePair(*unmappedFastq, b, readIds);
              printed = true;
            }
          }
          if (!printed) {
            // print if the pair is already stored to print
            bool stored = BamUtils::writeFastqOrStorePair(*unmappedFastq, b,
                                                          readIds, true);
            printed = true;
            if (!stored && tempMates != NULL) {
              tempMates->insert(baseName, b);
            }
          }
        } // if unmappedFastq && unmapped

        if (!pairedContigsFile.empty() &&
            (b->core.flag & (BAM_FPAIRED | BAM_FMUNMAP)) == BAM_FPAIRED &&
            tid >= 0 && b->core.mtid >= 0) {
          assert(tid < (int)pairedContigs.size());
          PairedCountType &pairedCounts = pairedContigs[tid];
          PairedCountType::iterator it = pairedCounts.find(b->core.mtid);
          if (it != pairedCounts.end()) {
            it->second += overlapRaw;
          } else {
            pairedCounts.insert(
                it, PairedCountType::value_type(b->core.mtid, overlapRaw));
          }

          hasAnyPairedContigs = true;
        }
      } // if mapped
      if (tempMates != NULL)
        delete tempMates;

    } // while read the bam file

#ifdef USE_RABBITBAM
    delete rbamReader;  // joins decompression worker threads
#endif

    if (unmappedFastq != NULL)
      delete unmappedFastq;

    if (mappedKmersStats != NULL && ourMappedKmersStats != NULL) {
#pragma omp critical(MAPPED_KMERS_STATS)
      { *ourMappedKmersStats += *mappedKmersStats; }
      delete mappedKmersStats;
    }

#pragma omp critical(OUTPUT)
    cerr << "Thread " << threadNum << " finished reading bam " << bamIdx << ": "
         << myBam.getBamName() << endl;

    if (!isSorted) // skip
      continue;

    myBam.getBamCache().putBam(b);
    myBam.getBamCache().putBam(lastBam);

    // calculate the statistics for the last contig
    if (intraDepthVariance) {
      while (lastTid >= 0 && lastTid < header->n_targets) {
        assert(bamContigVariances.size() > bamIdx &&
               bamContigVariances[bamIdx].size() > lastTid);
        bamContigVariances[bamIdx][lastTid] = calculateVarianceContig(
            header.get(), lastTid, depthCounts,
            includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3),
            weightMapQual, normalizeWeightMapQual);
        if (!readGCStats.empty() && depthCounts &&
            contigDepths[lastTid] / header->target_len[lastTid] >
                minContigDepth) {
          addGCCounts(readGCStats, refGCWindows[lastTid], gcWindow,
                      depthCounts);
        }

        if (showDepth)
          *depthFile << getContigDepthByBase(
              header.get(), lastTid, depthCounts,
              includeEdgeBases ? 0 : std::min(maxEdgeBases, avgRead / 3),
              weightMapQual);
        lastTid++;
        lastPos = 0;
        if (lastTid < header->n_targets) {
          depthCounts.resetBaseCounts(header->target_len[lastTid],
                                      weightMapQual > 0.0);
        }
      }
    } // intraDepthVariance

    if (checkpoint) {
#pragma omp critical(OUTPUT)
      cerr << "Writing partial output for bam " << bamIdx << ": "
           << myBam.getBamName() << " as " << checkpoint_depth << endl;
      string tmp = checkpoint_depth + ".tmp";
      ofstream out(tmp);
      assert(contigDepths == bamContigDepths[bamIdx].get());

      for (int i = 0; i < header->n_targets; i++) {
        if (intraDepthVariance) {
          auto &bcv = bamContigVariances[bamIdx];
          auto &cv = bcv[i];
          out.write((const char *)&cv, sizeof(VarianceType));
        } else {
          out.write((const char *)(contigDepths + i), sizeof(*contigDepths));
        }
      }
      threadWorkingContigDepths[threadNum].swap(bamContigDepths[bamIdx]);
      if (intraDepthVariance) {
        auto &bcv = bamContigVariances[bamIdx];
        threadWorkingVariance[threadNum].swap(bcv);
      }
      out.close();
      if (rename(tmp.c_str(), checkpoint_depth.c_str()) != 0) {
        cerr << "Could not rename " << tmp << " to " << checkpoint_depth << "! "
             << strerror(errno);
        exit(1);
      }
    } // checkpoint

#pragma omp critical(OUTPUT)
    cerr << "Thread " << threadNum << " finished: " << myBam.getBamName()
         << " with " << readCounts << " reads and " << readsWellMapped
         << " readsWellMapped (" << 100. * readsWellMapped / readCounts << "%)"
         << endl;
    if (readStats != NULL) {
      IOThreadBuffer::flush(*readStats);
    }
    if (!unmappedFastqFile.empty()) {
      writeUnmapedFastqFile(myBam, unmappedFastqFile, header, contigLengthPass,
                            contigDepthPass, bamUnmappedFastqof[bamIdx],
                            bamReadIds[bamIdx]);
    }
    if (bamIdx > 0) {
#pragma omp critical(OUTPUT)
      cerr << "Closing bam " << bamIdx << ": " << myBam.getBamFile() << endl;
      myBam.close();
    }
    if (minAvgRead > avgRead)
      minAvgRead = avgRead;
  } // foreach bamIdx
  workingDepthCounts.clear();
  } // end per-bam (non-sharded) path
  if (!isSorted) {
    cerr << "Please execute 'samtools sort' on unsorted input bam files and "
            "try again!"
         << endl;
    exit(1);
  }

  if (readStats != NULL) {
    IOThreadBuffer::close(*readStats);
    delete readStats;
    readStats = NULL;
  }

  if (ourMappedKmersStats != NULL && !outputKmersFile.empty()) {
    SafeOfstream outkmers(outputKmersFile.c_str());
    ourMappedKmersStats->writeHeader(outkmers);
    ourMappedKmersStats->write(outkmers);
    delete ourMappedKmersStats;
    ourMappedKmersStats = NULL;
  }

  // output the matrix
  streambuf *buf;
  ofstream of;
  if (!outputTableFile.empty() || outputTableFile.compare("-") != 0) {
    of.open(outputTableFile.c_str());
    buf = of.rdbuf();
  } else {
    buf = cout.rdbuf();
  }
  ostream out(buf);
  if (checkpoint) {
    cerr << "All partial depths are written, combining partials into "
         << outputTableFile << endl;
    printDepthTableHeader(out, bamFilePaths, intraDepthVariance);
    vector<ifstream> partials;
    partials.reserve(partialFiles.size());
    for (auto &checkpoint_file : partialFiles) {
      partials.emplace_back(checkpoint_file);
    }
    // read many contigs at a time for each partial file for better IO
    // performance
    const int batch_size = 40960;
    std::vector<ContigDepth> batchContigDepths;
    std::vector<VarianceType> batchContigVariances;
    std::vector<CountType> batchContigDepthsCounts;
    for (int contigIdxStart = 0; contigIdxStart < header->n_targets;
         contigIdxStart += batch_size) {
      batchContigDepths.clear();
      batchContigDepths.resize(batch_size);
      if (intraDepthVariance) {
        batchContigVariances.clear();
        batchContigVariances.resize(batch_size * partials.size());
      } else {
        batchContigDepthsCounts.clear();
        batchContigDepthsCounts.resize(batch_size * partials.size());
      }
      cerr << "Wrote " << contigIdxStart << " of " << header->n_targets << ": "
           << 100.0 * contigIdxStart / header->n_targets << "%\r";
      for (int batchIdx = 0; batchIdx < batch_size; batchIdx++) {
        int contigIdx = contigIdxStart + batchIdx;
        if (contigIdx >= header->n_targets)
          break;
        if (!contigLengthPass[contigIdx])
          continue;
        auto contigLen = header->target_len[contigIdx];
        auto &batchContigDepth = batchContigDepths[batchIdx];

        batchContigDepth = ContigDepth(
            partials.size(), contigLen, includeEdgeBases,
            std::min(maxEdgeBases, minAvgRead / 3), intraDepthVariance);
      }

// read all partials for this batch of contigs into memory for processing
// this is done to reduce the number of IO calls and improve performance
#pragma omp parallel for schedule(static, 1)
      for (int bamIdx = 0; bamIdx < (int)partials.size(); bamIdx++) {
        auto &in = partials[bamIdx];
        if (!in.good())
          throw;
        for (int batchIdx = 0; batchIdx < batch_size; batchIdx++) {
          int contigIdx = contigIdxStart + batchIdx;
          if (contigIdx >= header->n_targets)
            break;
          if (!in.good())
            throw;
          if (intraDepthVariance) {
            in.read((char *)(batchContigVariances.data() + bamIdx * batch_size +
                             batchIdx),
                    sizeof(VarianceType));
          } else {
            CountType depth;
            in.read((char *)(batchContigDepthsCounts.data() +
                             bamIdx * batch_size + batchIdx),
                    sizeof(CountType));
          }
          if (!in.eof() && !in.good())
            throw;
        }
      }

#pragma omp parallel for schedule(static, 1)
      for (int batchIdx = 0; batchIdx < batch_size; batchIdx++) {
        int contigIdx = contigIdxStart + batchIdx;
        if (contigIdx >= header->n_targets)
          continue;
        if (!contigLengthPass[contigIdx])
          continue;
        auto &batchContigDepth = batchContigDepths[batchIdx];
        for (int bamIdx = 0; bamIdx < (int)partials.size(); bamIdx++) {
          if (intraDepthVariance) {
            batchContigDepth.addDepth(
                averageReadSize[bamIdx],
                batchContigVariances[bamIdx * batch_size + batchIdx]);
          } else {
            batchContigDepth.addDepth(
                averageReadSize[bamIdx],
                batchContigDepthsCounts[bamIdx * batch_size + batchIdx]);
          }
        }
      }

      /*
      int bamIdx = 0;
      for (auto &in : partials) {
        if (!in.good())
          throw;
        for (int batchIdx = 0; batchIdx < batch_size; batchIdx++) {
          int contigIdx = contigIdxStart + batchIdx;
          if (contigIdx >= header->n_targets)
            break;
          if (!contigLengthPass[contigIdx])
            continue;
          auto &batchContigDepth = batchContigDepths[batchIdx];
          if (intraDepthVariance) {
            VarianceType variance;
            in.read((char *)&variance, sizeof(VarianceType));
            batchContigDepth.addDepth(averageReadSize[bamIdx], variance);
          } else {
            CountType depth;
            in.read((char *)&depth, sizeof(CountType));
            batchContigDepth.addDepth(averageReadSize[bamIdx], depth);
          }
          if (!in.eof() && !in.good())
            throw;
        }
        bamIdx++;
      }
        */

      // print the depth for this batch of contigs to the output stream
      std::string ss;
      for (int batchIdx = 0; batchIdx < batch_size; batchIdx++) {
        int contigIdx = contigIdxStart + batchIdx;
        if (contigIdx >= header->n_targets)
          break;
        if (!contigLengthPass[contigIdx])
          continue;
        auto &batchContigDepth = batchContigDepths[batchIdx];
        contigDepthPass[contigIdx] = batchContigDepth.printDepth(
            ss, header->target_name[contigIdx], minContigDepth);
      }
      out << ss;
    }
  } else { // not checkpoint
    cerr << "Creating depth matrix file: " << outputTableFile << endl;

    printDepthTable(out, bamFilePaths, intraDepthVariance, bamContigDepths,
                    averageReadSize, percentIdentity, bamContigVariances,
                    header.get(), contigLengthPass, contigDepthPass,
                    minContigDepth, includeEdgeBases,
                    std::min(maxEdgeBases, minAvgRead / 3));
  }
  out.flush();
  of.close();

  bamContigDepths.clear();
  bamContigVariances.clear();

  if (checkpoint)
    for (auto &checkpoint_file : partialFiles)
      unlink(checkpoint_file.c_str());

  if (!referenceFastaFile.empty() && !unmappedFastqFile.empty()) {
    string shredFileName = unmappedFastqFile + "-contigShreds.fasta";
    SafeOfstream shredsOf(shredFileName.c_str());
    cerr << "Outputing shredded contigs to " << shredFileName << endl;
    KseqReader reference(referenceFastaFile);
    int32_t contigIdx = 0;
    while (reference.hasNext()) {
      if (contigLengthPass[contigIdx] && contigDepthPass[contigIdx]) {
        shredFasta(shredsOf, reference.getName(), reference.getSeq(),
                   shredLength, shredDepth, shredLength * 0.10);
      }
      contigIdx++;
    }
  }

  if (!outputGCFile.empty() && !refGCWindows.empty()) {
    for (int contigIdx = 0; contigIdx < (int)refGCWindows.size(); contigIdx++) {
      if (contigDepthPass[contigIdx]) {
        for (int j = 0; j < (int)refGCWindows[contigIdx].size(); j++) {
          refGC[refGCWindows[contigIdx][j]]++;
        }
      }
    }
    SafeOfstream outGC(outputGCFile.c_str());
    outGC << "GC\tRef\tReads\tCoverage\tMean\tVariance\n";
    for (int i = 0; i <= 100; i++) {
      outGC << i << "\t" << refGC[i] << "\t"
            << readGCStats[i].mean() * readGCStats[i].size() << "\t"
            << (refGC[i] > 0
                    ? readGCStats[i].mean() * readGCStats[i].size() / refGC[i]
                    : 0)
            << "\t" << readGCStats[i].mean() << "\t"
            << readGCStats[i].variance() << "\n";
    }
  }

  // output pairedContigs lowerTriangle
  if (!pairedContigsFile.empty() && hasAnyPairedContigs) {
    cerr << "Creating pairedContigs matrix file: " << pairedContigsFile << endl;

    SafeOfstream of(pairedContigsFile.c_str());
    printPairedContigs(of, numThreads, bamPairedContigs, header.get());
  }
  if (!pairedContigsFile.empty() && !hasAnyPairedContigs) {
    cerr << "The data files have no paired contigs to report" << endl;
  }

  cerr << "Closing last bam file" << endl;
  // close the last bam file
  bams[0].close();
  cerr << "Finished" << endl;

  return 0;
}
#endif // RABBIT_DEPTH_NO_MAIN
