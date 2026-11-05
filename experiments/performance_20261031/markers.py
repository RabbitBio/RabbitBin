"""Streaming parallel gene prediction and in-memory HMM search.

Only assembly sequence and the reference marker profiles enter this stage.
All parameters apply to every assembly. Changing predictor requires quality
revalidation; cached marker maps are never an end-to-end input.
"""
import argparse
import concurrent.futures as futures
import gzip
import io
import json
from pathlib import Path
import sys
import time

import pyhmmer
import pyrodigal

HERE = Path(__file__).resolve().parent
METACAT = HERE.parents[2] / 'MetaCAT/MetaCAT'


def profile_database(path):
    # Load the original model-to-marker mapping without importing the CLI.
    namespace = {}
    exec((METACAT / 'marker.py').read_text(), namespace)
    with gzip.open(path, 'rb') as stream:
        with pyhmmer.plan7.HMMFile(stream) as source:
            hmms = list(source)
    thresholds = {}
    for hmm in hmms:
        accession = hmm.accession.decode() if isinstance(hmm.accession, bytes) else hmm.accession
        cutoffs = hmm.cutoffs.trusted if accession.startswith('TIGR') else hmm.cutoffs.gathering
        if cutoffs is None:
            raise ValueError('missing curated cutoff: ' + accession)
        thresholds[accession] = cutoffs[0]
    return hmms, thresholds, namespace['markerHash']


def predict(assembly, output, threads, min_length=1000, chunk_length=0):
    finder = pyrodigal.GeneFinder(meta=True)
    def work(batch):
        buffer = io.StringIO()
        for name, sequence in batch:
            # Optional fixed-length overlapping windows bound pathological
            # long-contig DP work; zero retains whole-sequence prediction.
            windows = [(0, sequence)] if not chunk_length else [
                (i, sequence[i:i+chunk_length+3000]) for i in range(0, len(sequence), chunk_length)]
            for offset, fragment in windows:
                genes = finder.find_genes(fragment)
                genes.write_translations(buffer, sequence_id=name + '_rbpart' + str(offset))
        return buffer.getvalue().encode()
    count = bases = 0
    with pyhmmer.easel.SequenceFile(str(assembly), format='fasta') as source, \
         Path(output).open('wb', buffering=1024*1024) as dest, \
         futures.ThreadPoolExecutor(max_workers=threads) as pool:
        pending = set()
        batch, size = [], 0
        for record in source:
            if len(record) < min_length:
                continue
            name = record.name.decode() if isinstance(record.name, bytes) else record.name
            sequence = record.sequence
            batch.append((name, sequence))
            size += len(sequence)
            count += 1
            bases += len(sequence)
            if size >= 250000:
                pending.add(pool.submit(work, batch))
                batch, size = [], 0
                if len(pending) >= 2*threads:
                    done, pending = futures.wait(pending, return_when=futures.FIRST_COMPLETED)
                    for item in done:
                        dest.write(item.result())
        if batch:
            pending.add(pool.submit(work, batch))
        for item in futures.as_completed(pending):
            dest.write(item.result())
    return {'contigs': count, 'bases': bases}


def search(proteins, database, output, threads):
    hmms, thresholds, marker_hash = profile_database(database)
    with pyhmmer.easel.SequenceFile(str(proteins), digital=True,
                                  alphabet=pyhmmer.easel.Alphabet.amino()) as source:
        block = source.read_block()
    best = {}
    for hits in pyhmmer.hmmer.hmmsearch(hmms, block, cpus=threads):
        accession = hits.query.accession
        if isinstance(accession, bytes): accession = accession.decode()
        threshold = thresholds[accession]
        for hit in hits:
            if not hit.reported or hit.score < threshold:
                continue
            name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            # HMMER tblout rounds to one decimal, as did the old selector.
            score = round(hit.score, 1)
            if name not in best or score > best[name][1]:
                best[name] = (marker_hash[accession], score)
    markers = {}
    for name, (marker, _) in best.items():
        contig = name.rsplit('_rbpart', 1)[0]
        markers.setdefault(contig, set()).add(marker)
    with Path(output).open('w') as dest:
        for name in sorted(markers):
            dest.write(name + '\t' + '\t'.join(map(str, sorted(markers[name]))) + '\n')
    return {'proteins': len(block), 'marker_contigs': len(markers)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--assembly', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p.add_argument('--threads', default=64, type=int)
    p.add_argument('--chunk-length', default=0, type=int)
    p.add_argument('--database', type=Path, default=METACAT/'markers.gz')
    args = p.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    protein = Path(str(args.output)+'.faa')
    start = time.monotonic()
    report = predict(args.assembly, protein, args.threads, chunk_length=args.chunk_length)
    predicted = time.monotonic()
    report.update(prediction_s=predicted-start)
    print(json.dumps(report), flush=True)
    report.update(search(protein, args.database, args.output, args.threads))
    report.update(search_s=time.monotonic()-predicted, total_s=time.monotonic()-start,
                  threads=args.threads, chunk_length=args.chunk_length, min_contig_bp=1000,
                  pyrodigal=pyrodigal.__version__, pyhmmer=pyhmmer.__version__, gold_used=False)
    Path(str(args.output)+'.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
