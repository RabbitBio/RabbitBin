// Native feature preparation for CheckM2 1.1.0 model interoperability.
// Algorithms are intentionally compatible with the released feature definitions,
// including its base-weighted N50, GFF endpoint convention, and module counts.
// Models and external executables are supplied by a separate CheckM2 installation.
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <boost/filesystem.hpp>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#include <fcntl.h>
#include <omp.h>
#include <zlib.h>

extern char** environ;
namespace rb_checkm2 {
namespace fs = boost::filesystem;
using u64 = uint64_t;
const std::string separator = "\xCE\xA9";
const std::string amino = "ACDEFGHIKLMNPQRSTVWY";

std::vector<std::string> split(const std::string& s, char delim) {
    std::vector<std::string> v;
    size_t p = 0, q;
    do { q = s.find(delim, p); v.push_back(s.substr(p, q-p)); p = q+1; }
    while (q != std::string::npos);
    return v;
}
std::ifstream input(const std::string& path, bool binary=false) {
    std::ifstream f(path, binary ? std::ios::in|std::ios::binary : std::ios::in);
    if (!f) throw std::runtime_error("Cannot read " + path);
    return f;
}
std::ofstream output(const std::string& path, bool binary=false) {
    std::ofstream f(path, binary ? std::ios::out|std::ios::binary : std::ios::out);
    if (!f) throw std::runtime_error("Cannot write " + path);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    return f;
}
struct Record { std::string id, seq; };
std::vector<Record> fasta(const std::string& path) {
    gzFile f = gzopen(path.c_str(), "rb");
    if (!f) throw std::runtime_error("Cannot read FASTA " + path);
    gzbuffer(f, 1<<20);
    std::vector<Record> records;
    std::unordered_map<std::string, size_t> seen;
    std::string line;
    std::array<char, 65536> buffer;
    size_t current = size_t(-1);
    try {
        auto consume = [&]() {
            if (!line.empty() && line.back() == '\n') line.pop_back();
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) return;
            if (line[0] == '>') {
                auto id = line.substr(1, line.find(' ',1)-1);
                if (id.empty()) throw std::runtime_error("Empty FASTA identifier in " + path);
                auto it = seen.find(id);
                if (it == seen.end()) {
                    current = records.size(); seen[id] = current;
                    records.push_back({id, {}});
                } else { current = it->second; records[current].seq.clear(); }
            } else {
                if (current == size_t(-1) || line[0] == '@' || line[0] == '+')
                    throw std::runtime_error("Expected FASTA input: " + path);
                records[current].seq += line;
            }
        };
        int bytes;
        while ((bytes=gzread(f, buffer.data(), buffer.size()))>0) {
            const char* begin=buffer.data(); const char* end=begin+bytes;
            while (begin<end) {
                const char* newline=static_cast<const char*>(std::memchr(begin,'\n',end-begin));
                if (!newline) { line.append(begin,end-begin); break; }
                line.append(begin,newline-begin+1); consume(); line.clear(); begin=newline+1;
            }
        }
        if (!line.empty()) {
            // SeqReader.readfq uses line[:-1], including on an unterminated
            // final line. Preserve this reference metadata convention.
            line.pop_back(); consume();
        }
        int code = 0; const char* error = gzerror(f, &code);
        if (code != Z_OK && code != Z_STREAM_END) throw std::runtime_error(error);
    } catch (...) { gzclose(f); throw; }
    gzclose(f);
    return records;
}

int run(const std::vector<std::string>& args, const std::string& stdout_file,
        const std::string& stderr_file) {
    std::vector<char*> argv;
    for (const auto& a: args) argv.push_back(const_cast<char*>(a.c_str()));
    argv.push_back(nullptr);
    posix_spawn_file_actions_t actions;
    int e = posix_spawn_file_actions_init(&actions);
    if (e) throw std::runtime_error("Cannot prepare process: " + std::string(strerror(e)));
    e = posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO,
                    stdout_file.c_str(), O_CREAT|O_TRUNC|O_WRONLY, 0666);
    if (!e) e = posix_spawn_file_actions_addopen(&actions, STDERR_FILENO,
                    stderr_file.c_str(), O_CREAT|O_APPEND|O_WRONLY, 0666);
    pid_t pid = -1;
    if (!e) e = posix_spawnp(&pid, argv[0], &actions, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&actions);
    if (e) throw std::runtime_error("Cannot start " + args[0] + ": " + strerror(e));
    int status;
    while (waitpid(pid, &status, 0) == -1) {
        if (errno != EINTR) throw std::runtime_error("waitpid failed");
    }
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}
u64 coding_bases(const std::string& path, const std::vector<Record>& seqs) {
    std::unordered_map<std::string, std::vector<std::pair<u64,u64>>> intervals;
    auto f = input(path); std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#' || line == "\"") continue;
        auto fields = split(line, '\t');
        if (fields.size() < 5) throw std::runtime_error("Invalid GFF: " + path);
        intervals[fields[0]].emplace_back(std::stoull(fields[3]), std::stoull(fields[4]));
    }
    u64 total = 0;
    for (const auto& seq: seqs) {
        auto it = intervals.find(seq.id);
        if (it == intervals.end()) continue;
        auto& v = it->second;
        std::sort(v.begin(), v.end());
        u64 begin = v[0].first, end = v[0].second;
        for (size_t i=1; i<v.size(); ++i) {
            if (v[i].first <= end+1) end = std::max(end, v[i].second);
            else { total += end-begin+1; begin=v[i].first; end=v[i].second; }
        }
        // CheckM2's array ends at max(end), omitting that final position.
        total += end-begin;
    }
    return total;
}
double weighted_n50(std::vector<u64> lengths, u64 total) {
    if (!total) return 0;
    std::sort(lengths.begin(), lengths.end());
    u64 left=(total-1)/2, right=total/2, cumulative=0, a=0, b=0;
    bool found=false;
    for (u64 length: lengths) {
        cumulative += length;
        if (!found && cumulative > left) { a=length; found=true; }
        if (cumulative > right) { b=length; break; }
    }
    return (double(a)+double(b))/2;
}
struct Bin {
    std::string name, path;
    int table=0;
    double density=0, n50=0, mean_gene=0, gc=0;
    u64 bases=0, contigs=0, max_contig=0;
    std::array<u64,22> meta{};
};
void protein_meta(Bin& b, const std::vector<Record>& proteins) {
    b.meta.fill(0);
    for (const auto& p: proteins) {
        b.meta[20] += p.seq.size();
        // CheckM2 counts uppercase amino acids, retaining '*' in AALength.
        for (char ch: p.seq) {
            size_t i=amino.find(ch);
            if (i != std::string::npos) ++b.meta[i];
        }
    }
    b.meta[21] = proteins.size();
    if (b.meta[21]) b.mean_gene = double(b.meta[20])/b.meta[21];
}
std::vector<Bin> read_manifest(const std::string& path) {
    auto f=input(path); std::string line; std::vector<Bin> bins;
    while (std::getline(f,line)) {
        auto fields=split(line,'\t');
        if (fields.size()!=2 || fields[0].empty() || fields[0].find('/')!=std::string::npos)
            throw std::runtime_error("Invalid bin manifest");
        Bin b; b.name=fields[0]; b.path=fields[1]; bins.push_back(b);
    }
    return bins;
}
bool nonempty(const std::string& p) { return fs::exists(p) && fs::file_size(p)>0; }
void prepare_bin(Bin& b, const std::string& out, const std::string& prodigal,
                 bool genes, int forced_table) {
    std::string prefix=out+"/protein_files/"+b.name;
    if (genes) {
        auto proteins=fasta(b.path);
        auto f=output(prefix+".faa");
        for (const auto& r:proteins) f << '>' << r.id << '\n' << r.seq << '\n';
        protein_meta(b, proteins); return;
    }
    auto seqs=fasta(b.path);
    if (seqs.empty()) throw std::runtime_error("No FASTA records: " + b.path);
    u64 gc=0, at=0; std::vector<u64> lengths;
    for (const auto& seq: seqs) {
        auto len=seq.seq.size(); b.bases+=len; lengths.push_back(len);
        b.max_contig=std::max(b.max_contig,u64(len));
        for (char c:seq.seq) {
            if (c=='G'||c=='C'||c=='g'||c=='c') ++gc;
            if (c=='A'||c=='T'||c=='a'||c=='t') ++at;
        }
    }
    b.contigs=seqs.size(); b.gc=double(gc)/double(gc+at+1);
    b.n50=weighted_n50(lengths,b.bases);
    std::string query=b.path, decompressed;
    if (b.path.size()>3 && b.path.substr(b.path.size()-3)==".gz") {
        decompressed=out+"/work/"+b.name+".fna"; query=decompressed;
        auto f=output(query,true);
        gzFile source=gzopen(b.path.c_str(),"rb");
        if (!source) throw std::runtime_error("Cannot decompress " + b.path);
        std::array<char,65536> buffer; int n;
        try {
            while ((n=gzread(source,buffer.data(),buffer.size()))>0) f.write(buffer.data(),n);
            if (n<0) throw std::runtime_error("Invalid gzip input: " + b.path);
        } catch (...) { gzclose(source); throw; }
        gzclose(source);
    }
    auto tables = forced_table ? std::vector<int>{forced_table} : std::vector<int>{4,11};
    std::map<int,double> density;
    for (int table: tables) {
        std::string stem=prefix+"."+std::to_string(table);
        std::string mode=b.bases<100000 ? "meta" : "single";
        std::vector<std::string> args={prodigal,"-p",mode,"-q","-m","-f","gff","-g",
              std::to_string(table),"-a",stem+".faa","-i",query};
        int status=run(args,stem+".gff",out+"/logs/"+b.name+".prodigal.log");
        if (!nonempty(stem+".faa") && mode=="single") {
            args[2]="meta";
            status=run(args,stem+".gff",out+"/logs/"+b.name+".prodigal.log");
        }
        if (status) throw std::runtime_error("Prodigal failed for " + b.name + "; see logs/");
        density[table]=b.bases ? double(coding_bases(stem+".gff",seqs))/b.bases : 0;
    }
    b.table=forced_table ? forced_table :
        ((density[4]-density[11]>0.05 && density[4]>0.7) ? 4 : 11);
    b.density=density[b.table];
    fs::rename(prefix+"."+std::to_string(b.table)+".faa",prefix+".faa");
    for (int table:tables) {
        fs::remove(prefix+"."+std::to_string(table)+".faa");
        fs::remove(prefix+"."+std::to_string(table)+".gff");
    }
    if (!decompressed.empty()) fs::remove(decompressed);
    protein_meta(b,fasta(prefix+".faa"));
}
void prepare(const std::map<std::string,std::string>& o) {
    auto bins=read_manifest(o.at("manifest")); const auto& out=o.at("out");
    int threads=std::stoi(o.at("threads")), table=std::stoi(o.at("ttable"));
    bool genes=o.at("genes")=="1";
    for (auto dir:{"protein_files","work","logs","diamond_output"}) fs::create_directories(out+"/"+dir);
    std::vector<u64> sizes;
    for (const auto& bin:bins) sizes.push_back(fs::file_size(bin.path));
    std::vector<size_t> order(bins.size()); std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){
        return sizes[a]>sizes[b]; });
    std::vector<std::string> errors(bins.size()); std::atomic<bool> failed{false};
    #pragma omp parallel for schedule(dynamic,1) num_threads(threads)
    for (size_t j=0; j<order.size(); ++j) {
        if (failed.load()) continue;
        size_t i=order[j];
        try { prepare_bin(bins[i],out,o.at("prodigal"),genes,table); }
        catch (const std::exception& e) { errors[i]=e.what(); failed=true; }
    }
    for (const auto& e:errors) if (!e.empty()) throw std::runtime_error(e);
    auto meta=output(out+"/metadata.tsv");
    meta << "Name\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length";
    for (char c:amino) meta << '\t' << c;
    meta << "\tAALength\tCDS\n" << std::setprecision(17);
    std::vector<size_t> active;
    for (const auto& b:bins) {
        if (!b.meta[21]) { std::cerr << "[checkm2] Skipping empty protein file: " << b.name << '\n'; continue; }
        active.push_back(&b-bins.data());
        meta << b.name << '\t' << b.table << '\t' << b.density << '\t' << b.n50
             << '\t' << b.mean_gene << '\t' << b.bases << '\t' << b.gc << '\t' << b.meta[21]
             << '\t' << b.contigs << '\t' << b.max_contig;
        for (auto v:b.meta) meta << '\t' << v;
        meta << '\n';
    }
    if (active.empty()) throw std::runtime_error("No proteins were predicted in the input bins");
    // Match CheckM2.verify_prodigal_output's directory iteration order exactly.
    // DIAMOND's heuristics can depend on the query ordinal; sorting, balancing
    // batches or deduplicating identical proteins can change KO annotations.
    std::unordered_map<std::string,size_t> index;
    for (size_t i:active) index[bins[i].name+".faa"]=i;
    std::vector<size_t> query_order;
    if (genes) query_order=active;  // --genes uses the sorted input file list.
    else for (fs::directory_iterator it(out+"/protein_files"), end; it!=end; ++it) {
        auto found=index.find(it->path().filename().string());
        if (found!=index.end()) query_order.push_back(found->second);
    }
    if (query_order.size()!=active.size()) throw std::runtime_error("Protein directory changed during query preparation");
    size_t batch_count=(query_order.size()+249)/250;
    auto chunks=output(out+"/queries.tsv");
    for (size_t j=0;j<batch_count;++j) {
        std::string path=out+"/work/query_"+std::to_string(j)+".faa";
        auto query=output(path); chunks << path << '\n';
        for (size_t k=j*250;k<std::min(query_order.size(),(j+1)*250);++k) {
            size_t i=query_order[k];
            const auto& b=bins[i];
            for (const auto& r:fasta(out+"/protein_files/"+b.name+".faa"))
                query << '>' << b.name << separator << r.id << '\n' << r.seq << '\n';
        }
    }
    std::cerr << "[checkm2] Prepared " << active.size() << " bins with " << threads << " threads\n";
}
struct Group { bool presence; double divisor; std::vector<size_t> indices; };
void features(const std::map<std::string,std::string>& o) {
    std::unordered_map<std::string,size_t> ko;
    std::vector<Group> groups; std::string line;
    auto schema=input(o.at("schema"));
    while (std::getline(schema,line)) {
        auto f=split(line,'\t');
        if (f[0]=="K") {
            if (!ko.emplace(f.at(1),ko.size()).second) throw std::runtime_error("Duplicate KO in schema");
            continue;
        }
        Group g; g.presence=f[0]!="M"; g.divisor=std::stod(f.at(2));
        if (!(g.divisor>0)) throw std::runtime_error("Invalid feature divisor");
        if (f.size()>3 && !f[3].empty()) for (const auto& i:split(f[3],',')) {
            auto index=std::stoull(i);
            if (index>=ko.size()) throw std::runtime_error("Invalid KO index");
            g.indices.push_back(index);
        }
        groups.push_back(std::move(g));
    }
    size_t cols=22+ko.size()+groups.size();
    std::vector<double> matrix; std::unordered_map<std::string,size_t> rows;
    auto meta=input(o.at("out")+"/metadata.tsv"); std::getline(meta,line);
    while (std::getline(meta,line)) {
        auto f=split(line,'\t');
        if (f.size()!=32) throw std::runtime_error("Invalid metadata row");
        size_t row=rows.size();
        if (!rows.emplace(f[0],row).second) throw std::runtime_error("Duplicate bin in metadata");
        matrix.resize((row+1)*cols);
        for (size_t j=0;j<22;++j) matrix[row*cols+j]=std::stod(f[10+j]);
    }
    size_t total_hits=0;
    auto files=input(o.at("annotations"));
    while (std::getline(files,line)) {
        auto hits=input(line);
        while (std::getline(hits,line)) {
            if (line.empty()) continue;
            ++total_hits;
            size_t tab=line.find('\t'), delim=line.find(separator), second=line.find('\t',tab+1);
            if (tab==std::string::npos || delim==std::string::npos || delim>tab)
                throw std::runtime_error("Malformed DIAMOND output");
            auto name=line.substr(0,delim);
            auto r=rows.find(name);
            if (r==rows.end()) throw std::runtime_error("Unknown DIAMOND query bin " + name);
            std::string annotation=line.substr(tab+1, second-tab-1);
            size_t tilde=annotation.find('~');
            if (tilde==std::string::npos) continue;
            auto k=ko.find(annotation.substr(tilde+1));
            if (k!=ko.end()) matrix[r->second*cols+22+k->second]+=1;
        }
    }
    if (!total_hits) throw std::runtime_error("No DIAMOND annotation was generated");
    int threads=std::stoi(o.at("threads"));
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (size_t i=0;i<rows.size();++i) {
        double* row=matrix.data()+i*cols;
        for (size_t j=0;j<groups.size();++j) {
            const auto& g=groups[j]; double sum=0;
            for (size_t k:g.indices) sum += g.presence ? (row[22+k]>0 ? 1 : 0) : row[22+k];
            row[22+ko.size()+j]=sum/g.divisor;
        }
    }
    auto f=output(o.at("out")+"/features.f64",true);
    f.write(reinterpret_cast<const char*>(matrix.data()), matrix.size()*sizeof(double));
    std::cerr << "[checkm2] Extracted " << rows.size() << " x " << cols << " model features\n";
}
} // namespace rb_checkm2

int rb_cmd_checkm2_native(int argc, char** argv) {
    using namespace rb_checkm2;
    try {
        if (argc<2) throw std::runtime_error("Internal CheckM2 operation required");
        std::map<std::string,std::string> options;
        for (int i=2;i<argc;i+=2) {
            if (i+1>=argc || std::string(argv[i]).rfind("--",0)!=0)
                throw std::runtime_error("Invalid native CheckM2 arguments");
            options[std::string(argv[i]).substr(2)]=argv[i+1];
        }
        if (std::stoi(options.at("threads"))<1) throw std::runtime_error("threads must be positive");
        if (std::string(argv[1])=="prepare") prepare(options);
        else if (std::string(argv[1])=="features") features(options);
        else throw std::runtime_error("Unknown native CheckM2 operation");
        return 0;
    } catch (const std::exception& e) { std::cerr << "[checkm2] Error: " << e.what() << '\n'; return 1; }
}
int rb_cmd_checkm2(int argc, char** argv) {
    using namespace rb_checkm2;
    try {
        auto self=fs::canonical("/proc/self/exe");
        auto script=(self.parent_path().parent_path()/"share/rabbitbin/rabbitbin_checkm2.py").string();
        if (const char* s=getenv("RABBITBIN_CHECKM2_SCRIPT")) script=s;
        if (!fs::is_regular_file(script))
            throw std::runtime_error("Missing rabbitbin_checkm2.py. Install RabbitBin or set RABBITBIN_CHECKM2_SCRIPT");
        std::string python=getenv("RABBITBIN_CHECKM2_PYTHON") ? getenv("RABBITBIN_CHECKM2_PYTHON") : "python3";
        for (int i=1;i<argc;++i) {
            std::string arg=argv[i];
            if (arg=="--python") {
                if (++i>=argc) throw std::runtime_error("--python requires an interpreter path");
                python=argv[i];
            } else if (arg.rfind("--python=",0)==0) {
                python=arg.substr(9);
            }
        }
        if (python.empty()) throw std::runtime_error("--python requires an interpreter path");
        std::vector<std::string> args={python,script,"--native-exe",self.string()};
        for (int i=1;i<argc;++i) args.emplace_back(argv[i]);
        std::vector<char*> av; for (auto& arg:args) av.push_back(&arg[0]); av.push_back(nullptr);
        execvp(av[0],av.data());
        throw std::runtime_error("Cannot start " + python + ": " + strerror(errno) +
                                 ". Use --python /path/to/checkm2/env/bin/python");
    } catch (const std::exception& e) { std::cerr << "[checkm2] Error: " << e.what() << '\n'; return 1; }
}
