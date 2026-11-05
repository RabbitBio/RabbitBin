// Explicit experimental graph/partition interfaces; defaults remain unchanged.
// Never reads reference labels. Each imported row must match the cached contig.
static bool rb_research_export(const Graph &g, const std::string &path) {
  std::ofstream edges(path, std::ios::binary), nodes(path + ".nodes.tsv");
  if (!edges || !nodes) return false;
  const char magic[8] = {'R','B','E','D','G','E','1','\0'};
  const uint64_t nv = nobs;
  std::vector<size_t> order;
  for (size_t e = 0; e < g.from.size(); ++e)
    if (e < g.edgeScore.size() && g.edgeScore[e] > 0) order.push_back(e);
  // Parallel graph construction does not promise edge order. The interchange
  // format is canonical so exported graphs can be imported directly.
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return std::make_pair(g.from[a], g.to[a]) < std::make_pair(g.from[b], g.to[b]);
  });
  const uint64_t ne = order.size();
  edges.write(magic, 8);
  edges.write(reinterpret_cast<const char *>(&nv), sizeof(nv));
  edges.write(reinterpret_cast<const char *>(&ne), sizeof(ne));
  nodes << "index\tcontig\tlength_bp\n";
  for (size_t i = 0; i < nobs; ++i)
    nodes << i << '\t' << contig_names[i] << '\t' << seq_lens[i] << '\n';
  for (size_t e : order) {
    uint32_t i = g.from[e], j = g.to[e];
    float w = g.edgeScore[e];
    edges.write(reinterpret_cast<const char *>(&i), sizeof(i));
    edges.write(reinterpret_cast<const char *>(&j), sizeof(j));
    edges.write(reinterpret_cast<const char *>(&w), sizeof(w));
  }
  edges.flush(); nodes.flush();
  return edges.good() && nodes.good();
}

static bool rb_research_load(const std::string &path, std::vector<size_t> &membership) {
  std::ifstream in(path);
  if (!in) return false;
  std::vector<size_t> parsed(nobs, std::numeric_limits<size_t>::max());
  // Compact user labels so huge/sparse ids cannot inflate later arrays.
  std::unordered_map<long long, size_t> labels;
  for (size_t i = 0; i < nobs; ++i) {
    size_t index;
    long long label;
    std::string name;
    if (!(in >> index >> name >> label) || index != i || name != contig_names[i])
      return false;
    if (label >= 0) {
      auto result = labels.emplace(label, labels.size());
      parsed[i] = result.first->second;
    }
  }
  std::string extra;
  if (in >> extra) return false;
  membership.swap(parsed);
  return true;
}

static bool rb_research_import_graph(Graph &g, const std::string &path) {
  std::ifstream in(path, std::ios::binary), nodes(path + ".nodes.tsv");
  char magic[8]{};
  uint64_t nv=0, ne=0;
  in.read(magic,8);
  in.read(reinterpret_cast<char *>(&nv),sizeof(nv));
  in.read(reinterpret_cast<char *>(&ne),sizeof(ne));
  if (!in || !nodes || std::memcmp(magic,"RBEDGE1\0",8) || nv!=nobs ||
      ne>nv*(nv-(nv>0))/2) return false;
  // Check the declared size before allocating any edge arrays.
  in.seekg(0, std::ios::end);
  const std::streamoff bytes = in.tellg();
  if (bytes < 24 || uint64_t(bytes-24)/12 != ne || (bytes-24)%12) return false;
  in.seekg(24);
  std::string line;
  if (!std::getline(nodes,line) || line!="index\tcontig\tlength_bp") return false;
  for (size_t row=0;row<nobs;++row) {
    size_t index,length;
    std::string name;
    if (!(nodes>>index>>name>>length) || index!=row || name!=contig_names[row] ||
        length!=seq_lens[row]) return false;
  }
  if (nodes>>line) return false;
  g.from.resize(ne);g.to.resize(ne);g.edgeScore.resize(ne);
  uint64_t previous=0;
  for (size_t e=0;e<ne;++e) {
    uint32_t i=0,j=0;
    float weight=0;
    in.read(reinterpret_cast<char *>(&i),sizeof(i));
    in.read(reinterpret_cast<char *>(&j),sizeof(j));
    in.read(reinterpret_cast<char *>(&weight),sizeof(weight));
    const uint64_t key=uint64_t(i)*nv+j;
    if (!in || i>=j || j>=nv || !std::isfinite(weight) || weight<=0 || weight>=1 ||
        (e && key<=previous)) return false;
    previous=key;
    g.from[e]=i;g.to[e]=j;g.edgeScore[e]=weight;
  }
  char extra;
  if (in.read(&extra,1)) return false;
  g.sComp=g.edgeScore;
  return true;
}
