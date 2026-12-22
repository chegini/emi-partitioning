// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../fields.hpp"
#include <set>
#include <tuple>

namespace emi::fem {
using Pair = std::array<int, 2>;
using Link = std::array<int, 3>;
struct ModelData {
  Mesh mesh;
  Shard shard;
  vector<Groups> adj;
  std::map<Pair, Count> contacts;
  vector<Count> privateV, privateE;
  Count vertices = 0, edges = 0;
};

// Share only the sparse tag-to-tag face graph. Net weights and the
// element connectivity stay distributed. Point contacts do not count.
inline vector<Groups> adjacency(const Features &f, ModelData &d, World w) {
  int n = narrow(d.mesh.volume.size());
  Groups data;
  for (auto &[key, c] : f.bathFaces)
    data.insert(data.end(), {key[0], key[1], 0});
  for (auto &[key, c] : f.membraneFaces)
    data.insert(data.end(), {key[0], key[1], narrow(c)});
  // Disc contacts matter for cell-only groups with no bath or membrane.
  auto cellOnly = [&](int i) { return d.mesh.volume[i] == d.mesh.inside[i]; };
  for (auto &[key, c] : f.discFaces)
    if (cellOnly(key[0]) || cellOnly(key[1]))
      data.insert(data.end(), {key[0], key[1], -narrow(c)});
  Groups sizes(w.size), off(w.size);
  int size = narrow(data.size());
  MPI_Allgather(&size, 1, MPI_INT, sizes.data(), 1, MPI_INT, MPI_COMM_WORLD);
  size_t total = 0;
  for (int j = 0; j < w.size; ++j) {
    off[j] = narrow(total);
    total += sizes[j];
  }
  Groups all(narrow(total));
  MPI_Allgatherv(data.data(), size, MPI_INT, all.data(), sizes.data(), off.data(), MPI_INT,
                 MPI_COMM_WORLD);
  vector<Groups> adj(n);
  for (size_t j = 0; j < all.size(); j += 3) {
    int a = all[j], b = all[j + 1];
    if (all[j + 2] < 0)
      continue;
    if (all[j + 2] > 0) {
      d.contacts[{a, b}] += all[j + 2];
      if (d.mesh.volume[a] != d.mesh.inside[a])
        continue;
    }
    adj[a].push_back(b);
    adj[b].push_back(a);
  }
  Groups hasMembrane(n);
  for (auto &[key, c] : d.contacts)
    hasMembrane[key[0]] = 1;
  for (size_t j = 0; j < all.size(); j += 3)
    if (all[j + 2] < 0) {
      int a = all[j], b = all[j + 1];
      if ((cellOnly(a) && !hasMembrane[a]) || (cellOnly(b) && !hasMembrane[b])) {
        adj[a].push_back(b);
        adj[b].push_back(a);
      }
    }
  for (auto &row : adj) {
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
  }
  return adj;
}

inline ModelData extract(const string &stem, World w) {
  Features f;
  ModelData d;
  d.mesh = buildMesh(stem, w, true, &f);
  auto &m = d.mesh;
  const int n = narrow(m.volume.size());
  d.adj = adjacency(f, d, w);
  d.privateV = std::move(f.privateVertices);
  d.privateE.assign(n, 0);
  Shard local;
  for (auto &[ids, c] : m.local)
    local[ids].vertices = c;
  m.local.clear();
  std::map<int, int> signedGroup;
  for (bool cell : {false, true}) {
    std::ifstream in(stem + (cell ? ".intra" : ".extra"));
    int num, t;
    require(bool(in >> num), "missing tags");
    std::set<int> seen;
    while (num-- > 0) {
      require(bool(in >> t), "bad tag list");
      int g = m.tagGroup.at(t);
      require(seen.insert(g).second, "multiple same-domain tags grouped together");
      signedGroup[t] = cell ? ~g : g;
    }
  }
  vector<Link> rows;
  rows.reserve(6 * estimateSlice(stem, w));
  elements(stem + ".elem", w, [&](std::array<int, 4> v, int tag) {
    std::sort(v.begin(), v.end());
    int g = signedGroup.at(tag);
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++)
        rows.push_back({v[i], v[j], g});
  });
  std::sort(rows.begin(), rows.end());
  rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
  vector<vector<Link>> bins(w.size);
  for (auto r : rows)
    bins[owner(r[0], r[1], w)].push_back(r);
  vector<Link>().swap(rows);
  rows = exchange(bins);
  std::sort(rows.begin(), rows.end());
  rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
  Groups ids;
  for (size_t i = 0; i < rows.size();) {
    ids.clear();
    size_t j = i;
    while (j < rows.size() && rows[i][0] == rows[j][0] && rows[i][1] == rows[j][1]) {
      int g = rows[j++][2];
      if (g < 0)
        ++d.privateE[~g];
      else
        ids.push_back(g);
    }
    if (ids.size() > 1)
      ++local[ids].edges;
    else if (!ids.empty())
      ++d.privateE[ids[0]];
    i = j;
  }
  vector<Link>().swap(rows);
  d.shard = redistribute(local, w);
  for (auto *v : {&d.privateV, &d.privateE})
    MPI_Allreduce(MPI_IN_PLACE, v->data(), n, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  Count sum[2] = {};
  for (auto &[net, c] : d.shard) {
    sum[0] += c.vertices;
    sum[1] += c.edges;
  }
  MPI_Allreduce(MPI_IN_PLACE, sum, 2, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  d.vertices = sum[0] + std::accumulate(d.privateV.begin(), d.privateV.end(), Count(0));
  d.edges = sum[1] + std::accumulate(d.privateE.begin(), d.privateE.end(), Count(0));
  return d;
}

struct Rank {
  int partners = 0;
  Count v = 0, e = 0, sharedV = 0, sharedE = 0, tets = 0, sides = 0;
  // Volume P1 structural CSR. Local support includes shared rows. The
  // interface coupling, memory allocator and GAMG hierarchy are separate.
  Count nnz() const { return v + 2 * e; }
  Count bytes() const {
    return 12 * nnz() + 4 * (v + 1) + 8 * 6 * v + 4 * 4 * tets + 8 * 6 * sides + 4 * e;
  }
};
struct Quality {
  Count peakPair = 0;
  Count halo = 0, edgeHalo = 0, peakV = 0, peakE = 0, peakBytes = 0, peakTets = 0, peakSides = 0;
  Count cut = 0, peers = 0;
  int splits = 0;
  vector<Rank> ranks;
};

inline int disconnected(const vector<Groups> &adj, const Groups &p, int parts) {
  Groups stack, seen(p.size());
  int components = 0;
  for (int i = 0; i < narrow(p.size()); ++i)
    if (!seen[i]) {
      ++components;
      stack.push_back(i);
      seen[i] = 1;
      while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        for (int j : adj[u])
          if (!seen[j] && p[j] == p[u]) {
            stack.push_back(j);
            seen[j] = 1;
          }
      }
    }
  return components - parts;
}

// Score a batch on distributed incidence lists. Only rank totals cross MPI.
// A DOF incident to s parts contributes s-1 copies, not s choose 2.
inline vector<Quality> evaluate(const ModelData &d, const vector<Groups> &maps, int parts,
                                bool trackPeers = false, bool trackPairs = false) {
  require(!trackPairs || (trackPeers && parts <= 64), "pair cost needs 1-64 parts");
  const size_t stride = size_t(parts) * parts;
  vector<Count> pairs(trackPairs ? maps.size() * stride : 0);
  require(!trackPeers || parts <= 64, "peer mode supports at most 64 parts");
  vector<uint64_t> peers(trackPeers ? size_t(parts) * maps.size() : 0);
  vector<Count> buf(4 * size_t(parts) * maps.size());
  Groups marks(parts, -1), touch;
  int stamp = 0;
  for (size_t j = 0; j < maps.size(); ++j) {
    for (auto &[ids, c] : d.shard) {
      if (stamp == std::numeric_limits<int>::max()) {
        std::fill(marks.begin(), marks.end(), -1);
        stamp = 0;
      }
      ++stamp;
      touch.clear();
      for (int i : ids) {
        int r = maps[j][i];
        if (marks[r] != stamp) {
          marks[r] = stamp;
          touch.push_back(r);
        }
      }
      // Each bit represents a potential exchange partner. OR deduplicates
      // rank pairs across nets and workers without gathering the graph.
      uint64_t mask = 0;
      if (trackPeers && c.vertices && touch.size() > 1)
        for (int r : touch)
          mask |= uint64_t(1) << r;
      // Count a shared vertex once per unordered pair, even for junctions
      // shared by three or more ranks. These are potential, not routed, bytes.
      if (trackPairs && c.vertices && touch.size() > 1)
        for (int a : touch)
          for (int b : touch)
            if (a < b)
              pairs[j * stride + a * parts + b] += c.vertices;
      for (int r : touch) {
        if (mask)
          peers[j * parts + r] |= mask & ~(uint64_t(1) << r);
        auto *b = buf.data() + 4 * (j * parts + r);
        b[0] += c.vertices;
        b[1] += c.edges;
        if (touch.size() > 1) {
          b[2] += c.vertices;
          b[3] += c.edges;
        }
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, buf.data(), narrow(buf.size()), MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  if (trackPeers)
    MPI_Allreduce(MPI_IN_PLACE, peers.data(), narrow(peers.size()), MPI_UINT64_T, MPI_BOR,
                  MPI_COMM_WORLD);
  if (trackPairs)
    MPI_Allreduce(MPI_IN_PLACE, pairs.data(), narrow(pairs.size()), MPI_INT64_T, MPI_SUM,
                  MPI_COMM_WORLD);
  vector<Quality> ret(maps.size());
  for (size_t j = 0; j < maps.size(); ++j) {
    auto &q = ret[j];
    if (trackPairs)
      q.peakPair = *std::max_element(pairs.begin() + j * stride, pairs.begin() + (j + 1) * stride);
    q.splits = disconnected(d.adj, maps[j], parts);
    for (auto &[ab, c] : d.contacts)
      if (maps[j][ab[0]] != maps[j][ab[1]])
        q.cut += c;
    q.ranks.resize(parts);
    for (size_t i = 0; i < maps[j].size(); ++i) {
      auto &r = q.ranks[maps[j][i]];
      r.v += d.privateV[i];
      r.e += d.privateE[i];
      r.tets += d.mesh.volume[i];
      r.sides += d.mesh.interfaces[i];
    }
    for (int r = 0; r < parts; ++r) {
      auto &x = q.ranks[r];
      auto *b = buf.data() + 4 * (j * parts + r);
      if (trackPeers)
        for (uint64_t a = peers[j * parts + r]; a; a &= a - 1) {
          ++q.peers;
          ++x.partners;
        }
      x.v += b[0];
      x.e += b[1];
      x.sharedV = b[2];
      x.sharedE = b[3];
      require(x.tets > 0, "empty solver rank");
      q.halo += x.v;
      q.edgeHalo += x.e;
      q.peakV = std::max(q.peakV, x.sharedV);
      q.peakE = std::max(q.peakE, x.sharedE);
      q.peakBytes = std::max(q.peakBytes, x.bytes());
      q.peakTets = std::max(q.peakTets, x.tets);
      q.peakSides = std::max(q.peakSides, x.sides);
    }
    q.peers /= 2;
    q.halo -= d.vertices;
    q.edgeHalo -= d.edges;
  }
  return ret;
}
} // namespace emi::fem
