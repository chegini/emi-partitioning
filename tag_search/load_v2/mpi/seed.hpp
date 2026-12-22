// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "mesh.hpp"
#include <parmetis.h>

namespace emi {
inline idx_t indexValue(Count n) {
  require(n >= 0 && n <= std::numeric_limits<idx_t>::max(), "graph exceeds ParMETIS index width");
  return idx_t(n);
}

// Build only the local CSR rows. Each owner contributes the edges from
// its bath vertices. Edge weights use an integer clique projection per bath vertex.
Groups seed(const Mesh &mesh, World w, int parts, string &method, idx_t randomSeed = 13) {
  method = "trivial";
  const int n = narrow(mesh.volume.size());
  Groups result(n);
  if (n == parts) {
    std::iota(result.begin(), result.end(), 0);
    return result;
  }
  if (parts == 1)
    return result;
  vector<idx_t> dist(w.size + 1);
  for (int r = 0; r <= w.size; ++r)
    dist[r] = indexValue(Count(n) * r / w.size);
  vector<vector<std::array<int, 4>>> bins(w.size);
  for (auto &[ids, c] : mesh.local) {
    for (int i : ids) {
      int owner = int(std::upper_bound(dist.begin(), dist.end(), i) - dist.begin()) - 1;
      for (int j : ids)
        if (j != i)
          bins[owner].push_back({i, j, narrow(c), narrow(ids.size())});
    }
  }

  int lo = dist[w.rank], hi = dist[w.rank + 1];
  vector<std::map<int, Count>> rows(hi - lo);
  for (auto [i, j, c, s] : exchange(bins))
    rows.at(i - lo)[j] += std::max<Count>(1, 60 / (s - 1)) * c;
  vector<idx_t> offset{0}, columns, edgeWeight, vol, local(hi - lo);
  for (int i = lo; i < hi; ++i) {
    vol.push_back(indexValue(mesh.volume[i]));
    for (auto [j, c] : rows[i - lo]) {
      columns.push_back(j);
      edgeWeight.push_back(indexValue(c));
    }
    offset.push_back(indexValue(columns.size()));
  }
  int isolated = columns.empty();
  MPI_Allreduce(MPI_IN_PLACE, &isolated, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if (isolated) { // Degenerate graph or a shard with no incident edges.
    method = "round_robin";
    for (int i = 0; i < n; ++i)
      result[i] = i % parts;
    return result;
  }
  method = "parmetis";
  idx_t flags = 3, base = 0, constraints = 1, k = parts, options[3] = {1, 0, randomSeed}, cut = 0;
  vector<real_t> target(parts, real_t(1.0 / parts));
  real_t imbalance = real_t(1.05);
  MPI_Comm comm = MPI_COMM_WORLD;
  int rc = ParMETIS_V3_PartKway(dist.data(), offset.data(), columns.data(), vol.data(),
                                edgeWeight.data(), &flags, &base, &constraints, &k, target.data(),
                                &imbalance, options, &cut, local.data(), &comm);
  require(rc == METIS_OK, "ParMETIS failed");
  Groups counts(w.size), starts(w.size), p(local.begin(), local.end());
  for (int i = 0; i < w.size; ++i) {
    counts[i] = int(dist[i + 1] - dist[i]);
    starts[i] = int(dist[i]);
  }
  MPI_Allgatherv(p.data(), hi - lo, MPI_INT, result.data(), counts.data(), starts.data(), MPI_INT,
                 MPI_COMM_WORLD);
  for (int a : result)
    require(a >= 0 && a < parts, "ParMETIS returned invalid part");
  return result;
}

} // namespace emi
