// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "refine.hpp"

namespace emi {
// Rank order must match the intended solver launch. When the partitioning
// job differs, the caller can instead supply one node identifier per solver rank.
inline Groups topology(const string &path, int parts, World w) {
  Groups ids(parts);
  if (path == "auto") {
    require(parts == w.size, "automatic placement requires one worker per output part");
    MPI_Comm node;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, w.rank, MPI_INFO_NULL, &node);
    int leader = w.rank;
    MPI_Bcast(&leader, 1, MPI_INT, 0, node);
    MPI_Comm_free(&node);
    MPI_Allgather(&leader, 1, MPI_INT, ids.data(), 1, MPI_INT, MPI_COMM_WORLD);
  } else {
    if (w.rank == 0) {
      std::ifstream in(path);
      string tail;
      for (int &i : ids)
        require(bool(in >> i) && i >= 0, "need one nonnegative node ID per output rank");
      require(!(in >> tail), "too many node IDs");
    }
    MPI_Bcast(ids.data(), parts, MPI_INT, 0, MPI_COMM_WORLD);
  }
  return ids;
}

struct Placement {
  Count before = 0, after = 0;
  int swaps = 0;
};
inline Placement place(Level &l, const Groups &nodes) {
  int k = narrow(nodes.size());
  Placement output;
  if (k <= 1 || *std::max_element(nodes.begin(), nodes.end()) ==
                    *std::min_element(nodes.begin(), nodes.end()))
    return output;
  // A part permutation changes node traffic without changing rank loads,
  // the count of rank copies or the number of crosspoints.
  Groups rank(k);
  std::iota(rank.begin(), rank.end(), 0);
  vector<std::pair<Groups, Count>> local;
  for (auto &[ids, c] : l.nets) {
    Groups p;
    for (int id : ids)
      p.push_back(l.p[id]);
    std::sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    if (p.size() > 1)
      local.emplace_back(std::move(p), c.equivalent());
  }
  Groups temp;
  auto traffic = [&]() {
    Count cost = 0;
    for (auto &[p, w] : local) {
      temp.clear();
      for (int i : p)
        temp.push_back(nodes[rank[i]]);
      std::sort(temp.begin(), temp.end());
      cost += w * (std::unique(temp.begin(), temp.end()) - temp.begin() - 1);
    }
    return cost;
  };
  Count initial = traffic();
  MPI_Allreduce(&initial, &output.before, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  output.after = output.before;
  vector<Groups> incident(k);
  for (int j = 0; j < narrow(local.size()); ++j)
    for (int id : local[j].first)
      incident[id].push_back(j);
  // Only nets incident to exactly one of the swapped parts can change.
  auto delta = [&](int from, int to) {
    Count change = 0;
    for (int index : incident[from]) {
      const auto &[ids, weight] = local[index];
      if (std::binary_search(ids.begin(), ids.end(), to))
        continue;
      bool last = true, first = true;
      for (int p : ids)
        if (p != from) {
          last &= nodes[rank[p]] != nodes[rank[from]];
          first &= nodes[rank[p]] != nodes[rank[to]];
        }
      change += weight * (int(first) - int(last));
    }
    return change;
  };
  // Bounded neighbourhood on large jobs, exhaustive pair search up to 32 parts.
  for (int pass = 0; pass < std::min(k, 16); ++pass) {
    vector<std::pair<int, int>> trials;
    vector<Count> costs;
    for (int i = 0; i < k; ++i)
      for (int offset = 1; offset <= std::min(k - 1, 31); ++offset) {
        int j = (i + offset + (k > 32 ? pass * 31 : 0)) % k;
        if ((k <= 32 && j <= i) || nodes[rank[i]] == nodes[rank[j]])
          continue;
        costs.push_back(delta(i, j) + delta(j, i));
        trials.emplace_back(i, j);
      }
    if (costs.empty())
      break;
    MPI_Allreduce(MPI_IN_PLACE, costs.data(), narrow(costs.size()), MPI_INT64_T, MPI_SUM,
                  MPI_COMM_WORLD);
    auto best = std::min_element(costs.begin(), costs.end());
    if (*best >= 0)
      break;
    auto [i, j] = trials[best - costs.begin()];
    std::swap(rank[i], rank[j]);
    ++output.swaps;
    output.after += *best;
  }
  Count finalCost = traffic();
  MPI_Allreduce(MPI_IN_PLACE, &finalCost, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  require(finalCost == output.after, "placement cost audit failed");
  for (int &p : l.p)
    p = rank[p];
  return output;
}
} // namespace emi
