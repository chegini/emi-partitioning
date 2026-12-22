// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../model.hpp"
#include <cmath>
#include <fstream>

namespace emi::fem {
// One column per pilot interval. Zero columns select the geometry-only control.
struct Front {
  int intervals = 0;
  vector<double> hits;
  void read(const string &path, const Mesh &m, World w) {
    std::ifstream in;
    int n = narrow(m.volume.size());
    if (!w.rank) {
      in.open(path);
      int count;
      require((in >> count >> intervals) && count == n && intervals >= 0 && intervals <= 32,
              "wrong pilot dimensions");
    }
    MPI_Bcast(&intervals, 1, MPI_INT, 0, MPI_COMM_WORLD);
    hits.resize(size_t(n) * intervals);
    if (!w.rank) {
      std::set<int> seen;
      for (int j = 0; j < n; ++j) {
        int tag;
        Count tets;
        require((in >> tag >> tets) && m.tagGroup.count(tag), "unknown pilot tag");
        int g = m.tagGroup.at(tag);
        require(seen.insert(g).second && m.volume[g] == tets, "pilot mesh mismatch");
        for (int t = 0; t < intervals; ++t) {
          Count x;
          require((in >> x) && x >= 0 && x <= m.interfaces[g], "invalid face count");
          hits[size_t(g) * intervals + t] = double(x);
        }
      }
      string tail;
      require(!(in >> tail), "unexpected pilot data");
    }
    if (!hits.empty())
      MPI_Bcast(hits.data(), narrow(hits.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
  }

  double score(const Groups &p, const Quality &q, const Quality &seed) const {
    const auto k = q.ranks.size();
    vector<double> pulse(k * intervals);
    for (size_t g = 0; g < p.size(); ++g)
      for (int t = 0; t < intervals; ++t)
        pulse[p[g] * intervals + t] += hits[g * intervals + t];
    double norm = 0, peak = 0, work = 0;
    for (const auto &r : seed.ranks)
      norm += r.nnz() + 4. * r.sides + 8. * r.sharedV;
    norm /= k;
    for (size_t i = 0; i < k; ++i) {
      const auto &r = q.ranks[i];
      const double load = (r.nnz() + 4. * r.sides + 8. * r.sharedV) / norm;
      peak = std::max(peak, load);
      work += load * load / k;
    }
    double front = 0;
    for (int t = 0; t < intervals; ++t) {
      double mx = 0;
      for (size_t i = 0; i < k; ++i) {
        const auto &r = q.ranks[i];
        double share = (r.nnz() + 4. * r.sides + 8. * r.sharedV) / norm;
        mx = std::max(mx, share + std::min(.50, 192. * pulse[i * intervals + t] / norm));
      }
      front += mx / intervals;
    }
    auto ratio = [](Count x, Count y) { return y ? double(x) / y : 1.; };
    return .20 * ratio(q.peakBytes, seed.peakBytes) + .13 * ratio(q.halo, seed.halo) +
           .07 * ratio(q.edgeHalo, seed.edgeHalo) + .09 * ratio(q.peakPair, seed.peakPair) +
           .05 * ratio(q.peers, seed.peers) + .13 * peak + .08 * std::sqrt(work) +
           .25 * (intervals ? front : peak);
  }
};
} // namespace emi::fem
