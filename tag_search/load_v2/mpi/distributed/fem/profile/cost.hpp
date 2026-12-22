// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../model.hpp"
#include <cmath>
#include <fstream>

namespace emi::fem {
// Both solvers contribute fine operator, coarser operators + transfers,
// and elapsed solve time outside the intercepted MPI routines.
struct Profile {
  using Weight = std::array<double, 6>;
  vector<Weight> weights;
  Weight scale{};
  void read(const string &path, const Mesh &mesh, int k, World w) {
    const int n = narrow(mesh.volume.size());
    weights.resize(n);
    if (!w.rank) {
      std::ifstream in(path);
      int parts, groups;
      require((in >> parts >> groups) && parts == k && groups == n, "wrong profile dimensions");
      for (auto &x : scale)
        require((in >> x) && std::isfinite(x) && x > 0, "invalid reference metric");
      std::set<int> seen;
      for (int i = 0; i < n; ++i) {
        int tag;
        Count volume;
        require(bool(in >> tag >> volume) && mesh.tagGroup.count(tag), "invalid tag in profile");
        int g = mesh.tagGroup.at(tag);
        require(seen.insert(g).second && mesh.volume[g] == volume, "wrong mesh in profile");
        for (auto &x : weights[g])
          require((in >> x) && std::isfinite(x) && x > 0 && x <= 1.000001,
                  "invalid profile weight");
      }
      string extra;
      require(!(in >> extra), "trailing profile values");
    }
    MPI_Bcast(scale.data(), 6, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(weights.data(), narrow(weights.size() * sizeof(Weight)), MPI_BYTE, 0, MPI_COMM_WORLD);
  }
  double cost(const Groups &p, const Quality &q) const {
    vector<Weight> ranks(q.ranks.size(), Weight{});
    for (size_t g = 0; g < p.size(); ++g)
      for (int j = 0; j < 6; ++j)
        ranks[p[g]][j] += weights[g][j];
    Weight peak{};
    for (auto &rank : ranks)
      for (int j = 0; j < 6; ++j)
        peak[j] = std::max(peak[j], rank[j]);
    return .09 * (peak[0] + peak[3]) + .07 * (peak[1] + peak[4]) + .07 * (peak[2] + peak[5]) +
           .12 * q.peakV / scale[0] + .08 * q.peakE / scale[1] + .14 * q.halo / scale[2] +
           .07 * q.edgeHalo / scale[3] + .08 * q.peers / scale[4] + .05 * q.peakTets / scale[5];
  }
};
} // namespace emi::fem
