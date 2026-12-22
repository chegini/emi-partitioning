// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../model.hpp"
#include <cmath>

namespace emi::fem {
using Load = std::array<double, 8>;
inline Load load(const Quality &q) {
  Count v = 0, p2 = 0, nnz = 0;
  for (const Rank &r : q.ranks) {
    v = std::max(v, r.v);
    p2 = std::max(p2, r.v + r.e);
    nnz = std::max(nnz, r.nnz());
  }
  return {double(v),           double(p2),      double(nnz),    double(q.peakTets),
          double(q.peakSides), double(q.peakV), double(q.halo), double(q.peers)};
}
struct Costs {
  std::array<double, 7> rss{};
  Load slope{};
  double memory(const Load &x) const {
    return std::inner_product(rss.begin() + 1, rss.end(), x.begin(), rss[0]);
  }
  double iterations(const Load &x, const Load &base) const {
    double delta = 0;
    for (size_t i = 0; i < x.size(); ++i)
      delta += slope[i] * (x[i] - base[i]) / std::max(1., base[i]);
    return 1. + std::clamp(delta, -.10, .10);
  }
};

struct Joint {
  std::array<Costs, 2> modes;
  void read(const string &path, World w) {
    // All workers must score exactly the same proposals, including ties.
    std::ifstream in;
    if (!w.rank)
      in.open(path);
    auto row = [&](auto &a, bool memory) {
      if (!w.rank) {
        for (double &x : a)
          require(bool(in >> x) && std::isfinite(x) && (!memory || x >= 0), "bad calibration");
        require(!memory || a[0] > 0, "missing RSS floor");
      }
      MPI_Bcast(a.data(), narrow(a.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    };
    for (auto &m : modes) {
      row(m.rss, true);
      row(m.slope, false);
    }
    string extra;
    if (!w.rank)
      require(!(in >> extra), "excess calibration data");
  }
  bool accepts(const Quality &q, const Quality &ref) const {
    const auto x = load(q), base = load(ref);
    for (int i = 0; i < 3; ++i)
      if (x[i] > base[i])
        return false;
    for (const auto &m : modes)
      if (m.memory(x) > m.memory(base) || m.iterations(x, base) > 1.005)
        return false;
    return true;
  }
  double cost(const Quality &q, const Quality &ref) const {
    const auto x = load(q), base = load(ref);
    auto ratio = [](double v, double b) { return v / std::max(1., b); };
    double bytes = 0, work = 0, iterations = 0;
    for (int i = 0; i < 2; ++i) {
      auto &m = modes[i];
      bytes += .5 * ratio(m.memory(x), m.memory(base));
      // P1 and matrix-free P2 both use the vertex block. Bound potential
      // edge work by all local P2 unknowns, with a smaller weight for P1.
      double k = m.iterations(x, base);
      iterations += .5 * k;
      work += .5 * k *
              (.40 * ratio(x[2], base[2]) + .30 * ratio(x[i], base[i]) +
               .15 * ratio(x[3], base[3]) + .15 * ratio(x[4], base[4]));
    }
    const double communication = .40 * ratio(q.halo, ref.halo) +
                                 .15 * ratio(q.edgeHalo, ref.edgeHalo) +
                                 .30 * ratio(q.peers, ref.peers) + .10 * ratio(q.peakV, ref.peakV) +
                                 .05 * ratio(q.peakE, ref.peakE);
    return .35 * communication + .25 * bytes + .25 * work + .15 * iterations;
  }
};
} // namespace emi::fem
