// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../model.hpp"
#include <cmath>

namespace emi::fem {
// Synchronization is sensitive to the busiest worker and to the spread of
// per-rank work. A global halo alone cannot distinguish these two cases.
struct WaitCost {
  double spread, excess, peerPeak;
  explicit WaitCost(const Quality &q) : spread(0), excess(0), peerPeak(0) {
    double nnz = 0, sides = 0, shared = 0;
    for (const Rank &r : q.ranks) {
      nnz += r.nnz();
      sides += r.sides;
      shared += r.sharedV;
      peerPeak = std::max(peerPeak, double(r.partners));
    }
    const double n = q.ranks.size();
    auto deviation = [n](double x, double sum) { return sum ? n * x / sum - 1 : 0.; };
    for (const Rank &r : q.ranks) {
      const double volume = deviation(r.nnz(), nnz);
      const double surface = deviation(r.sides, sides);
      const double boundary = deviation(r.sharedV, shared);
      // Fixed, dimensionless approximations. The second weights surface work
      // more heavily for adaptive P2. Penalize both extremes of the distribution.
      const double p1 = .75 * volume + .10 * surface + .15 * boundary;
      const double aa = .50 * volume + .30 * surface + .20 * boundary;
      spread += (p1 * p1 + aa * aa) / 2;
      excess = std::max({excess, p1, aa});
    }
    spread = std::sqrt(spread / n);
  }
  double score(const Quality &q, const Quality &seed) const {
    auto ratio = [](double x, double y) { return y ? x / y : 0.; };
    return .45 * spread + .35 * excess + .08 * ratio(peerPeak, WaitCost(seed).peerPeak) +
           .07 * ratio(q.halo, seed.halo) + .05 * ratio(q.edgeHalo, seed.edgeHalo);
  }
};
} // namespace emi::fem
