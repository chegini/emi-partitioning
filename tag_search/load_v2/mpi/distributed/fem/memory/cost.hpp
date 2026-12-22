// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../auto/front.hpp"

namespace emi::fem {
// Per-solver regressions in physical units. The last two RSS inputs are
// predicted coarse + interpolation entries and peak owned quadratic rows.
struct Memory {
  struct Model {
    std::array<double, 4> amg;
    std::array<double, 6> rss;
    vector<double> extraBase, rssBase;
  };
  struct Estimate {
    std::array<double, 2> peak{}, hierarchy{}, rms{};
    double active = 0;
    bool allows(const Estimate &x) const {
      for (int j = 0; j < 2; ++j)
        if (x.peak[j] > peak[j] || x.hierarchy[j] > hierarchy[j])
          return false;
      return true;
    }
    double cost(const Estimate &base) const {
      double score = 0;
      for (int j = 0; j < 2; ++j)
        score += .32 * peak[j] / base.peak[j] + .10 * hierarchy[j] / base.hierarchy[j] +
                 .08 * rms[j] / base.rms[j];
      return score;
    }
  };
  std::array<Model, 2> models;
  vector<double> scale;
  void read(const string &path, int k, const Front &front, World w) {
    // All workers require the same coefficients, even on non-shared filesystems.
    int n = front.intervals;
    require(n > 0, "memory model requires a pilot");
    vector<double> data(n + 2 * (10 + 2 * k));
    if (!w.rank) {
      std::ifstream in(path);
      string magic, tail;
      int parts, steps;
      require((in >> magic >> parts >> steps) && magic == "RSS1" && parts == k && steps == n,
              "invalid memory model dimensions");
      for (double &x : data)
        require((in >> x) && std::isfinite(x) && std::abs(x) < 1.e15, "invalid memory parameter");
      require(!(in >> tail), "trailing memory data");
    }
    MPI_Bcast(data.data(), narrow(data.size()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    auto it = data.begin();
    scale.assign(it, it + n);
    it += n;
    for (double x : scale)
      require(x >= 0, "negative active-edge scale");
    for (auto &model : models) {
      for (double &x : model.amg)
        require((x = *it++) >= 0, "negative hierarchy slope");
      for (double &x : model.rss)
        require((x = *it++) >= 0, "negative RSS slope");
      model.extraBase.assign(it, it + k);
      it += k;
      model.rssBase.assign(it, it + k);
      it += k;
    }
  }

  Estimate predict(const Front &front, const Groups &p, const Quality &q) const {
    Estimate out;
    const auto n = scale.size(), k = q.ranks.size();
    vector<double> pulse(n * k);
    for (size_t g = 0; g < p.size(); ++g)
      for (size_t t = 0; t < n; ++t)
        pulse[p[g] * n + t] += front.hits[g * n + t] * scale[t];
    for (size_t i = 0; i < k; ++i) {
      const auto &r = q.ranks[i];
      double active = *std::max_element(pulse.begin() + i*n, pulse.begin() + (i+1)*n);
      out.active = std::max(out.active, active);
      const double x[] = {double(r.nnz()), double(r.sides), double(r.sharedV), double(r.tets)};
      for (int j = 0; j < 2; ++j) {
        const auto &m = models[j];
        double extra = m.extraBase[i], rss = m.rssBase[i];
        for (int a = 0; a < 4; ++a) {
          extra += m.amg[a] * x[a];
          rss += m.rss[a] * x[a];
        }
        // Extrapolation outside the fitted range must not reward a negative size.
        extra = std::max(0., extra);
        rss += m.rss[4] * extra + (j ? m.rss[5] * active : 0.);
        require(rss > 0 && std::isfinite(rss), "invalid extrapolated RSS");
        out.peak[j] = std::max(out.peak[j], rss);
        out.hierarchy[j] = std::max(out.hierarchy[j], extra + x[0]);
        out.rms[j] += rss * rss / k;
      }
    }
    for (double &x : out.rms)
      x = std::sqrt(x);
    return out;
  }
};
} // namespace emi::fem
