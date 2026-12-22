// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "refine.hpp"

namespace emi {
// Optimise a small two-way split exactly. A net contributes one less
// copy for each rank absent from its pins. Other rank pairs are independent.
struct Block {
  int a, b;
  Groups ids;
  int original = 0;
  vector<Count> absentA, absentB;
  Work baseB;
  int states() const { return 1 << ids.size(); }
  Count discount(int mask) const { return absentA[mask] + absentB[(states() - 1) ^ mask]; }
  static void subsets(vector<Count> &f) {
    for (size_t bit = 1; bit < f.size(); bit <<= 1)
      for (size_t i = 0; i < f.size(); ++i)
        if (i & bit)
          f[i] += f[i ^ bit];
  }
};

// Geometric proxy for peak memory pressure. Avoid concentrating the
// volume and interface maxima on the same rank, even with a FLOP pilot.
inline double pressure(const Model &m, Work x) {
  auto d = m.deviation(x);
  auto sq = [](double z) { return std::pow(std::max(z, 0.), 2); };
  return 3. * sq(d[0]) + 0.6 * sq(d[1]) + 8. * sq(.68 * d[0] + .32 * d[1]);
}

inline int improveBlocks(Level &l, const Model &m, const Config &cfg, double scale, Metrics limit,
                         double seedScore, int rounds) {
  if (!rounds || m.parts < 2 || narrow(l.p.size()) == m.parts)
    return 0;
  std::mt19937 rng(59711);
  Groups ranks(m.parts);
  std::iota(ranks.begin(), ranks.end(), 0);
  auto loss = [&](Work x) { return .67 * m.loss(x) + pressure(m, x); };
  auto current = measure(l);
  auto load = loads(l.weights, l.p, m.parts);
  double best = current.cost(cfg.bddc) / scale;
  for (auto x : load)
    best += loss(x);
  Groups save = l.p;
  int steps = 0, stale = 0;
  // Explore alternative cuts when the load-only minimum overshoots the
  // communication budget. Periodically restart at the last feasible map.
  double price = 1.;
  for (int step = 0; step < rounds; ++step) {
    ++steps;
    if (stale && stale % 10 == 0) {
      l.p = save;
      load = loads(l.weights, l.p, m.parts);
      current = measure(l);
      price = 1. + stale / 5.;
    }
    std::shuffle(ranks.begin(), ranks.end(), rng);
    Groups slot(m.parts, -1), bit(l.p.size());
    vector<Groups> members(m.parts);
    for (int i = 0; i < narrow(l.p.size()); ++i)
      members[l.p[i]].push_back(i);
    vector<Block> blocks(m.parts / 2);
    for (int j = 0; j < narrow(blocks.size()); ++j) {
      auto &b = blocks[j];
      b.a = ranks[2 * j];
      b.b = ranks[2 * j + 1];
      b.baseB = load[b.b];
      for (int r : {b.a, b.b}) {
        slot[r] = j;
        auto &v = members[r];
        std::shuffle(v.begin(), v.end(), rng);
        for (int k = 0; k < std::min(5, narrow(v.size())); ++k) {
          int i = v[k];
          bit[i] = b.states();
          b.ids.push_back(i);
          if (r == b.b) {
            b.original |= bit[i];
            b.baseB = b.baseB - l.weights[i];
          }
        }
      }
      b.absentA.resize(b.states());
      b.absentB.resize(b.states());
    }
    // A bit set in the assignment sends that tag group to rank B.
    // If a rank has a fixed pin, it cannot disappear from this net.
    vector<int> mask(blocks.size()), fixed(blocks.size());
    Groups touched;
    for (auto &[ids, w] : l.nets) {
      touched.clear();
      for (int i : ids) {
        int j = slot[l.p[i]];
        if (j < 0)
          continue;
        if (!(mask[j] | fixed[j]))
          touched.push_back(j);
        mask[j] |= bit[i];
        if (!bit[i])
          fixed[j] |= l.p[i] == blocks[j].a ? 1 : 2;
      }
      for (int j : touched) {
        auto &b = blocks[j];
        if (!(fixed[j] & 1))
          b.absentA[mask[j]] += w.equivalent();
        if (!(fixed[j] & 2))
          b.absentB[mask[j]] += w.equivalent();
        mask[j] = fixed[j] = 0;
      }
    }
    vector<Count> buf;
    for (auto &b : blocks) {
      buf.insert(buf.end(), b.absentA.begin(), b.absentA.end());
      buf.insert(buf.end(), b.absentB.begin(), b.absentB.end());
    }
    MPI_Allreduce(MPI_IN_PLACE, buf.data(), narrow(buf.size()), MPI_INT64_T, MPI_SUM,
                  MPI_COMM_WORLD);
    auto pos = buf.begin();
    Count delta = 0;
    for (auto &b : blocks) {
      for (auto *v : {&b.absentA, &b.absentB}) {
        std::copy_n(pos, b.states(), v->begin());
        pos += b.states();
        Block::subsets(*v);
      }
      Work total = load[b.a] + load[b.b];
      vector<Work> x(b.states());
      x[0] = b.baseB;
      int choice = b.original;
      double optimum = 0;
      double start = loss(load[b.a]) + loss(load[b.b]);
      for (int i = 0; i < b.states(); ++i) {
        if (i)
          x[i] = x[i & (i - 1)] + l.weights[b.ids[__builtin_ctz(unsigned(i))]];
        Work y = total - x[i];
        if (!x[i].v || !y.v || x[i].v > cfg.cap || y.v > cfg.cap)
          continue;
        double change = loss(x[i]) + loss(y) - start +
                        price * (b.discount(b.original) - b.discount(i)) / (scale * 1e6);
        if (change < optimum - 1e-12) {
          choice = i;
          optimum = change;
        }
      }
      delta += b.discount(b.original) - b.discount(choice);
      load[b.b] = x[choice];
      load[b.a] = total - x[choice];
      for (int i : b.ids)
        l.p[i] = (choice & bit[i]) ? b.b : b.a;
    }
    auto after = measure(l);
    require(after.vertices * 1000000 + after.active ==
                current.vertices * 1000000 + current.active + delta,
            "block copy delta mismatch");
    current = after;
    if (current.cost(0) > limit.cost(0))
      price = std::min(16., price * 1.35);
    else
      price = std::max(1., price * .94);
    double score = current.cost(cfg.bddc) / scale, extra = 0;
    for (auto x : load) {
      score += .67 * m.loss(x);
      extra += pressure(m, x);
    }
    // Only keep joint improvements. Crosspoint costs are nonlinear, so
    // audit them on the full batch instead of assuming independence.
    if (score <= seedScore + 1e-10 && score + extra < best - 1.e-12 &&
        current.cost(0) <= limit.cost(0) && (!cfg.bddc || current.junctions <= limit.junctions)) {
      save = l.p;
      best = score + extra;
      stale = 0;
    } else if (++stale >= std::max(32, cfg.patience))
      break;
  }
  l.p = std::move(save);
  return steps;
}
} // namespace emi
