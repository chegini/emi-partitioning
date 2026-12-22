// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "fields.hpp"
#include <random>
#include <tuple>

namespace emi {

struct Config {
  int levels = 4, rounds = 40, patience = 6;
  double bddc = 0;
  Count cap = 0;
};
struct Level {
  vector<Work> weights;
  Groups p, parent;
  Shard nets;
};
struct Choice {
  double strength;
  int other;
};

// One strongest incident connection per group, without a replicated adjacency matrix.
// On coarser levels, contract only within a part to preserve the starting load.
inline Groups partners(const Level &level, bool same, Count cap) {
  int n = narrow(level.p.size());
  vector<Choice> a(n, Choice{-1, -1});
  for (auto &[ids, c] : level.nets) {
    double score = double(c.equivalent()) / (ids.size() - 1);
    for (int i : ids)
      for (int j : ids) {
        if (i == j || ((level.p[i] == level.p[j]) != same))
          continue;
        if (same && (level.weights[i].v + level.weights[j].v > cap))
          continue;
        if (score > a[i].strength || (score == a[i].strength && j < a[i].other))
          a[i] = {score, j};
      }
  }
  MPI_Allreduce(MPI_IN_PLACE, a.data(), n, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD);
  Groups result;
  for (auto x : a)
    result.push_back(x.other);
  return result;
}
inline Level contract(Level &fine, int parts, Count cap, World w) {
  int n = narrow(fine.p.size());
  if (n <= 2 * parts)
    return {};
  Groups match = partners(fine, true, cap);
  Level coarse;
  Groups ids(n, -1);
  for (int i = 0; i < n; ++i) {
    if (ids[i] != -1)
      continue;
    ids[i] = narrow(coarse.weights.size());
    Work a = fine.weights[i];
    int j = match[i];
    if (j >= 0 && match[j] == i) {
      a += fine.weights[j];
      ids[j] = ids[i];
    }
    coarse.weights.push_back(a);
    coarse.p.push_back(fine.p[i]);
  }
  if (coarse.p.size() > size_t(n) * .97)
    return {};
  Shard projected;
  for (auto &[net, c] : fine.nets) {
    Groups nodes;
    for (int i : net)
      nodes.push_back(ids[i]);
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    if (nodes.size() > 1)
      projected[nodes] += c;
  }
  fine.parent = std::move(ids);
  coarse.nets = redistribute(projected, w);
  return coarse;
}

struct Metrics {
  Count vertices = 0, edges = 0, active = 0, junctions = 0;
  double cost(double bddc) const { return vertices + active / 1e6 + bddc * junctions; }
};
inline Count junction(Count k) { return k >= 3 ? 1 : 0; }
inline Metrics measure(const Level &l) {
  std::array<Count, 4> totals{};
  Groups seen(l.p.size(), -1);
  int stamp = 0;
  for (auto &[ids, c] : l.nets) {
    Count k = 0;
    for (int i : ids)
      if (seen[l.p[i]] != stamp) {
        seen[l.p[i]] = stamp;
        ++k;
      }
    ++stamp;
    totals[0] += (k - 1) * c.vertices;
    totals[1] += (k - 1) * c.edges;
    totals[2] += (k - 1) * c.active;
    totals[3] += junction(k) * c.vertices;
  }
  MPI_Allreduce(MPI_IN_PLACE, totals.data(), 4, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  return {totals[0], totals[1], totals[2], totals[3]};
}

struct Move {
  int u, v, d;
}; // move u to d, optionally swap it with v
struct Counters {
  int passes = 0, early = 0, moves = 0, maxBatch = 0;
};
struct Refiner {
  Level &l;
  const Model &model;
  const Config &cfg;
  const double scale;
  struct Net {
    const Groups &ids;
    Weight weight;
    vector<std::pair<int, int>> counts;
    int touches(int r) const {
      for (auto [rank, c] : counts)
        if (rank == r)
          return c;
      return 0;
    }
    void change(int src, int dst) {
      for (auto it = counts.begin(); it != counts.end(); ++it)
        if (it->first == src) {
          if (--it->second == 0) {
            *it = counts.back();
            counts.pop_back();
          }
          break;
        }
      for (auto &x : counts)
        if (x.first == dst) {
          ++x.second;
          return;
        }
      counts.emplace_back(dst, 1);
    }
  };
  vector<Net> nets;
  vector<Groups> incident;
  vector<Work> a;
  Refiner(Level &level, const Model &m, const Config &c, double norm)
      : l(level), model(m), cfg(c), scale(norm), incident(l.p.size()),
        a(loads(l.weights, l.p, m.parts)) {
    for (auto &[ids, weight] : l.nets) {
      Net net{ids, weight, {}};
      for (int i : ids) {
        incident[i].push_back(narrow(nets.size()));
        net.change(-1, l.p[i]);
      }
      nets.push_back(std::move(net));
    }
  }
  // Sparse owner multiplicities make single transfers independent of the
  // number of pins. A shared net in a swap keeps exactly the same owners.
  void delta(int u, int dest, int other, Count &volume, Count &corners) const {
    for (int j : incident[u]) {
      const auto &net = nets[j];
      if (other >= 0 && std::binary_search(net.ids.begin(), net.ids.end(), other))
        continue;
      int diff = (net.touches(dest) == 0) - (net.touches(l.p[u]) == 1);
      Count k = net.counts.size();
      volume += diff * net.weight.equivalent();
      if (cfg.bddc > 0)
        corners += net.weight.vertices * (junction(k + diff) - junction(k));
    }
  }
  void transfer(int i, int dst) {
    int src = l.p[i];
    for (int j : incident[i])
      nets[j].change(src, dst);
    a[src] = a[src] - l.weights[i];
    a[dst] += l.weights[i];
    l.p[i] = dst;
  }
  double penalty(Work x) const { return .67 * model.loss(x); }
  double loadCost() const {
    double s = 0;
    for (auto x : a)
      s += penalty(x);
    return s;
  }
  bool valid() const {
    for (auto x : a)
      if (x.v <= 0 || x.v > cfg.cap)
        return false;
    return true;
  }

  void run(Counters &stats, int depth) {
    if (model.parts == 1 || size_t(model.parts) == l.p.size())
      return;
    std::mt19937 rng(9149u + unsigned(depth));
    auto baseline = measure(l);
    Count limit = baseline.vertices * 1000000 + baseline.active, volume = limit,
          corners = baseline.junctions;
    auto cost = [&]() { return volume / 1e6 + cfg.bddc * corners; };
    if (!valid())
      throw std::runtime_error("invalid level seed");
    Groups best = l.p;
    double optimum = cost() / scale + loadCost();
    int stale = 0;
    for (int iter = 0; iter < cfg.rounds; ++iter) {
      ++stats.passes;
      Groups near = partners(l, false, cfg.cap);
      vector<Groups> members(model.parts);
      for (int i = 0; i < narrow(l.p.size()); i++)
        members[l.p[i]].push_back(i);
      vector<Move> proposals;
      vector<double> change;
      vector<Count> local;
      auto propose = [&](int i, int j, int d) {
        int r = l.p[i];
        if (d == r)
          return;
        Work diff = l.weights[i];
        if (j >= 0)
          diff = diff - l.weights[j];
        auto x = a[r] - diff, y = a[d] + diff;
        if (!x.v || x.v > cfg.cap || y.v > cfg.cap)
          return;
        change.push_back(penalty(x) + penalty(y) - penalty(a[r]) - penalty(a[d]));
        proposals.push_back({i, j, d});
        Count dv = 0, dc = 0;
        delta(i, d, j, dv, dc);
        if (j >= 0)
          delta(j, r, i, dv, dc);
        local.push_back(dv);
        local.push_back(dc);
      };
      // Identical proposal order on all workers. Each computes gains only
      // on its own shard. One compact reduction evaluates the entire batch.
      for (int i = 0; i < narrow(l.p.size()); ++i) {
        if (near[i] >= 0) {
          int d = l.p[near[i]];
          propose(i, -1, d);
          propose(i, near[i], d);
          if (l.p.size() < 100) {
            for (int j : members[d])
              if (j != near[i])
                propose(i, j, d);
          } else
            propose(i, members[d][rng() % members[d].size()], d);
        }
        int d = rng() % model.parts;
        propose(i, -1, d);
        propose(i, members[d][rng() % members[d].size()], d);
      }
      if (!local.empty())
        MPI_Allreduce(MPI_IN_PLACE, local.data(), narrow(local.size()), MPI_INT64_T, MPI_SUM,
                      MPI_COMM_WORLD);
      Groups order;
      for (int i = 0; i < narrow(change.size()); ++i) {
        change[i] += (local[2 * i] / 1e6 + cfg.bddc * local[2 * i + 1]) / scale;
        // Prefer moves that also satisfy the final communication bounds.
        if (iter % 3 != 2 &&
            (volume + local[2 * i] > limit || corners + local[2 * i + 1] > baseline.junctions))
          continue;
        // A small annealing window permits uphill steps. Restore the best map.
        double T = .002 * std::exp(-.30 * iter);
        if (change[i] < -1e-12 ||
            (iter < cfg.rounds / 2 && change[i] < -T * std::log((rng() + 1.) / 4294967297.)))
          order.push_back(i);
      }
      std::sort(order.begin(), order.end(),
                [&](int i, int j) { return std::tie(change[i], i) < std::tie(change[j], j); });
      // Disjoint part pairs ensure independent load and copy-count changes.
      Groups busy(model.parts), batch;
      for (int i : order) {
        auto [u, v, d] = proposals[i];
        int r = l.p[u];
        if (busy[r] || busy[d])
          continue;
        busy[r] = busy[d] = 1;
        batch.push_back(i);
      }
      // Crosspoint penalties are nonlinear in the number of owners. Avoid
      // touching a net twice even when its two moves use disjoint part pairs.
      Groups blocked(batch.size());
      if (cfg.bddc > 0 && batch.size() > 1) {
        Groups touched(nets.size(), -1);
        for (int j = 0; j < narrow(batch.size()); ++j) {
          auto move = proposals[batch[j]];
          for (int u : {move.u, move.v})
            if (u >= 0)
              for (int k : incident[u]) {
                if (touched[k] >= 0 && touched[k] != j)
                  blocked[j] = 1;
                touched[k] = j;
              }
        }
        MPI_Allreduce(MPI_IN_PLACE, blocked.data(), narrow(blocked.size()), MPI_INT, MPI_MAX,
                      MPI_COMM_WORLD);
      }
      int applied = 0;
      for (int j = 0; j < narrow(batch.size()); ++j)
        if (!blocked[j]) {
          int i = batch[j];
          auto [u, v, d] = proposals[i];
          int r = l.p[u];
          transfer(u, d);
          if (v >= 0)
            transfer(v, r);
          volume += local[2 * i];
          corners += local[2 * i + 1];
          ++applied;
        }
      stats.moves += applied;
      stats.maxBatch = std::max(stats.maxBatch, applied);
      double score = cost() / scale + loadCost();
      if (volume <= limit && corners <= baseline.junctions && score < optimum - 1e-12) {
        best = l.p;
        optimum = score;
        stale = 0;
      } else if (++stale >= cfg.patience) {
        ++stats.early;
        break;
      }
    }
    auto check = measure(l);
    require(volume == check.vertices * 1000000 + check.active &&
                (!cfg.bddc || corners == check.junctions),
            "incremental cost mismatch");
    l.p = std::move(best);
    a = loads(l.weights, l.p, model.parts);
    require(valid() && std::abs(measure(l).cost(cfg.bddc) / scale + loadCost() - optimum) < 1e-7,
            "level audit failed");
  }
};
} // namespace emi
