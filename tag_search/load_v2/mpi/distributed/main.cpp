// SPDX-License-Identifier: Apache-2.0
#include "../seed.hpp"
#include "blocks.hpp"
#include "placement.hpp"
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace emi {

struct Options {
  string stem, output, initial, profile, nodes, pilot, stats;
  int parts, prior = 0, blocks = 0, starts = 1;
  bool quadratic = false;
  Config cfg;
  Options(int argc, char **argv) {
    require(argc >= 4,
            "usage: emi-refine STEM OUTPUT.part PARTS [options, see distributed/README.md]");
    stem = argv[1];
    output = argv[2];
    auto number = [](const string &text) {
      Count v = 0;
      auto end = text.data() + text.size();
      auto r = std::from_chars(text.data(), end, v);
      require(r.ec == std::errc() && r.ptr == end && v >= 0, "bad integer: " + text);
      return v;
    };
    auto real = [](const string &s) {
      size_t pos;
      double v = std::stod(s, &pos);
      require(pos == s.size() && std::isfinite(v) && v >= 0, "invalid value: " + s);
      return v;
    };
    parts = narrow(number(argv[3]));
    for (int j = 4; j < argc; j++) {
      string key = argv[j];
      auto argument = [&]() {
        require(++j < argc, "missing argument to " + key);
        return string(argv[j]);
      };
      if (key == "--initial")
        initial = argument();
      else if (key == "--cap")
        cfg.cap = number(argument());
      else if (key == "--starts")
        starts = narrow(number(argument()));
      else if (key == "--blocks")
        blocks = narrow(number(argument()));
      else if (key == "--levels")
        cfg.levels = narrow(number(argument()));
      else if (key == "--rounds")
        cfg.rounds = narrow(number(argument()));
      else if (key == "--patience")
        cfg.patience = narrow(number(argument()));
      else if (key == "--bddc")
        cfg.bddc = real(argument());
      else if (key == "--nodes")
        nodes = argument();
      else if (key == "--pilot") {
        pilot = argument();
        stats = argument();
      } else if (key == "--edge-weight") {
        prior = fraction(real(argument()));
        quadratic = true;
      } else if (key == "--activity") {
        profile = argument();
        quadratic = true;
      } else
        throw std::runtime_error("unknown option: " + key);
    }
    require(starts > 0 && starts <= 10000 && (initial.empty() || starts == 1),
            "specify 1 to 10000 starts, or a single initial map");
    require(parts > 0 && cfg.patience > 0 && cfg.rounds > 0 && cfg.levels <= 32,
            "invalid parts, patience, rounds or levels");
  }
};

void generate(World w, Options opt) {
  if (w.rank == 0)
    require(!std::filesystem::exists(opt.output), "output already exists");
  MPI_Barrier(MPI_COMM_WORLD);
  double start = MPI_Wtime();
  Mesh m = buildMesh(opt.stem, w, true);
  const int n = narrow(m.volume.size()), k = opt.parts;
  require(n >= k && n >= w.size, "more workers or parts than tag groups");
  Level top;
  Model model{k, {}};
  for (int i = 0; i < n; ++i) {
    top.weights.push_back({m.volume[i], m.interfaces[i], m.inside[i]});
    model.total += top.weights.back();
  }
  if (!opt.pilot.empty()) {
    if (w.rank == 0)
      model.calibrate(loads(top.weights, readMap(opt.pilot, m, k), k), opt.stats);
    MPI_Bcast(model.coeff.data(), 3, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  }
  Shard local;
  for (auto &[ids, c] : m.local)
    local[ids].vertices = c;
  if (opt.quadratic)
    addEdges(local, opt.stem, m, w, opt.prior, opt.profile);
  top.nets = redistribute(local, w);
  local.clear();
  m.local.clear();
  // Include the expected active quadratic contributions in the seed projection.
  for (auto &[ids, c] : top.nets)
    if (c.vertices || c.active)
      m.local[ids] = c.vertices + (c.active + 500000) / 1000000;
  double prep = MPI_Wtime();
  double referenceScale = 1, best = std::numeric_limits<double>::infinity(), seedSeconds = 0;
  Groups chosen;
  std::ostringstream report;
  int winner = 0;
  for (int trial = 0; trial < opt.starts; ++trial) {
    const double ts = MPI_Wtime();
    string method = "external";
    if (opt.initial.empty() && trial) {
      // Changing only the ParMETIS seed often repeats the identical cut on
      // small meshes. Permute graph rows, then undo the permutation on output.
      Groups order(n);
      std::iota(order.begin(), order.end(), 0);
      std::mt19937 rng(9137u + trial);
      std::shuffle(order.begin(), order.end(), rng);
      Mesh shuffled;
      shuffled.volume.resize(n);
      for (int i = 0; i < n; ++i)
        shuffled.volume[order[i]] = m.volume[i];
      for (auto &[ids, c] : m.local) {
        auto relabeled = ids;
        for (int &i : relabeled)
          i = order[i];
        std::sort(relabeled.begin(), relabeled.end());
        shuffled.local.emplace(std::move(relabeled), c);
      }
      auto p = seed(shuffled, w, k, method, 13 + 7919 * trial);
      for (int i = 0; i < n; ++i)
        top.p[i] = p[order[i]];
    } else if (opt.initial.empty()) {
      top.p = seed(m, w, k, method);
    } else {
      top.p.resize(n);
      if (w.rank == 0)
        top.p = readMap(opt.initial, m, k);
      MPI_Bcast(top.p.data(), n, MPI_INT, 0, MPI_COMM_WORLD);
    }

    auto peak = [&](const Level &l) {
      auto a = loads(l.weights, l.p, k);
      Count hi = 0;
      for (auto x : a) {
        require(x.v > 0, "empty starting part");
        hi = std::max(hi, x.v);
      }
      return hi;
    };
    Count initialPeak = peak(top);
    auto cfg = opt.cfg;
    if (!cfg.cap)
      cfg.cap = initialPeak;
    if (initialPeak > cfg.cap) {
      seedSeconds += MPI_Wtime() - ts;
      continue;
    }
    if (trial + 1 == opt.starts)
      m.local.clear();
    Metrics before = measure(top);
    auto scale = std::max(1., before.cost(cfg.bddc));
    auto original = top.p;
    if (chosen.empty())
      referenceScale = scale;
    seedSeconds += MPI_Wtime() - ts;
    Count owned = top.nets.size(), maxOwned = 0, all = 0;
    MPI_Allreduce(&owned, &maxOwned, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&owned, &all, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    vector<Level> levels;
    levels.push_back(std::move(top));
    while (narrow(levels.size()) <= cfg.levels) {
      auto next = contract(levels.back(), k, cfg.cap / 2, w);
      if (next.p.empty())
        break;
      levels.push_back(std::move(next));
    }
    int count = narrow(levels.size());
    Counters stats;
    for (int d = count - 1; d >= 0; --d) {
      Level &level = levels[d];
      Refiner(level, model, cfg, scale).run(stats, d);
      if (d > 0) {
        auto &fine = levels[d - 1];
        for (int i = 0; i < narrow(fine.p.size()); i++)
          fine.p[i] = level.p[fine.parent[i]];
        levels.pop_back();
      }
    }
    auto &result = levels.front();
    auto objective = [&](const Groups &p, Metrics h) {
      double score = h.cost(cfg.bddc) / scale;
      for (auto x : loads(result.weights, p, k))
        score += .67 * model.loss(x);
      return score;
    };
    int steps =
        improveBlocks(result, model, cfg, scale, before, objective(original, before), opt.blocks);

    Metrics after = measure(result);
    Count finalPeak = peak(result);
    require(finalPeak <= cfg.cap, "load cap exceeded");
    require(objective(result.p, after) <= objective(original, before) + 1.e-8 &&
                after.cost(0) <= before.cost(0) &&
                (!cfg.bddc || after.junctions <= before.junctions),
            "global score guard failed");

    // Compare all starts on the same scale. The solver's busiest rank can
    // be limited by volume, interface rows, or both on a single worker.
    double maxVolume = 0, maxSides = 0, maxJoint = 0;
    for (auto x : loads(result.weights, result.p, k)) {
      auto d = model.deviation(x);
      maxVolume = std::max(maxVolume, d[0]);
      maxSides = std::max(maxSides, d[1]);
      maxJoint = std::max(maxJoint, .68 * d[0] + .32 * d[1]);
    }
    double merit =
        after.cost(cfg.bddc) / referenceScale + 2 * (maxJoint + .35 * maxVolume + .15 * maxSides);
    if (merit < best) {
      best = merit;
      chosen = result.p;
      winner = trial;
      report.str("");
      report << std::setprecision(10) << "workers=" << w.size << " parts=" << k << " groups=" << n
             << " seed=" << method << " tetrahedra=" << model.total.v << " inside=" << model.total.c
             << " sides=" << model.total.f << " nets=" << all << " peak_owned_nets=" << maxOwned
             << " block_passes=" << steps << " levels=" << count << " passes=" << stats.passes
             << " early_stops=" << stats.early << " moves=" << stats.moves
             << " max_batch=" << stats.maxBatch << " cap=" << cfg.cap
             << " seed_peak=" << initialPeak << " max_tets=" << finalPeak
             << " seed_halo=" << before.vertices << " halo=" << after.vertices
             << " seed_edges=" << before.edges << " edges=" << after.edges
             << " seed_expected=" << before.cost(0) << " expected=" << after.cost(0)
             << " seed_junctions=" << before.junctions << " junctions=" << after.junctions
             << " seed_score=" << objective(original, before)
             << " score=" << objective(result.p, after) << " weights=" << model.coeff[0] << ","
             << model.coeff[1] << "," << model.coeff[2] << " edge_prior=" << opt.prior / 1e6
             << " bddc=" << cfg.bddc;
    }
    top = std::move(result);
  }
  require(!chosen.empty(), "no feasible start under --cap; supply a feasible --initial map");
  top.p = std::move(chosen);
  Placement cost;
  if (!opt.nodes.empty())
    cost = place(top, topology(opt.nodes, k, w));
  double refined = MPI_Wtime();
  if (w.rank != 0)
    return;
  FILE *out = std::fopen(opt.output.c_str(), "wx");
  require(out != nullptr, "cannot create " + opt.output);
  bool ok = std::fprintf(out, "%zu\n", 2 * m.tagGroup.size()) > 0;
  for (auto [tag, g] : m.tagGroup)
    ok &= std::fprintf(out, "%d\n%d\n", tag, top.p[g]) > 0;
  ok &= std::fclose(out) == 0;
  if (!ok) {
    std::remove(opt.output.c_str());
    throw std::runtime_error("output write failed");
  }
  std::cout << report.str() << " starts=" << opt.starts << " winner=" << winner
            << " node_before=" << cost.before / 1e6 << " node_after=" << cost.after / 1e6
            << " swaps=" << cost.swaps << " mesh_s=" << prep - start << " seed_s=" << seedSeconds
            << " refine_s=" << refined - prep - seedSeconds << " total_s=" << MPI_Wtime() - start
            << std::endl;
}
} // namespace emi
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  emi::World w;
  MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
  MPI_Comm_size(MPI_COMM_WORLD, &w.size);
  try {
    emi::generate(w, emi::Options(argc, argv));
  } catch (const std::exception &e) {
    std::cerr << "rank " << w.rank << ": " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }
  MPI_Finalize();
  return 0;
}
