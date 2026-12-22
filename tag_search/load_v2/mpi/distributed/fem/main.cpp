// SPDX-License-Identifier: Apache-2.0
#include "../../seed.hpp"
#include "memory/cost.hpp"
#include "joint/cost.hpp"
#include "model.hpp"
#include "profile/cost.hpp"
#include "wait/cost.hpp"
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <random>
namespace emi::fem {
inline bool feasible(const Quality &q, const Quality &limit) {
  return q.peers <= limit.peers && q.cut <= limit.cut && q.halo <= limit.halo &&
         q.edgeHalo <= limit.edgeHalo && q.peakV <= limit.peakV && q.peakE <= limit.peakE &&
         q.peakBytes <= limit.peakBytes && q.peakTets <= limit.peakTets &&
         q.peakSides <= limit.peakSides && q.splits <= limit.splits;
}
inline double score(const Quality &q, const Quality &ref) {
  auto ratio = [](Count x, Count y) { return double(x) / std::max<Count>(1, y); };
  return .45 * ratio(q.peers, ref.peers) + .40 * ratio(q.halo, ref.halo) +
         .20 * ratio(q.edgeHalo, ref.edgeHalo) + .08 * ratio(q.peakV, ref.peakV) +
         .06 * ratio(q.peakE, ref.peakE) + .20 * ratio(q.peakBytes, ref.peakBytes) +
         .06 * ratio(q.peakSides, ref.peakSides);
}
Groups fresh(const ModelData &d, int k, World w, bool peers, const Joint *joint,
             const Profile *profile) {
  int n = narrow(d.mesh.volume.size());
  vector<Groups> trials;
  for (int trial = 0; trial < (joint || profile ? 32 : 16); ++trial) {
    Groups order(n);
    std::iota(order.begin(), order.end(), 0);
    std::mt19937 rng(9137u + trial);
    if (trial)
      std::shuffle(order.begin(), order.end(), rng);
    Mesh m;
    m.volume.resize(n);
    for (int i = 0; i < n; ++i)
      m.volume[order[i]] = d.mesh.volume[i];
    for (auto &[ids, c] : d.shard)
      if (c.vertices) {
        auto g = ids;
        for (int &i : g)
          i = order[i];
        std::sort(g.begin(), g.end());
        m.local[g] = c.vertices;
      }
    // A cell without its own bath tag follows its strongest membrane contact.
    string method;
    auto a = seed(m, w, k, method, 13 + 7919 * trial);
    Groups p(n);
    for (int i = 0; i < n; ++i)
      p[i] = a[order[i]];
    vector<Count> strongest(n);
    for (auto &[pair, c] : d.contacts) {
      auto [i, j] = pair;
      if (d.mesh.volume[i] == d.mesh.inside[i] && c > strongest[i]) {
        p[i] = p[j];
        strongest[i] = c;
      }
    }
    // A disc-only fragment has no bath vertices in the seed projection.
    // Keep a leaf on the same rank as its unique electrical neighbour.
    for (int i = 0; i < n; ++i)
      if (!strongest[i] && d.mesh.volume[i] == d.mesh.inside[i] && d.adj[i].size() == 1)
        p[i] = p[d.adj[i].front()];
    if (narrow(std::set<int>(p.begin(), p.end()).size()) == k)
      trials.push_back(std::move(p));
  }
  require(!trials.empty(), "no valid starts");
  auto metrics = evaluate(d, trials, k, peers);
  int best = 0;
  auto value = [&](int i) {
    auto &q = metrics[i];
    if (profile)
      return 2 * q.splits + profile->cost(trials[i], q);
    if (joint)
      return 2 * q.splits + joint->cost(q, metrics.front());
    return 2 * q.splits + score(q, metrics.front()) +
           .20 * double(q.peakTets) / metrics.front().peakTets;
  };
  for (int i = 1; i < narrow(metrics.size()); ++i)
    if (value(i) < value(best))
      best = i;
  return trials[best];
}
struct Plan {
  Groups map;
  Quality initial, final;
  int moves = 0, probes = 0;
};
inline Plan optimize(const ModelData &d, Groups initial, int k, int budget, bool peers,
                     const Joint *joint, const Profile *profile, bool wait, const Front *front, const Memory *memory) {
  const int n = narrow(initial.size());
  Quality base = evaluate(d, {initial}, k, peers, front != nullptr)[0];
  Plan plan{initial, base, base};
  auto limits = base;
  if (wait || front) {
    // A one-percent budget permits trades between halo and workload spread.
    // The pair count, connectivity and membrane cut remain hard bounds.
    limits.halo += base.halo / 100;
    limits.edgeHalo += base.edgeHalo / 100;
    limits.peakV += base.peakV / 100;
    limits.peakE += base.peakE / 100;
    limits.peakBytes += base.peakBytes / 100;
    limits.peakTets += base.peakTets / 100;
    limits.peakSides += base.peakSides / 100;
  }
  if (front) {
    limits.peakBytes = base.peakBytes;
    limits.halo = base.halo + base.halo / 200;
    limits.edgeHalo = base.edgeHalo + base.edgeHalo / 200;
  }
  auto admissible = [&](const Quality &q) {
    return (!front || q.peakPair <= base.peakPair) && feasible(q, limits) &&
           (!joint || joint->accepts(q, base));
  };
  Memory::Estimate seedMemory, currentMemory;
  if (memory)
    seedMemory = currentMemory = memory->predict(*front, initial, base);
  auto objective = [&](const Quality &q, const Groups &map) {
    if (front)
      return 2 * q.splits + front->score(map, q, base);
    if (wait)
      return 2 * q.splits + WaitCost(q).score(q, base);
    if (profile)
      return 2 * q.splits + profile->cost(map, q);
    return 2 * q.splits + (joint ? joint->cost(q, base) : score(q, base));
  };
  std::mt19937 gen(5833);
  auto &p = plan.map;
  // Feasible one- and two-group exchanges across each physical boundary.
  // Keep the search finite even when many neighbours have identical tags.
  for (int pass = 0; pass < budget; ++pass) {
    auto &curr = plan.final;
    vector<Groups> members(k);
    for (int i = 0; i < n; ++i)
      members[p[i]].push_back(i);
    vector<std::array<int, 3>> moves;
    for (int i = 0; i < n; ++i) {
      int r = p[i];
      std::set<int> destinations;
      for (int j : d.adj[i])
        if (p[j] != r)
          destinations.insert(p[j]);
      for (int s : destinations) {
        auto add = [&](int j) {
          const Count dv = d.mesh.volume[i] - (j < 0 ? 0 : d.mesh.volume[j]);
          const Count df = d.mesh.interfaces[i] - (j < 0 ? 0 : d.mesh.interfaces[j]);
          if (curr.ranks[r].tets <= dv || curr.ranks[r].tets - dv > limits.peakTets ||
              curr.ranks[s].tets + dv > limits.peakTets ||
              curr.ranks[r].sides - df > limits.peakSides ||
              curr.ranks[s].sides + df > limits.peakSides)
            return;
          moves.push_back({i, j, s});
        };
        add(-1);
        for (int j : members[s])
          if (j > i ||
              std::none_of(d.adj[j].begin(), d.adj[j].end(), [&](int v) { return p[v] == r; }))
            add(j);
      }
    }
    std::shuffle(moves.begin(), moves.end(), gen);
    vector<Groups> maps;
    for (auto [i, j, s] : moves) {
      Groups a = p;
      a[i] = s;
      if (j >= 0)
        a[j] = p[i];
      if (disconnected(d.adj, a, k) > curr.splits)
        continue;
      maps.push_back(std::move(a));
      if (maps.size() == 160)
        break;
    }
    // Enumerate connected two-part recuts for small neighbours. Keep
    // one label fixed to avoid evaluating a rank permutation twice.
    for (int r = 0; r < k && maps.size() < 512; ++r)
      for (int s = r + 1; s < k && maps.size() < 512; ++s) {
        if (members[r].size() + members[s].size() > 14)
          continue;
        bool near = false;
        for (int v : members[r])
          for (int j : d.adj[v])
            if (p[j] == s)
              near = true;
        if (!near)
          continue;
        Groups ids = members[r];
        ids.insert(ids.end(), members[s].begin(), members[s].end());
        const Count tv = curr.ranks[r].tets + curr.ranks[s].tets;
        const Count tf = curr.ranks[r].sides + curr.ranks[s].sides;
        for (unsigned mask = 1; mask < (1u << ids.size()) - 1 && maps.size() < 512; mask += 2) {
          Count v = 0, f = 0;
          for (size_t j = 0; j < ids.size(); ++j)
            if (mask & (1u << j)) {
              v += d.mesh.volume[ids[j]];
              f += d.mesh.interfaces[ids[j]];
            }
          if (std::max(v, tv - v) > limits.peakTets || std::max(f, tf - f) > limits.peakSides)
            continue;
          Groups a = p;
          for (size_t j = 0; j < ids.size(); ++j)
            a[ids[j]] = (mask & (1u << j)) ? r : s;
          if (a != p && disconnected(d.adj, a, k) <= curr.splits)
            maps.push_back(std::move(a));
        }
      }
    // Rank labels affect ownership and multigrid redistribution. Reassign
    // whole parts without changing a single cut or interface.
    if (memory)
      for (int r = 0; r < k; ++r)
        for (int s = r + 1; s < k && maps.size() < 576; ++s) {
          Groups a = p;
          for (int &owner : a) {
            if (owner == r) owner = s;
            else if (owner == s) owner = r;
          }
          maps.push_back(std::move(a));
        }
    if (maps.empty())
      break;
    plan.probes += narrow(maps.size());
    auto metrics = evaluate(d, maps, k, peers, front != nullptr);
    int winner = -1;
    double best = objective(curr, p);
    if (memory)
      best = .30 * best + .70 * currentMemory.cost(seedMemory);
    for (int i = 0; i < narrow(metrics.size()); ++i) {
      auto &q = metrics[i];
      if (!admissible(q))
        continue;
      double value = objective(q, maps[i]);
      if (memory) {
        auto pred = memory->predict(*front, maps[i], q);
        if (!currentMemory.allows(pred))
          continue;
        value = .30 * value + .70 * pred.cost(seedMemory);
      }
      if (value < best - 1.e-10) {
        best = value;
        winner = i;
      }
    }
    if (winner < 0) {
      if (maps.size() < 160)
        break;
      continue;
    }
    ++plan.moves;
    p = std::move(maps[winner]);
    curr = std::move(metrics[winner]);
    if (memory)
      currentMemory = memory->predict(*front, p, curr);
  }
  plan.final = evaluate(d, {p}, k, peers, front != nullptr)[0];
  if (memory)
    require(seedMemory.allows(memory->predict(*front, p, plan.final)), "memory guard failed");
  require(admissible(plan.final), "final partition guard failed");
  return plan;
}

void generate(World w, int argc, char **argv) {
  Memory memoryCosts;
  const Memory *memory = nullptr;
  string memoryPath;
  if (argc > 1 && string(argv[1]) == "--memory") {
    require(argc >= 5 && string(argv[3]) == "--front", "--memory requires MODEL --front PILOT");
    memoryPath = argv[2];
    memory = &memoryCosts;
    argc -= 2;
    argv += 2;
  }
  Front frontCosts;
  const Front *front = nullptr;
  string frontPath;
  if (argc > 1 && string(argv[1]) == "--front") {
    require(argc >= 3, "missing pilot file");
    frontPath = argv[2];
    front = &frontCosts;
    argc -= 2;
    argv += 2;
  }
  Profile profileCosts;
  const Profile *profile = nullptr;
  string profilePath;
  if (argc > 1 && string(argv[1]) == "--profile") {
    require(argc >= 3, "missing profile file");
    profilePath = argv[2];
    profile = &profileCosts;
    argc -= 2;
    argv += 2;
  }
  Joint costs;
  const Joint *joint = nullptr;
  if (argc > 1 && string(argv[1]) == "--joint") {
    require(argc >= 3, "missing calibration path");
    costs.read(argv[2], w);
    joint = &costs;
    argc -= 2;
    argv += 2;
  }
  const bool wait = argc > 1 && string(argv[1]) == "--wait";
  require(!wait || (!profile && !joint), "--wait requires a fixed seed and no other cost model");
  bool peers = wait || (argc > 1 && string(argv[1]) == "--peers");
  if (peers) {
    --argc;
    ++argv;
  }
  require(!front || (!peers && !joint && !profile), "--front cannot be combined with other costs");
  peers = peers || joint || profile || front;
  require(argc >= 6 && (argc - 4) % 2 == 0, "usage: emi-fem [--profile FILE] [--peers | --joint "
                                            "MODEL | --wait | [--memory MODEL] --front FILE] STEM PARTS "
                                            "PASSES INPUT.part|- OUTPUT.part [INPUT.part "
                                            "OUTPUT.part ...]");
  auto number = [](string s) {
    int v = 0;
    auto r = std::from_chars(s.data(), s.data() + s.size(), v);
    require(r.ec == std::errc() && r.ptr == s.data() + s.size() && v >= 0, "invalid argument");
    return v;
  };
  int k = number(argv[2]), passes = number(argv[3]);
  require(k > 0 && passes <= 1000, "bad rank count or pass budget");
  double start = MPI_Wtime();
  auto d = extract(argv[1], w);
  if (front)
    frontCosts.read(frontPath, d.mesh, w);
  if (memory)
    memoryCosts.read(memoryPath, k, frontCosts, w);
  if (profile)
    profileCosts.read(profilePath, d.mesh, k, w);
  double ready = MPI_Wtime();
  require(k <= narrow(d.mesh.volume.size()), "more parts than groups");
  if (w.rank == 0)
    std::cout << "parts=" << k << " vertices=" << d.vertices << " edges=" << d.edges
              << " mesh_s=" << ready - start << std::endl;
  if (!w.rank) {
    std::cout << "components=" << disconnected(d.adj, Groups(d.adj.size()), 1) + 1 << std::endl;
    for (auto [tag, g] : d.mesh.tagGroup)
      if (d.adj[g].empty() || d.mesh.inside[g] == d.mesh.volume[g]) {
        std::cout << "tag=" << tag << " degree=" << d.adj[g].size() << " tets=" << d.mesh.volume[g]
                  << std::endl;
      }
  }
  for (int arg = 4; arg < argc; arg += 2) {
    require(!(wait || front) || string(argv[arg]) != "-", "refinement needs a seed partition");
    double begin = MPI_Wtime();
    Groups initial(d.mesh.volume.size());
    string path = argv[arg + 1];
    if (!w.rank) {
      require(!std::filesystem::exists(path), "output already exists");
      if (string(argv[arg]) != "-")
        initial = readMap(argv[arg], d.mesh, k);
    }
    if (string(argv[arg]) == "-")
      initial = fresh(d, k, w, peers, joint, profile);
    MPI_Bcast(initial.data(), narrow(initial.size()), MPI_INT, 0, MPI_COMM_WORLD);
    auto plan = optimize(d, initial, k, passes, peers, joint, profile, wait, front, memory);
    if (w.rank)
      continue;
    std::cout << "pair=" << (arg - 4) / 2 << " probes=" << plan.probes << " moves=" << plan.moves
              << " search_s=" << MPI_Wtime() - begin << std::endl;
    for (int stage = 0; stage < 2; ++stage) {
      const auto &q = stage ? plan.final : plan.initial;
      std::cout << "stage=" << stage << " pairs=" << (peers ? q.peers : -1)
                << " splits=" << q.splits << " membrane_cut=" << q.cut << " halo=" << q.halo
                << " edge_halo=" << q.edgeHalo << " peak_shared_v=" << q.peakV
                << " peak_shared_e=" << q.peakE << " peak_bytes=" << q.peakBytes
                << " peak_tets=" << q.peakTets << " peak_sides=" << q.peakSides << std::endl;
      if (front)
        std::cout << "peak_pair=" << q.peakPair << " objective=" << std::setprecision(14)
                  << front->score(stage ? plan.map : initial, q, plan.initial) << std::endl;
      if (memory) {
        auto x = memory->predict(*front, stage ? plan.map : initial, q);
        std::cout << std::setprecision(16) << "rss_p1=" << x.peak[0] << " rss_p2=" << x.peak[1]
                  << " hierarchy_p1=" << x.hierarchy[0] << " hierarchy_p2=" << x.hierarchy[1]
                  << " active=" << x.active << std::endl;
      }
      if (wait) {
        const WaitCost cost(q);
        std::cout << std::setprecision(12) << "spread=" << cost.spread << " excess=" << cost.excess
                  << " max_partners=" << cost.peerPeak << " score=" << cost.score(q, plan.initial)
                  << std::endl;
      }
      if (profile)
        std::cout << "profile_score=" << std::setprecision(15)
                  << profile->cost(stage ? plan.map : initial, q) << std::endl;
      if (joint) {
        auto x = load(q);
        std::cout << "cost=" << joint->cost(q, plan.initial) << " p1=" << x[0] << " p2=" << x[1]
                  << " nnz=" << x[2];
        for (int i = 0; i < 2; ++i) {
          const auto &m = joint->modes[i];
          std::cout << " MiB_" << i << "=" << m.memory(x) << " iteration_ratio_" << i << "="
                    << m.iterations(x, load(plan.initial));
        }
        std::cout << std::endl;
      }
      for (int r = 0; r < k; ++r) {
        const auto &x = q.ranks[r];
        std::cout << "rank=" << r << " vertices=" << x.v << " edges=" << x.e << " nnz=" << x.nnz()
                  << " bytes=" << x.bytes() << " shared_v=" << x.sharedV
                  << " shared_e=" << x.sharedE << " tets=" << x.tets << " sides=" << x.sides
                  << std::endl;
      }
    }
    // A diagnostic is still emitted for an infeasible input, but no disconnected
    // map may be silently forwarded to the solver.
    if (plan.final.splits > 0)
      continue;
    FILE *out = std::fopen(path.c_str(), "wx");
    require(out != nullptr, "cannot create output");
    bool ok = std::fprintf(out, "%zu\n", 2 * d.mesh.tagGroup.size()) > 0;
    for (auto [t, i] : d.mesh.tagGroup)
      ok &= std::fprintf(out, "%d\n%d\n", t, plan.map[i]) > 0;
    ok &= std::fclose(out) == 0;
    if (!ok) {
      std::remove(path.c_str());
      throw std::runtime_error("file write failed");
    }
  }
}
} // namespace emi::fem
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  emi::World w;
  MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
  MPI_Comm_size(MPI_COMM_WORLD, &w.size);
  try {
    emi::fem::generate(w, argc, argv);
  } catch (const std::exception &e) {
    std::cerr << "rank " << w.rank << " " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  MPI_Finalize();
}
