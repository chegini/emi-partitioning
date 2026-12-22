// SPDX-License-Identifier: Apache-2.0
#include "mesh.hpp"
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include "seed.hpp"
#include <random>

namespace emi {

// Only the compressed tag-level nets are replicated for independent search.
// Tetrahedra, mesh vertices, face records and ParMETIS rows stay distributed.
Nets compactNets(Mesh &mesh, World w) {
  Groups data;
  for (auto &[ids, weight] : mesh.local) {
    data.push_back(narrow(ids.size()));
    data.push_back(narrow(weight));
    data.insert(data.end(), ids.begin(), ids.end());
  }
  mesh.local.clear();
  Groups sizes(w.size), offsets(w.size);
  int len = narrow(data.size());
  MPI_Allgather(&len, 1, MPI_INT, sizes.data(), 1, MPI_INT, MPI_COMM_WORLD);
  size_t total = 0;
  for (int i = 0; i < w.size; ++i) {
    offsets[i] = narrow(total);
    total += sizes[i];
  }
  Groups all(narrow(total));
  MPI_Allgatherv(data.data(), len, MPI_INT, all.data(), sizes.data(), offsets.data(), MPI_INT,
                 MPI_COMM_WORLD);
  Nets nets;
  for (size_t j = 0; j < all.size();) {
    int s = all[j++], weight = all[j++];
    nets[Groups(all.begin() + j, all.begin() + j + s)] += weight;
    j += s;
  }
  return nets;
}
struct Load {
  Count v = 0, f = 0, c = 0;
  void add(const Mesh &mesh, int i, int sign) {
    v += sign * mesh.volume[i];
    f += sign * mesh.interfaces[i];
    c += sign * mesh.inside[i];
  }
};

struct Search {
  const Mesh &mesh;
  const Nets &nets;
  int parts, n;
  Count cap, normal, haloBound = 0;
  Load sum;
  vector<vector<const Nets::value_type *>> incident;
  vector<Groups> neighbours;
  Groups best;
  double objective = std::numeric_limits<double>::infinity();

  Search(const Mesh &m, const Nets &h, int k, Count limit)
      : mesh(m), nets(h), parts(k), n(narrow(m.volume.size())), cap(limit), normal(1), incident(n),
        neighbours(n) {
    for (int i = 0; i < n; ++i)
      sum.add(m, i, 1);
    for (auto &net : nets)
      for (int i : net.first) {
        incident[i].push_back(&net);
        for (int j : net.first)
          if (j != i)
            neighbours[i].push_back(j);
      }
    for (auto &a : neighbours) {
      std::sort(a.begin(), a.end());
      a.erase(std::unique(a.begin(), a.end()), a.end());
    }
  }
  double loss(Load a) const {
    double v = double(a.v) * parts / sum.v - 1;
    double s = sum.f ? double(a.f) * parts / sum.f - 1 : 0;
    double i = sum.c ? double(a.c) * parts / sum.c - 1 : 0;
    double work = std::max(0., .57 * v + .38 * s + .05 * i);
    return .60 * v * v + .13 * s * s + .025 * i * i + 3.6 * work * work +
           .55 * std::max(0., s) * std::max(0., s);
  }
  vector<Load> loads(const Groups &p) const {
    vector<Load> a(parts);
    for (int i = 0; i < n; ++i)
      a.at(p[i]).add(mesh, i, 1);
    return a;
  }
  Count halo(const Groups &p) const {
    Count h = 0;
    Groups seen(parts, -1);
    int stamp = 0;
    for (auto &[ids, c] : nets) {
      h -= c;
      for (int i : ids)
        if (seen[p[i]] != stamp) {
          seen[p[i]] = stamp;
          h += c;
        }
      ++stamp;
    }
    return h;
  }
  void consider(const Groups &p, const vector<Load> &a, Count h) {
    if (haloBound && h >= haloBound)
      return;
    double score = double(h) / normal;
    for (auto x : a) {
      if (x.v == 0 || x.v > cap)
        return;
      score += .67 * loss(x);
    }
    if (score < objective) {
      objective = score;
      best = p;
    }
  }
  // A single group change adds a copy on a new owner and removes a copy
  // when the previous owner disappears. Apply the two halves of swaps in order.
  Count move(Groups &p, int u, int dest) const {
    Count delta = 0;
    for (auto net : incident[u]) {
      bool last = true, first = true;
      for (int j : net->first)
        if (j != u) {
          last &= p[j] != p[u];
          first &= p[j] != dest;
        }
      delta += net->second * (int(first) - int(last));
    }
    p[u] = dest;
    return delta;
  }
  void refine(Groups p, int trial) {
    std::mt19937 gen(23151u + unsigned(trial));
    auto a = loads(p);
    Count h = halo(p);
    consider(p, a, h);
    if (parts == 1 || parts == n)
      return;
    // Scale by a typical per-group halo cost, independent of PT-SCOTCH.
    double unit = double(normal) / n;
    auto overload = [&](Load x) {
      double e = std::max(0., double(x.v - cap) * parts / sum.v);
      return e * (.65 + e);
    };
    double priority = trial % 3 == 0 ? .22 : trial % 3 == 1 ? .68 : 1.55;
    for (int step = 0; step < 85; ++step) {
      double t = double(step) / 85, T = unit * (trial % 2 ? .18 : .55) * std::exp(-4.9 * t);
      double lambda = double(normal) * (.5 + 6 * t * t + 100 * std::pow(t, 12));
      for (int it = 0; it < (n < 150 ? 22 : 9) * n; ++it) {
        int u = gen() % n, r = p[u], d = gen() % parts;
        auto &adj = neighbours[u];
        if (!adj.empty() && gen() % 5)
          d = p[adj[gen() % adj.size()]];
        if (d == r)
          continue;
        int v = -1;
        if (gen() % 100 < (n < 150 ? 66 : 34)) {
          if (!adj.empty() && gen() % 2) {
            int j = adj[gen() % adj.size()];
            if (p[j] == d)
              v = j;
          } else
            for (int k = 0; k < 45; ++k) {
              int j = gen() % n;
              if (p[j] == d) {
                v = j;
                break;
              }
            }
        }
        Load x = a[r], y = a[d];
        x.add(mesh, u, -1);
        y.add(mesh, u, 1);
        if (v >= 0) {
          x.add(mesh, v, 1);
          y.add(mesh, v, -1);
        }
        if (x.v == 0)
          continue;
        double cost = lambda * (overload(x) + overload(y) - overload(a[r]) - overload(a[d])) +
                      priority * normal * (loss(x) + loss(y) - loss(a[r]) - loss(a[d]));
        double limit = -T * std::log((gen() + 1.) / 4294967297.);
        Count delta = move(p, u, d);
        if (v >= 0)
          delta += move(p, v, r);
        if (cost + delta < limit) {
          a[r] = x;
          a[d] = y;
          h += delta;
          consider(p, a, h);
        } else {
          p[u] = r;
          if (v >= 0)
            p[v] = d;
        }
      }
    }
    require(h == halo(p), "inconsistent incremental halo");
  }
  // Select a global incumbent after each round, including idle workers.
  void share(World w) {
    struct {
      double value;
      int rank;
    } local{objective, w.rank}, win{};
    MPI_Allreduce(&local, &win, 1, MPI_DOUBLE_INT, MPI_MINLOC, MPI_COMM_WORLD);
    if (!std::isfinite(win.value))
      return;
    objective = win.value;
    best.resize(n);
    MPI_Bcast(best.data(), n, MPI_INT, win.rank, MPI_COMM_WORLD);
  }
};

Groups greedy(const Mesh &m, int parts) {
  Groups order(m.volume.size()), p(order.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
                   [&](int i, int j) { return m.volume[i] > m.volume[j]; });
  vector<Count> a(parts);
  for (int i : order) {
    auto j = std::min_element(a.begin(), a.end());
    p[i] = int(j - a.begin());
    *j += m.volume[i];
  }
  return p;
}

void generate(World w, int argc, char **argv) {
  require(argc >= 4 && argc <= 7,
          "usage: emi-partition MESH_STEM OUTPUT.part PARTS [TRIALS [MAX_TETS [HALO_BOUND]]]");
  const string stem = argv[1], out = argv[2];
  auto number = [](const char *arg) {
    string text = arg;
    size_t len;
    Count v = std::stoll(text, &len);
    require(len == text.size() && v > 0, "invalid positive integer: " + text);
    return v;
  };
  int parts = narrow(number(argv[3])), trials = argc > 4 ? narrow(number(argv[4])) : 8;
  require(parts > 0 && trials > 0, "positive parts and trials required");
  if (w.rank == 0)
    require(!std::filesystem::exists(out), "output already exists: " + out);
  MPI_Barrier(MPI_COMM_WORLD);
  double start = MPI_Wtime();
  Mesh mesh = buildMesh(stem, w);
  int n = narrow(mesh.volume.size());
  require(n >= parts && n >= w.size, "more parts or workers than tag groups");
  double parsed = MPI_Wtime();
  string method;
  Groups initial = seed(mesh, w, parts, method);
  Nets nets = compactNets(mesh, w);
  double seeded = MPI_Wtime();
  Groups fallback = greedy(mesh, parts);
  Search search(mesh, nets, parts, 0);
  auto peak = [](const vector<Load> &a) {
    Count result = 0;
    for (auto x : a)
      result = std::max(result, x.v);
    return result;
  };
  search.cap = argc > 5 ? number(argv[5])
                        : std::max(peak(search.loads(fallback)),
                                   Count(std::ceil(1.05 * search.sum.v / parts)));
  require(search.cap >= *std::max_element(mesh.volume.begin(), mesh.volume.end()) &&
              search.cap >= (search.sum.v - 1) / parts + 1,
          "infeasible load cap");
  if (argc == 7) {
    search.haloBound = number(argv[6]);
    require(search.haloBound > 0, "invalid halo bound");
  }
  search.normal = search.haloBound ? search.haloBound : std::max<Count>(1, search.halo(initial));
  search.consider(fallback, search.loads(fallback), search.halo(fallback));
  search.consider(initial, search.loads(initial), search.halo(initial));
  for (Count round = 0; round < trials; round += w.size) {
    Count trial = round + w.rank;
    if (trial < trials) {
      const auto &p = round > 0 && !search.best.empty() && w.rank % 2 == 0 ? search.best
                      : trial % 4 == 1                                     ? fallback
                                                                           : initial;
      search.refine(p, trial);
    }
    search.share(w);
    if (parts == 1 || n == parts)
      break;
  }
  require(!search.best.empty(), "no feasible map found, try more trials or relax the constraints");
  auto a = search.loads(search.best);
  auto h = search.halo(search.best);
  require(peak(a) <= search.cap && std::all_of(a.begin(), a.end(), [](Load x) { return x.v > 0; }),
          "invalid final loads");
  if (w.rank != 0)
    return;
  // Exclusive create protects existing study maps, including concurrent jobs.
  FILE *fp = std::fopen(out.c_str(), "wx");
  require(fp != nullptr, "cannot create " + out);
  bool good = std::fprintf(fp, "%zu\n", mesh.tagGroup.size() * 2) > 0;
  for (auto [tag, g] : mesh.tagGroup)
    good &= std::fprintf(fp, "%d\n%d\n", tag, search.best[g]) > 0;
  good &= std::fclose(fp) == 0;
  if (!good) {
    std::remove(out.c_str());
    throw std::runtime_error("failed to write " + out);
  }
  std::cout << std::setprecision(9) << "workers=" << w.size << " parts=" << parts << " groups=" << n
            << " seed=" << method << " tetrahedra=" << search.sum.v << " sides=" << search.sum.f
            << " nets=" << nets.size() << " inside=" << search.sum.c << " max_sides="
            << std::max_element(a.begin(), a.end(), [](auto x, auto y) { return x.f < y.f; })->f
            << " seed_halo=" << search.halo(initial) << " halo=" << h
            << " seed_peak=" << peak(search.loads(initial)) << " max_tets=" << peak(a)
            << " cap=" << search.cap << " mesh_s=" << parsed - start
            << " seed_s=" << seeded - parsed << " search_s=" << MPI_Wtime() - seeded
            << " total_s=" << MPI_Wtime() - start << std::endl;
}
} // namespace emi
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  emi::World w;
  MPI_Comm_rank(MPI_COMM_WORLD, &w.rank);
  MPI_Comm_size(MPI_COMM_WORLD, &w.size);
  try {
    emi::generate(w, argc, argv);
  } catch (const std::exception &e) {
    std::cerr << "rank " << w.rank << ": " << e.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
    return 1;
  }
  MPI_Finalize();
  return 0;
}
