// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../mesh.hpp"
#include <cmath>
#include <sstream>

namespace emi {
struct Weight {
  Count vertices = 0, edges = 0, active = 0; // activity in millionths
  Weight &operator+=(Weight b) {
    vertices += b.vertices;
    edges += b.edges;
    active += b.active;
    return *this;
  }
  Count equivalent() const { return vertices * 1000000 + active; }
};
using Shard = std::map<Groups, Weight>;
inline int fraction(double x) {
  require(std::isfinite(x) && x >= 0 && x <= 1, "activity must be between zero and one");
  return int(std::llround(x * 1000000));
}
inline unsigned owner(int a, int b, World w) {
  return ((unsigned(a) * 2654435761u) ^ (unsigned(b) * 2246822519u)) % unsigned(w.size);
}

// Edges and their group memberships have a single owner even if the endpoints
// are on multiple file shards. An optional sparse activity file overrides the prior.
inline void addEdges(Shard &shard, const string &stem, const Mesh &m, World w, int prior,
                     const string &profile) {
  using Edge = std::array<int, 3>;
  vector<Edge> edges;
  edges.reserve(6 * estimateSlice(stem, w));
  std::ifstream bath(stem + ".extra");
  int n, tag;
  require(bool(bath >> n), "missing .extra");
  std::map<int, int> extra;
  while (n-- > 0) {
    bath >> tag;
    extra[tag] = m.tagGroup.at(tag);
  }
  elements(stem + ".elem", w, [&](std::array<int, 4> v, int t) {
    auto it = extra.find(t);
    if (it == extra.end())
      return;
    std::sort(v.begin(), v.end());
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++)
        edges.push_back({v[i], v[j], it->second});
  });
  std::sort(edges.begin(), edges.end());
  edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
  vector<vector<Edge>> bins(w.size);
  for (auto x : edges)
    bins[owner(x[0], x[1], w)].push_back(x);
  vector<Edge>().swap(edges);
  if (!profile.empty()) {
    // Each line contains endpoints (zero based) and the observed active fraction.
    // Read only the local slice and route observations to the edge owner.
    lines(profile, w, false, [&](const string &line) {
      std::istringstream input(line);
      int a, b;
      double x;
      string trailing;
      require(bool(input >> a >> b >> x) && a >= 0 && b >= 0 && a != b && !(input >> trailing),
              "bad edge activity row");
      if (a > b)
        std::swap(a, b);
      bins[owner(a, b, w)].push_back({a, b, ~fraction(x)});
    });
  }
  edges = exchange(bins);
  std::sort(edges.begin(), edges.end());
  Groups ids;
  for (size_t i = 0; i < edges.size();) {
    int activity = prior;
    bool seen = false;
    ids.clear();
    size_t end = i;
    while (end < edges.size() && edges[end][0] == edges[i][0] && edges[end][1] == edges[i][1]) {
      int g = edges[end++][2];
      if (g < 0) {
        require(!seen, "duplicate activity");
        activity = ~g;
        seen = true;
      } else if (ids.empty() || ids.back() != g)
        ids.push_back(g);
    }
    if (ids.empty())
      throw std::runtime_error("activity refers to a non-bath edge");
    if (ids.size() > 1)
      shard[ids] += Weight{0, 1, activity};
    i = end;
  }
}

// Merge equal compressed nets at one hash owner. Never broadcast the incidence lists.
inline Shard redistribute(const Shard &input, World w) {
  using Word = std::array<int, 1>;
  vector<vector<Word>> bins(w.size);
  for (auto &[ids, c] : input) {
    unsigned h = 0;
    for (int g : ids)
      h = h * 16777619u + unsigned(g) + 1;
    auto &b = bins[h % w.size];
    b.push_back({narrow(ids.size())});
    for (Count x : {c.vertices, c.edges, c.active}) {
      b.push_back({narrow(x >> 30)});
      b.push_back({int(x & ((1LL << 30) - 1))});
    }
    for (int i : ids)
      b.push_back({i});
  }
  auto received = exchange(bins);
  Shard result;
  size_t pos = 0;
  auto next = [&]() { return received.at(pos++)[0]; };
  auto read = [&]() {
    Count hi = next();
    return (hi << 30) + next();
  };
  while (pos < received.size()) {
    Groups ids(next());
    Weight c{read(), read(), read()};
    for (int &g : ids)
      g = next();
    result[ids] += c;
  }
  return result;
}

inline Groups readMap(const string &path, const Mesh &m, int parts) {
  std::ifstream file(path);
  int count = 0, t, r;
  require(bool(file >> count) && count == 2 * narrow(m.tagGroup.size()),
          "bad map length in " + path);
  Groups result(m.volume.size(), -1);
  std::map<int, int> seen;
  for (int j = 0; j < count / 2; j++) {
    require(bool(file >> t >> r) && m.tagGroup.count(t) && seen.emplace(t, r).second && r >= 0 &&
                r < parts,
            "invalid map entry");
    int &v = result[m.tagGroup.at(t)];
    require(v < 0 || v == r, "split pair in map");
    v = r;
  }
  string excess;
  require(!(file >> excess), "trailing entry in map");
  return result;
}
struct Work {
  Count v = 0, f = 0, c = 0;
  Work &operator+=(Work b) {
    v += b.v;
    f += b.f;
    c += b.c;
    return *this;
  }
  Work operator-(Work b) const { return {v - b.v, f - b.f, c - b.c}; }
  Work operator+(Work b) const { return {v + b.v, f + b.f, c + b.c}; }
};
inline vector<Work> loads(const vector<Work> &weights, const Groups &p, int parts) {
  vector<Work> a(parts);
  for (size_t i = 0; i < p.size(); i++)
    a.at(p[i]) += weights[i];
  return a;
}
using Triple = std::array<double, 3>;
struct Model {
  int parts;
  Work total;
  Triple coeff{.57, .38, .05};
  Triple deviation(Work x) const {
    auto dev = [&](Count a, Count sum) { return sum ? double(a) * parts / sum - 1 : 0.; };
    return {dev(x.v, total.v), dev(x.f, total.f), dev(x.c, total.c)};
  }
  double loss(Work x) const {
    auto a = deviation(x);
    double load = std::max(0., std::inner_product(a.begin(), a.end(), coeff.begin(), 0.));
    return .60 * a[0] * a[0] + .13 * a[1] * a[1] + .025 * a[2] * a[2] + 3.6 * load * load +
           .55 * std::pow(std::max(0., a[1]), 2);
  }
  // Fit a nonnegative mixture of load deviations with a small ridge prior.
  // There are only two free coordinates. Search the simplex at 1% resolution.
  void calibrate(const vector<Work> &a, const string &csv) {
    std::ifstream in(csv);
    string row;
    require(bool(std::getline(in, row)) &&
                row.find("Stage Name,Event Name,Rank,Count,Time,Num Messages,Message Length,Num "
                         "Reductions,FLOP") == 0,
            "expected PETSc ascii_csv");
    vector<double> y(parts, -1);
    while (std::getline(in, row)) {
      if (row.rfind("Main Stage,summary,", 0) != 0)
        continue;
      std::istringstream input(row);
      string x;
      auto field = [&]() {
        require(bool(std::getline(input, x, ',')), "short PETSc row");
        return x;
      };
      field();
      field();
      int rank = std::stoi(field());
      for (int j = 3; j < 8; j++)
        field();
      double work = std::stod(field());
      require(rank >= 0 && rank < parts && y[rank] < 0 && std::isfinite(work) && work >= 0,
              "invalid PETSc sample");
      y[rank] = work;
    }
    double mean = std::accumulate(y.begin(), y.end(), 0.) / parts;
    require(parts >= 3 && *std::min_element(y.begin(), y.end()) >= 0 && mean > 0,
            "need PETSc FLOP counts on every rank");
    double best = std::numeric_limits<double>::infinity();
    Triple prior = coeff;
    for (int i = 0; i <= 100; i++)
      for (int j = 0; j <= 100 - i; j++) {
        Triple t{i * .01, j * .01, (100 - i - j) * .01};
        double err = 0;
        for (int r = 0; r < parts; r++) {
          auto x = deviation(a[r]);
          err += std::pow(std::inner_product(x.begin(), x.end(), t.begin(), 0.) - (y[r] / mean - 1),
                          2) /
                 parts;
        }
        for (int k = 0; k < 3; k++)
          err += .0001 * std::pow(t[k] - prior[k], 2);
        if (err < best) {
          best = err;
          coeff = t;
        }
      }
  }
};
} // namespace emi
