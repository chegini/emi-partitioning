// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <mpi.h>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace emi {
using std::string;
using std::vector;
using Count = int64_t;
using Groups = vector<int>;
using Nets = std::map<Groups, Count>;
struct World {
  int rank, size;
};

inline void require(bool ok, const string &what) {
  if (!ok)
    throw std::runtime_error(what);
}
inline int narrow(size_t n) {
  require(n <= size_t(std::numeric_limits<int>::max()), "MPI count exceeds INT_MAX");
  return int(n);
}

// Exchange fixed-width integer records. Keep only the owner's records after the exchange.
template <size_t N> vector<std::array<int, N>> exchange(vector<vector<std::array<int, N>>> &bins) {
  using Row = std::array<int, N>;
  static_assert(sizeof(Row) == N * sizeof(int));
  const int size = narrow(bins.size());
  vector<int> sc(size), sd(size), rc(size), rd(size);
  vector<Row> send;
  size_t count = 0;
  for (int i = 0; i < size; ++i) {
    sc[i] = narrow(bins[i].size());
    sd[i] = narrow(count);
    count += bins[i].size();
  }
  narrow(count);
  send.reserve(count);
  for (auto &b : bins) {
    send.insert(send.end(), b.begin(), b.end());
    vector<Row>().swap(b);
  }
  MPI_Alltoall(sc.data(), 1, MPI_INT, rc.data(), 1, MPI_INT, MPI_COMM_WORLD);
  count = 0;
  for (int i = 0; i < size; ++i) {
    rd[i] = narrow(count);
    count += rc[i];
  }
  narrow(count);
  vector<Row> recv(count);
  MPI_Datatype type;
  MPI_Type_contiguous(int(N), MPI_INT, &type);
  MPI_Type_commit(&type);
  MPI_Alltoallv(send.data(), sc.data(), sd.data(), type, recv.data(), rc.data(), rd.data(), type,
                MPI_COMM_WORLD);
  MPI_Type_free(&type);
  return recv;
}

struct Features {
  vector<Count> privateVertices;
  std::map<std::array<int, 2>, Count> bathFaces, membraneFaces, discFaces;
};
struct Mesh {
  std::map<int, int> tagGroup;
  vector<Count> volume, interfaces, inside;
  Nets local;
};
using Face = std::array<int, 4>; // sorted vertices, then signed compartment
using Pin = std::array<int, 2>;  // bath vertex, group
inline int groupOf(int signedId) { return signedId < 0 ? ~signedId : signedId; }

// Read disjoint byte ranges on a shared filesystem. A line belongs to the
// rank that owns its first byte, even if the line ends on the next rank.
template <class Callback> Count lines(const string &path, World w, bool header, Callback consume) {
  std::ifstream in(path, std::ios::binary);
  Count expected = 0;
  if (header) {
    require(bool(in >> expected) && expected > 0, "invalid .elem count in " + path);
    in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
  }
  const Count first = in.tellg();
  in.seekg(0, std::ios::end);
  const Count last = in.tellg();
  require(first >= 0 && last > first, "empty .elem file");
  auto cut = [&](int i) {
    return first + (last - first) / w.size * i + ((last - first) % w.size) * i / w.size;
  };
  Count begin = cut(w.rank), end = cut(w.rank + 1);
  if (begin > first) {
    in.seekg(begin - 1);
    in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    begin = in.tellg();
  } else
    in.seekg(first);
  string line;
  while (begin >= 0 && begin < end && std::getline(in, line)) {
    begin += Count(line.size()) + 1;
    std::string_view text(line);
    auto skip = [&] { text.remove_prefix(std::min(text.size(), text.find_first_not_of(" \t\r"))); };
    skip();
    if (text.empty())
      continue;
    consume(line);
  }
  require(!in.bad(), "mesh read failed");
  return expected;
}

template <class Callback> Count elements(const string &path, World w, Callback consume) {
  return lines(path, w, true, [&](const string &line) {
    std::string_view text(line);
    auto skip = [&] { text.remove_prefix(std::min(text.size(), text.find_first_not_of(" \t\r"))); };
    skip();
    if (text.substr(0, 2) != "Tt")
      throw std::runtime_error("expected Tt tetrahedra");
    text.remove_prefix(2);
    auto number = [&] {
      skip();
      int x = 0;
      auto r = std::from_chars(text.data(), text.data() + text.size(), x);
      if (r.ec != std::errc() || x < 0)
        throw std::runtime_error("bad .elem integer");
      text.remove_prefix(r.ptr - text.data());
      return x;
    };
    std::array<int, 4> v{number(), number(), number(), number()};
    int tag = number();
    skip();
    if (!text.empty())
      throw std::runtime_error("extra .elem column");
    consume(v, tag);
  });
}

// Byte slices have slightly different element counts. Allow 12.5% headroom
// to avoid growing large temporary buffers while parsing a typical slice.
inline size_t estimateSlice(const string &stem, World w) {
  std::ifstream in(stem + ".elem");
  Count n = 0;
  require(bool(in >> n) && n > 0, "missing or invalid .elem header");
  in.seekg(0, std::ios::end);
  require(n <= Count(in.tellg()) / 10, "impossible .elem count");
  const size_t local = 1 + (n - 1) / w.size;
  return local + local / 8;
}

inline Mesh buildMesh(const string &stem, World w, bool preallocate = false,
                      Features *features = nullptr) {
  Mesh mesh;
  std::map<int, bool> intra;
  std::map<int, int> pairs;
  for (bool cell : {false, true}) {
    string path = stem + (cell ? ".intra" : ".extra");
    std::ifstream in(path);
    int n = 0, t;
    require(bool(in >> n) && n > 0, "missing or invalid " + path);
    for (int j = 0; j < n; ++j) {
      require(bool(in >> t) && t >= 0 && intra.emplace(t, cell).second,
              "invalid or repeated tag in " + path);
      pairs[t / 2] = 0;
    }
    string unused;
    require(!(in >> unused), "wrong tag count in " + path);
  }
  int groups = 0;
  for (auto &p : pairs)
    p.second = groups++;
  for (auto [tag, cell] : intra)
    mesh.tagGroup[tag] = pairs.at(tag / 2);
  if (features)
    features->privateVertices.resize(groups);
  mesh.volume.resize(groups);
  mesh.interfaces.resize(groups);
  mesh.inside.resize(groups);
  int points = 0;
  std::ifstream pts(stem + ".pts");
  require(bool(pts >> points) && points >= 4, "invalid .pts header");
  vector<Face> faces;
  vector<Pin> pins;
  if (preallocate) {
    const auto local = estimateSlice(stem, w);
    faces.reserve(4 * local);
    pins.reserve(4 * local);
  }
  std::map<int, Count> counts;
  auto expected = elements(stem + ".elem", w, [&](std::array<int, 4> v, int tag) {
    const int g = mesh.tagGroup.at(tag);
    const bool cell = intra.at(tag);
    ++counts[tag];
    ++mesh.volume[g];
    mesh.inside[g] += cell;
    std::sort(v.begin(), v.end());
    if (v.back() >= points || std::adjacent_find(v.begin(), v.end()) != v.end())
      throw std::runtime_error("bad tetrahedron indices");
    if (!cell || features)
      for (int x : v)
        pins.push_back({x, cell ? ~g : g});
    for (int k = 0; k < 4; ++k)
      faces.push_back({v[k == 0], v[1 + (k <= 1)], v[2 + (k <= 2)], cell ? g : ~g});
  });
  vector<Count> byTag;
  for (auto [tag, cell] : intra)
    byTag.push_back(counts[tag]);
  auto sum = [](vector<Count> &v) {
    MPI_Allreduce(MPI_IN_PLACE, v.data(), narrow(v.size()), MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  };
  sum(byTag);
  sum(mesh.volume);
  sum(mesh.inside);
  require(*std::min_element(byTag.begin(), byTag.end()) > 0, "declared tag has no tetrahedra");
  require(std::accumulate(mesh.volume.begin(), mesh.volume.end(), Count(0)) == expected,
          "wrong .elem count");

  // Cancel local interior faces before routing unmatched faces to a unique owner.
  auto scan = [&](auto unmatched) {
    std::sort(faces.begin(), faces.end());
    for (size_t i = 0; i < faces.size();) {
      const auto &f = faces[i];
      size_t j = i + 1;
      while (j < faces.size() && std::equal(f.begin(), f.begin() + 3, faces[j].begin()))
        ++j;
      if (j == i + 1)
        unmatched(f);
      else {
        if (j != i + 2)
          throw std::runtime_error("non-manifold mesh face");
        const int a = f[3], b = faces[i + 1][3];
        if (features && a != b && a < 0 && b < 0)
          ++features->bathFaces[{std::min(~a, ~b), std::max(~a, ~b)}];
        if (a != b && (a >= 0 || b >= 0)) {
          if (features && (a < 0) != (b < 0) && groupOf(a) != groupOf(b))
            ++features->membraneFaces[{a >= 0 ? a : b, a < 0 ? ~a : ~b}];
          if (features && a >= 0 && b >= 0)
            ++features->discFaces[{std::min(a,b),std::max(a,b)}];
          ++mesh.interfaces[groupOf(a)];
          ++mesh.interfaces[groupOf(b)];
        }
      }
      i = j;
    }
  };
  vector<vector<Face>> borders(w.size);
  scan([&](Face f) {
    uint32_t hash =
        uint32_t(f[0]) * 73856093u ^ uint32_t(f[1]) * 19349663u ^ uint32_t(f[2]) * 83492791u;
    borders[hash % w.size].push_back(f);
  });
  vector<Face>().swap(faces);
  faces = exchange(borders);
  scan([](Face) {}); // exterior wall has no second side
  vector<Face>().swap(faces);
  sum(mesh.interfaces);

  // Shared bath vertices can touch more than two tag groups.
  std::sort(pins.begin(), pins.end());
  pins.erase(std::unique(pins.begin(), pins.end()), pins.end());
  vector<vector<Pin>> owners(w.size);
  for (auto p : pins)
    owners[p[0] % w.size].push_back(p);
  vector<Pin>().swap(pins);
  pins = exchange(owners);
  std::sort(pins.begin(), pins.end());
  for (size_t i = 0; i < pins.size();) {
    Groups ids;
    size_t j = i;
    while (j < pins.size() && pins[j][0] == pins[i][0]) {
      const int g = pins[j][1];
      if (g < 0) {
        if (j == i || pins[j - 1][1] != g)
          ++features->privateVertices[~g];
      } else if (ids.empty() || ids.back() != g)
        ids.push_back(g);
      ++j;
    }
    if (ids.size() > 1)
      ++mesh.local[ids];
    else if (features && !ids.empty())
      ++features->privateVertices[ids[0]];
    i = j;
  }
  return mesh;
}
} // namespace emi
