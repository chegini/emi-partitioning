# SPDX-License-Identifier: Apache-2.0
"""Check newly generated ten-part maps against independent serial mesh summaries."""
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent.parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify(mesh, directory, stats):
    source = STUDY / mesh
    stem = (source / "name").read_text().strip()
    values = list(map(int, (directory / (stem + ".part")).read_text().split()))
    tags = dict(tuple(map(int, row.split())) for row in (source / "tags").read_text().splitlines())
    owners = dict(zip(values[1::2], values[2::2]))
    require(values[0] == len(values) - 1 == 2 * len(tags), "bad .part length")
    require(owners.keys() == tags.keys(), "wrong tag coverage")
    require(set(owners.values()) == set(range(10)), "invalid or empty rank")
    groups = {}
    for tag, group in tags.items():
        require(groups.setdefault(group, owners[tag]) == owners[tag], "split tag pair")

    graph = (source / "graph").read_text().splitlines()
    n, total, edges = map(int, graph[0].split())
    require(len(graph) == n + edges + 1 and set(groups) == set(range(n)), "graph mismatch")
    surface = [tuple(map(int, line.split())) for line in
               (HERE.parent / (mesh + ".surf")).read_text().splitlines()]
    require(len(surface) == n, "invalid interface counts")
    loads, sides, reference = [0] * 10, [0] * 10, [0] * 10
    for i, line in enumerate(graph[1:n + 1]):
        tets, rank = map(int, line.split())
        loads[groups[i]] += tets
        sides[groups[i]] += surface[i][0]
        reference[rank] += tets
    halo = 0
    for line in graph[n + 1:]:
        size, weight, *ids = map(int, line.split())
        require(size == len(ids), "invalid net")
        halo += weight * (len({groups[g] for g in ids}) - 1)
    require(min(loads) > 0 and sum(loads) == total, "invalid load counts")
    expected = dict(groups=n, tetrahedra=total, nets=edges, sides=sum(sides),
                    inside=sum(c for _, c in surface), max_sides=max(sides),
                    max_tets=max(loads), halo=halo, cap=max(reference), parts=10)
    for key, x in expected.items():
        require(int(stats[key]) == x, f"{mesh} {key}: MPI {stats[key]}, serial {x}")
    require(max(loads) <= max(reference), "load cap exceeded")
    if "halo_bound" in stats:
        require(halo < int(stats["halo_bound"]), "halo bound violated")
    print(f"{mesh}: {n} groups, {total:,} tetrahedra, {halo:,} extra copies, checks passed")


if __name__ == "__main__":
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results"
    with (directory / "generation.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == 6 and {r["mesh"] for r in rows} ==
            {"rizzo", "robin", "kermit", "gonzo", "animal", "rmtest"}, "expected six meshes")
    for row in rows:
        verify(row["mesh"], directory, row)
