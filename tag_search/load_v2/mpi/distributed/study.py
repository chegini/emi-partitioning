# SPDX-License-Identifier: Apache-2.0
"""Run the standalone distributed search and validate against serial mesh statistics."""
import argparse
import csv
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
MPI = HERE.parent
SOURCE = MPI.parent.parent
MESHES = ["rizzo", "robin", "kermit", "gonzo", "animal", "rmtest"]


def check(mesh, output, data):
    def matches(key, number):
        if int(data[key]) != number:
            raise ValueError(f"{mesh} {key} {data[key]} expected {number}")

    source = SOURCE / mesh
    tags = dict(tuple(map(int, row.split())) for row in (source / "tags").read_text().splitlines())
    v = list(map(int, output.read_text().split()))
    owners = dict(zip(v[1::2], v[2::2]))
    if (v[0] != len(v)-1 or v[0] != 2*len(tags) or owners.keys() != tags.keys()
            or set(owners.values()) != set(range(10))):
        raise ValueError("invalid tag coverage")
    p = {}
    for tag, group in tags.items():
        if p.setdefault(group, owners[tag]) != owners[tag]:
            raise ValueError("split tag group")
    graph = (source / "graph").read_text().splitlines()
    n, total, edges = map(int, graph[0].split())
    matches("groups", n)
    matches("tetrahedra", total)
    loads = [0]*10
    for g, row in enumerate(graph[1:1+n]):
        loads[p[g]] += int(row.split()[0])
    matches("max_tets", max(loads))
    f = [list(map(int, row.split())) for row in (MPI.parent / (mesh+".surf")).read_text().splitlines()]
    matches("sides", sum(x[0] for x in f))
    matches("inside", sum(x[1] for x in f))
    halo = junctions = 0
    for row in graph[n+1:]:
        _, weight, *ids = map(int, row.split())
        k = len({p[i] for i in ids})
        halo += weight*(k-1)
        junctions += weight*(k >= 3)
    matches("halo", halo)
    matches("junctions", junctions)
    if data["mode"] == "p1":
        matches("nets", edges)
    for final, initial in [("score","seed_score"), ("max_tets","cap"),
                           ("expected","seed_expected"), ("node_after","node_before")]:
        if float(data[final]) > float(data[initial])+1e-8:
            raise ValueError(f"{mesh} failed {final} guard")
    if float(data["bddc"]) and junctions > int(data["seed_junctions"]):
        raise ValueError("crosspoints increased")


def run(base, dest):
    dest.mkdir(parents=True, exist_ok=False)
    nodes = dest/"nodes.txt"
    nodes.write_text("0 0 0 0 0 1 1 1 1 1\n")
    with (dest/"generation.csv").open("x", newline="") as stream:
        writer = None
        for mesh in MESHES:
            name = (SOURCE/mesh/"name").read_text().strip()
            stem = base/mesh/name
            # Estimate an edge prior from post-step samples of an earlier AA run.
            pilot_dir = base.parent/"tag_search"/"load_v2"/mesh
            pilot = pilot_dir/"log_aamf_v2.log"
            samples = re.findall(r"t=([.0-9]+) ms active_edges=(\d+)/(\d+)",pilot.read_text())
            fractions = [int(a)/int(b) for t,a,b in samples if float(t)>0]
            prior = str(sum(fractions)/len(fractions))
            modes = [("p1", ["--nodes", "auto"]),
                     ("adaptive", ["--edge-weight", prior, "--pilot", pilot_dir/(name+".part"),
                                   pilot_dir/"log_aamf_v2.csv", "--nodes", "auto"])]
            if mesh in ("rizzo","kermit"):
                modes.append(("placement", ["--edge-weight", "1", "--nodes", nodes, "--bddc", "1"]))
                modes.append(("refine", ["--initial", MPI/"study-results"/(name+".part"),
                                         "--edge-weight", "1", "--bddc", "1"]))
            for mode, flags in modes:
                folder = dest/mode
                folder.mkdir(exist_ok=True)
                output = folder/(name+".part")
                cmd = [os.environ.get("MPIEXEC", "mpiexec"), "-n", "10",
                       MPI/"emi-refine", stem, output, "10", *flags]
                result = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True)
                row = dict(mesh=mesh, mode=mode,
                           **dict(x.split("=") for x in result.stdout.splitlines()[-1].split()))
                check(mesh, output, row)
                if writer is None:
                    writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                stream.flush()
                print(mesh, mode, row["expected"], row["total_s"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--meshes", type=Path, help="generate using the local pt-scotch input tree")
    args = parser.parse_args()
    if args.meshes:
        run(args.meshes, args.directory)
    else:
        with (args.directory/"generation.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        expected = {(m,case) for m in MESHES for case in ["p1","adaptive"]}
        expected.update((m,case) for m in ("rizzo","kermit") for case in ["placement","refine"])
        if {(r["mesh"],r["mode"]) for r in rows} != expected or len(rows) != len(expected):
            raise ValueError("incomplete results")
        for row in rows:
            m = row["mesh"]
            stem = (SOURCE/m/"name").read_text().strip()
            check(m,args.directory/row["mode"]/(stem+".part"),row)
        print(f"Verified {len(rows)} partition maps")
