# SPDX-License-Identifier: Apache-2.0
"""Validate a matched PETSc screen and report both benefits and regressions."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import math
import sys
import itertools

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"paired"))
from select_maps import CASES, DATA, geometry, read, write


def pairs(mesh, path):
    groups = dict(tuple(map(int, x.split())) for x in (DATA/mesh/"tags").read_text().splitlines())
    v = list(map(int, path.read_text().split()))
    owner = {groups[t]:r for t,r in zip(v[1::2], v[2::2])}
    lines = (DATA/mesh/"graph").read_text().splitlines()
    peers = set()
    for line in lines[1+int(lines[0].split()[0]):]:
        touched = {owner[int(i)] for i in line.split()[2:]}
        peers.update(itertools.combinations(sorted(touched), 2))
    return len(peers)


def audit(folder, mesh, ranks, metrics):
    name = (DATA/mesh/"name").read_text().strip() + ".part"
    for line in (folder/(mesh+".txt")).read_text().splitlines():
        if not line.startswith(("parts=", "pair=", "stage=", "rank=")):
            continue
        values = dict(x.split("=") for x in line.split())
        if "parts" in values:
            size = {key:int(values[key]) for key in ("vertices", "edges")}
        elif "pair" in values:
            version = ["independent","hybrid"][int(values["pair"])]
        elif "stage" in values:
            final = int(values["stage"])
            label = version if final else ("seed" if version=="independent" else "ptscotch")
            q = {k:int(v) for k,v in values.items() if k not in ("stage","pairs")}
            if final:
                for k,v in q.items():
                    if v>initial[k]:
                        raise ValueError(f"{mesh} {label} guard failed for {k}")
            else:
                initial = q
            path = (HERE.parent/"paired"/label if label=="ptscotch" else folder/label)/name
            count = ""
            if final or label=="ptscotch":
                g = geometry(mesh,path)
                if (q["splits"] or q["peak_tets"]!=g["max_tets"] or q["halo"]!=g["halo"]
                        or q["peak_sides"]!=g["max_sides"]):
                    raise ValueError(f"{mesh} {label} inconsistent serial audit")
                count = pairs(mesh,path)
                if int(values.get("pairs",-1)) not in (-1,count):
                    raise ValueError("peer count mismatch")
            metrics.append(dict(mesh=mesh,version=label,**size,**q,rank_pairs=count))
        elif "rank" in values:
            ranks.append(dict(mesh=mesh,version=label,**values))
    for label in ("seed","ptscotch","hybrid","independent"):
        rows = [r for r in ranks if r["mesh"]==mesh and r["version"]==label]
        q, = [r for r in metrics if r["mesh"]==mesh and r["version"]==label]
        if {int(r["rank"]) for r in rows}!=set(range(10)):
            raise ValueError("rank coverage")
        for field,key in [("vertices","halo"), ("edges","edge_halo")]:
            if sum(int(r[field]) for r in rows)!=size[field]+q[key]:
                raise ValueError("inconsistent incidence count")


def compare(paths):
    runs = [row for path in paths for row in read(path)]
    groups = defaultdict(dict)
    for row in runs:
        group = groups[row["mesh"],row["case"],row["steps"],row["repeat"]]
        if row["version"] in group:
            raise ValueError("duplicate benchmark")
        group[row["version"]] = row
    deltas = []
    for (mesh,case,steps,repeat), group in groups.items():
        control = group["ptscotch"]
        for version in ("independent","hybrid"):
            info = dict(mesh=mesh,case=case,steps=steps,repeat=repeat,version=version)
            row = group.get(version)
            passed = row is not None
            if row:
                if row["revision"]!=control["revision"]:
                    raise ValueError("build mismatch")
                passed = max(float(row[k]) for k in ("max_vm_diff_mV","max_disc_diff_mV")) < 1e-3
                if row["active_max"] != control["active_max"]:
                    passed = False
            info["valid"] = passed
            for key in ("payload_MiB","messages","reductions","iterations","peak_MiB","seconds"):
                value = None
                if row:
                    value = 100*(float(row[key])/float(control[key])-1)
                    if not math.isfinite(value):
                        raise ValueError("invalid run")
                    if key in ("payload_MiB","messages") and value > 0:
                        passed = False
                info[key+"_pct"] = "" if value is None else round(value,5)
            info["passed"] = passed
            deltas.append(info)
    for row in deltas:
        same = [d for d in deltas if (d["mesh"],d["version"])==(row["mesh"],row["version"])]
        row["both_modes_passed"] = (all(d["passed"] for d in same)
                                    and {d["case"] for d in same}=={"p1","adaptive"})
    return runs,deltas


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("runs",type=Path,nargs="+")
    args = parser.parse_args()
    ranks,metrics = [],[]
    runs,deltas = compare(args.runs)
    for mesh in CASES:
        if any(r["mesh"]==mesh for r in runs):
            audit(args.maps,mesh,ranks,metrics)
    args.output.mkdir()
    for name,rows in [("rank_counts",ranks),("maps",metrics),("runs",runs),("comparison",deltas)]:
        write(args.output/(name+".csv"),rows)


if __name__=="__main__":
    main()
