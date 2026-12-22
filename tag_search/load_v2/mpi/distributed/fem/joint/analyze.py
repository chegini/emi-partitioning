# SPDX-License-Identifier: Apache-2.0
"""Summarize paired launches, giving each mesh/solver one vote."""
from pathlib import Path
import argparse
import csv
from collections import defaultdict
import math
from statistics import median
import numpy as np
from calibrate import HERE, MODES, TRAIN, read
from choose import CASES, stages, assess

METRICS = ("payload_MiB","messages","reductions","iterations","peak_MiB","seconds")


def save(path, records):
    with path.open("x", newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def paired(data):
    groups=defaultdict(dict)
    for r in data:
        k=r["mesh"],r["case"],int(r["repeat"])
        if r["version"] in groups[k]:
            raise ValueError(f"duplicate {k}")
        groups[k][r["version"]]=r
    out=[]
    for (mesh,case,i),pair in sorted(groups.items()):
        if set(pair)!={"joint","ptscotch"}:
            raise ValueError(f"missing partner {mesh} {case} {i}")
        q,pt=pair["joint"],pair["ptscotch"]
        if any(q[k]!=pt[k] for k in ("revision","active_max","steps")):
            raise ValueError(f"inconsistent launch {mesh} {case}")
        for r in pair.values():
            if (r["voltage_ok"]!="True" or
                not all(0<=float(r[k])<.001 for k in ("max_vm_diff_mV","max_disc_diff_mV"))):
                raise ValueError(f"voltage guard failed for {mesh} {case}")
        if {int(r["order"]) for r in pair.values()}!={1,2}:
            raise ValueError("invalid run order")
        record=dict(mesh=mesh,case=case,repeat=i,steps=q["steps"],first=min(pair,key=lambda v:pair[v]["order"]))
        for key in METRICS:
            a,b=float(q[key]),float(pt[key])
            if not (math.isfinite(a+b) and min(a,b)>0):
                raise ValueError(f"bad {key}")
            record[key]=100*(a/b-1)
        out.append(record)
    return out


def summarize(pairs):
    out=[]
    for mesh in CASES:
        for case in MODES:
            rows=[r for r in pairs if r["mesh"]==mesh and r["case"]==case]
            if not rows:
                continue
            r=dict(mesh=mesh,case=case,n=len(rows),steps=rows[0]["steps"])
            if len({x["steps"] for x in rows})!=1:
                raise ValueError("mixed durations")
            for key in METRICS:
                v=[x[key] for x in rows]
                r[key+"_pct"]=round(median(v),6)
                if key in ("seconds","peak_MiB"):
                    r[key+"_low"]=round(min(v),6)
                    r[key+"_high"]=round(max(v),6)
                    r[key+"_wins"]=sum(x<0 for x in v)
            r["traffic_ok"]=all(x["messages"]<=0 and x["payload_MiB"]<=0 for x in rows)
            out.append(r)
    return out


def predictions(runs):
    # A previous PT-SCOTCH measurement is optional for estimating the
    # machine-specific scale. It never participates in choosing a map.
    history={(r["mesh"],r["case"]):r for r in read(TRAIN/"runs.csv") if r["version"]=="ptscotch"}
    selected={r["mesh"]:r["version"] for r in read(HERE/"chosen/selection.csv") if r["selected"]=="True"}
    out=[]
    for (mesh,case),old in sorted(history.items()):
        candidate=[r for r in runs if (r["mesh"],r["case"],r["version"])==(mesh,case,"joint")]
        if not candidate:
            continue
        if any((r["steps"],r["revision"])!=(old["steps"],old["revision"]) for r in candidate):
            raise ValueError("incompatible calibration baseline")
        folder="maps" if selected[mesh]=="joint" else "peers"
        _,q,pt,_=stages(HERE/folder/(mesh+".txt"))
        model=[np.fromstring(line,sep=" ") for line in
               (HERE/"models"/(mesh+".txt")).read_text().splitlines()]
        reference=assess(pt,pt,model)
        result=assess(q,pt,model)
        absolute=result[case+"_MiB"]
        anchored=absolute/reference[case+"_MiB"]*float(old["peak_MiB"])
        actual=median(float(r["peak_MiB"]) for r in candidate)
        its=median(float(r["iterations"]) for r in candidate)
        predicted_its=float(old["iterations"])*result[case+"_iteration_ratio"]
        out.append(dict(mesh=mesh,case=case,measured_MiB=actual,
                        predicted_MiB=round(absolute,3),scaled_MiB=round(anchored,3),
                        previous_control_MiB=old["peak_MiB"],
                        structural_ratio_MiB=round(float(old["peak_MiB"])*int(q["peak_bytes"])/int(pt["peak_bytes"]),3),
                        measured_iterations=its,predicted_iterations=round(predicted_its,3),
                        previous_control_iterations=old["iterations"]))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",nargs="+",type=Path)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    runs=[r for path in args.inputs for r in read(path)]
    pairs=paired(runs)
    summary=summarize(pairs)
    for r in summary:
        print(r["mesh"],r["case"],r["n"],*(round(r[k+"_pct"],2) for k in METRICS))
    for mode in (*MODES,"both"):
        subset=[r for r in summary if mode=="both" or r["case"]==mode]
        if subset:
            print(mode,*(round(median(r[k+"_pct"] for r in subset),3) for k in METRICS))
    if args.out:
        if len(summary)!=len(CASES)*len(MODES) or any(r["n"]<2 for r in summary):
            raise ValueError("incomplete campaign")
        for r in summary:
            if len({p["first"] for p in pairs if p["mesh"]==r["mesh"] and p["case"]==r["case"]})!=2:
                raise ValueError("no run-order reversal")
        estimates=predictions(runs)
        args.out.mkdir()
        for name,data in (("runs",runs),("pairs",pairs),("comparison",summary),("predictions",estimates)):
            save(args.out/(name+".csv"),data)


if __name__=="__main__":
    main()
