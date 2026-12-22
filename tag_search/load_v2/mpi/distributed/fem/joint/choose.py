# SPDX-License-Identifier: Apache-2.0
"""Freeze one independent map per mesh before looking at validation runs."""
import argparse
import shutil
import sys
from pathlib import Path
import numpy as np
from calibrate import HERE, features

sys.path.insert(0,str(HERE.parents[1]/"paired"))
from select_maps import CASES, DATA, geometry, write


def stages(path):
    out=[]
    for line in path.read_text().splitlines():
        if line.startswith("stage="):
            q=dict(item.split("=") for item in line.split())
            rows=[]
            out.append((q,rows))
        if line.startswith("rank="):
            rows.append(dict(item.split("=") for item in line.split()))
    for q,rows in out:
        q["rank_pairs"]=q["pairs"]
        q["features"]=features(rows,q)
    return [q for q,rows in out]


def assess(q,ref,model):
    x,b=q["features"],ref["features"]
    ratios=x/np.maximum(b,1)
    comm = sum(w*int(q[k])/max(int(ref[k]),1) for w,k in
               zip((.4,.15,.3,.1,.05),("halo","edge_halo","pairs","peak_shared_v","peak_shared_e")))
    y={"cost":.35*comm}
    for i,mode in enumerate(("p1","adaptive")):
        m,it=model[2*i:2*i+2]
        rss=m@np.r_[1,x[:6]]
        its=1+np.clip(it@(ratios-1),-.10,.10)
        work=its*(.4*ratios[2]+.3*ratios[i]+.15*ratios[3]+.15*ratios[4])
        y["cost"]+=.125*rss/(m@np.r_[1,b[:6]])+.125*work+.075*its
        y[mode+"_MiB"]=rss
        y[mode+"_iteration_ratio"]=its
    return y


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("peers",type=Path)
    parser.add_argument("maps",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    dest=args.output/"joint"
    dest.mkdir(parents=True)
    records=[]
    for mesh in CASES:
        model=[np.fromstring(line,sep=" ") for line in
               (HERE/"models"/(mesh+".txt")).read_text().splitlines()]
        name=(DATA/mesh/"name").read_text().strip()+".part"
        a,b,pt,_=stages(args.maps/(mesh+".txt"))
        _,p,control,_=stages(args.peers/(mesh+".txt"))
        if not np.array_equal(pt["features"],control["features"]):
            raise ValueError("control mismatch")
        if np.any(b["features"]>a["features"]):
            raise ValueError("joint load guard failed")
        # Score on a common scale. Never substitute a logged solver result.
        candidates=[]
        for label,q,path in (("peer",p,args.peers/"independent"/name),
                             ("joint",b,args.maps/"joint"/name)):
            info=geometry(mesh,path)
            if info["halo"]!=int(q["halo"]) or int(q["splits"]) or info["max_tets"]!=int(q["peak_tets"]):
                raise ValueError("geometry audit failed")
            r=assess(q,p,model)
            candidates.append((r["cost"],label,path))
            records.append(dict(mesh=mesh,version=label,**r,
                                pairs=q["pairs"],halo=q["halo"],cut=q["membrane_cut"],
                                **dict(zip(("peak_P1","peak_P2","peak_NNZ"),q["features"][:3].astype(int)))))
        _,winner,src=min(candidates)
        for record in records[-2:]:
            record["selected"]=record["version"]==winner
        shutil.copyfile(src,dest/name)
        print(mesh,winner)
    write(args.output/"selection.csv",records)


if __name__=="__main__":
    main()
