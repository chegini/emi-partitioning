# SPDX-License-Identifier: Apache-2.0
"""Fit peak rank RSS and relative Krylov iterations on earlier PETSc runs."""
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
TRAIN = HERE.parent / "results"
MODES = ("p1","adaptive")
FEATURES = ("p1", "p2", "nnz", "tets", "sides", "shared", "halo", "pairs")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def features(ranks, total):
    rows = np.array([[int(r[k]) for k in ("vertices","edges","nnz","tets","sides","shared_v")]
                     for r in ranks])
    if len(rows) != 10 or not np.array_equal(rows[:,2],rows[:,0]+2*rows[:,1]):
        raise ValueError("invalid volume row counts")
    rows[:,1] += rows[:,0]
    return np.r_[rows.max(axis=0), int(total["halo"]), int(total["rank_pairs"])].astype(float)


def history():
    ranks = read(TRAIN/"rank_counts.csv")
    runs = read(TRAIN/"runs.csv")
    maps = read(TRAIN/"maps.csv")
    inputs = {}
    for q in maps:
        mesh,version = q["mesh"],q["version"]
        if version != "seed":
            inputs[mesh,version] = features([r for r in ranks if
                                            (r["mesh"],r["version"])==(mesh,version)], q)
    out = {}
    for r in runs:
        k = r["mesh"], r["version"], r["case"]
        if r["voltage_ok"] != "True" or k in out:
            raise ValueError("calibration requires unique validated solves")
        out[k] = (inputs[k[:2]],float(r["peak_MiB"]),int(r["iterations"]))
    return out


def fit(rows, excluded, mode):
    train = [(k,x) for k,x in rows.items() if k[0]!=excluded and k[2]==mode]
    # One row per distinct load profile. Solve for nonnegative memory
    # coefficients by projected gradient on relative residuals with ridge.
    unique = {}
    for k,(x,y,_) in train:
        unique.setdefault(tuple(x),[]).append(y)
    X = np.array(list(unique))
    y = np.array([np.median(v) for v in unique.values()])
    X = np.column_stack((np.ones(len(X)),X[:,:6]))
    scale = np.mean(X,axis=0)
    A = X/scale/(y/y.mean())[:,None]
    H = A.T@A + 0.1*np.eye(A.shape[1])
    target = A.sum(axis=0)
    step = 1/np.linalg.eigvalsh(H)[-1]
    coef = np.zeros(A.shape[1])
    for _ in range(12000):
        new = np.maximum(0, coef-step*(H@coef-target))
        if np.max(abs(new-coef)) < 1.e-12:
            break
        coef = new
    memory = coef*y.mean()/scale
    # Differences are within the same solver, stimulus, step count and mesh.
    # Temperature, rank ordering and AMG introduce variance. Shrink heavily.
    D,ratio = [],[]
    for (m,v,c),(x,_,its) in train:
        ref,_,n = rows[m,"ptscotch",c]
        if v!="ptscotch" and not np.array_equal(x,ref):
            D.append(x/ref-1.)
            ratio.append(its/n-1.)
    D = np.array(D)
    it = np.linalg.solve(D.T@D + .12*np.eye(len(FEATURES)), D.T@np.array(ratio))
    if not np.all(np.isfinite(np.r_[memory,it])) or memory.sum()<=0:
        raise ValueError("invalid calibration")
    return memory,it


def main():
    rows = history()
    out = HERE/"models"
    out.mkdir(exist_ok=True)
    records = []
    for mesh in sorted({k[0] for k in rows}):
        with (out/(mesh+".txt")).open("w") as stream:
            for mode in MODES:
                mem,it = fit(rows,mesh,mode)
                print(*map(float,mem),file=stream)
                print(*map(float,it),file=stream)
                ref,_,n = rows[mesh,"ptscotch",mode]
                for v in ("ptscotch","hybrid","independent"):
                    x,rss,actual = rows[mesh,v,mode]
                    pred = mem @ np.r_[1,x[:6]]
                    est = n*(1+np.clip(it@(x/ref-1),-.10,.10))
                    records.append(dict(mesh=mesh,mode=mode,version=v,actual_MiB=rss,
                                        predicted_MiB=round(pred,3),iterations=actual,
                                        relative_prediction=round(est/n,6),
                                        relative_observation=round(actual/n,6)))
    with (out/"holdout.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__=="__main__":
    main()
