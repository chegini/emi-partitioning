# SPDX-License-Identifier: Apache-2.0
"""Archive the ten rank profiles, dropping all bulk simulation output."""
import csv
from pathlib import Path

LEVELS = "setup level depth rows nnz offdiag ghosts interpolation_nnz interpolation_offdiag".split()
EVENTS = "event index wall_s user_s wait_s collective_s send_recv_s waits collectives send_recvs".split()


def save(folder, dest):
    dest.mkdir(parents=True,exist_ok=False)
    for name,fieldnames in (("levels",LEVELS),("events",EVENTS)):
        with (dest/(name+".csv")).open("x",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=["rank"]+fieldnames,lineterminator="\n")
            writer.writeheader()
            for rank in range(10):
                src=folder/f"{name}-{rank}.csv"
                with src.open() as f:
                    rows=list(csv.DictReader(f,fieldnames=fieldnames))
                if not rows or any(None in r or None in r.values() for r in rows):
                    raise ValueError(f"missing profiling data {src}")
                for r in rows:
                    writer.writerow(dict(rank=rank,**r))
    with (folder/"profile.csv").open() as f, (dest/"petsc.csv").open("x",newline="") as out:
        names=["Rank","Event Name","Count","Time","Num Messages","Message Length","Num Reductions","FLOP"]
        writer=csv.DictWriter(out,fieldnames=names,lineterminator="\n",extrasaction="ignore")
        writer.writeheader()
        for row in csv.DictReader(f):
            if row["Stage Name"]=="Main Stage" and row["Event Name"] in (
                    "summary","PCSetUp","PCApply","MatMult","MatAssemblyBegin","MatAssemblyEnd",
                    "KSPSolve","VecScatterBegin","VecScatterEnd","PCSetUp_GAMG+"):
                writer.writerow(row)
