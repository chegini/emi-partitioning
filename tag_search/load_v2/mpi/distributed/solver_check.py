# SPDX-License-Identifier: Apache-2.0
"""Short, paired PETSc smoke runs, using the existing local EMI study helpers."""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("study", type=Path)
parser.add_argument("opencarp", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
root = args.study.resolve()
sys.path.insert(0, str(root))
import measure


def run(mesh, mode, version, path):
    name = (root / "xavier10" / mesh / "name").read_text().strip()
    folder = path / version
    folder.mkdir()
    source = root / "xavier10" / mesh
    for ext in (".elem", ".pts", ".extra", ".intra", ".lon"):
        (folder / (name+ext)).symlink_to((source / (name+ext)).resolve(strict=True))
    maps = HERE.parent / "results" if version == "previous" else HERE / "results" / mode
    shutil.copyfile(maps / (name+".part"), folder / (name+".part"))
    aa = mode == "adaptive"
    options = "-emip2_aa_matrix_free true " if aa else ""
    options += f"-log_view ascii:{folder}/profile.csv:ascii_csv"
    command = [os.environ.get("MPIEXEC", "mpiexec"), "-n", "10", "/usr/bin/time", "-l",
               args.opencarp.resolve(), "+F", root / "screen.par",
               "-meshname", folder / name, "-simID", folder / "out", "-flavor", "petsc",
               "-phys_region[0].ptype", "7" if aa else "6",
               "-p2_parab_pc", str(int(aa)), "-emip2_aa", str(int(aa)), "-emi_balance_bath", "0"]
    tic = time.monotonic()
    with (folder / "out.log").open("w") as log:
        proc = subprocess.run(command, cwd=folder, env=dict(os.environ, PETSC_OPTIONS=options),
                              stdout=log, stderr=subprocess.STDOUT, timeout=240)
    seconds = time.monotonic()-tic
    text = (folder / "out.log").read_text(errors="replace")
    rss = re.findall(r"(\d+) +maximum resident set size", text)
    if (proc.returncode or len(rss) != 10 or re.search("PETSC ERROR|DIVERGED|did not converge|failed to converge", text, re.I)
            or (folder / "out/petsc_err_log.txt").read_text().strip()):
        raise RuntimeError(text[-2000:])
    with (folder / "profile.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream)
                if r["Stage Name"] == "Main Stage" and r["Event Name"] == "summary"]
    if {int(r["Rank"]) for r in rows} != set(range(10)):
        raise ValueError("incomplete PETSc log")
    mib = sum(float(r["Message Length"]) for r in rows)/2**21
    fields = measure.read(folder, "out", name)
    if len(fields.v) != 3 or abs(fields.dt-10) > 1.e-5:
        raise ValueError("unexpected time series")
    return fields, dict(mesh=mesh, case=mode, version=version, seconds=seconds,
                        peak_MiB=max(map(int,rss))/2**20, payload_MiB=mib,
                        revision=re.search(r"GIT hash:\s+(\w+)",text)[1])


with args.output.open("x", newline="") as stream:
    writer = None
    for mesh in ("rizzo", "robin"):
        for mode in ("p1", "adaptive"):
            with tempfile.TemporaryDirectory() as work:
                versions = ["previous", "distributed"]
                if (mesh == "robin") != (mode == "adaptive"):
                    versions.reverse()
                first, second = [run(mesh, mode, version, Path(work)) for version in versions]
                a, b = first[0], second[0]
                if not np.array_equal(a.keys, b.keys) or not np.array_equal(a.mem, b.mem):
                    raise ValueError("mismatched interface geometry")
                delta = float(np.max(np.abs(a.v-b.v)))
                gap = float(np.max(np.abs(a.gap-b.gap)))
                if not max(delta,gap) < 1.e-3:
                    raise ValueError("voltage difference exceeds 0.001 mV")
                for _, row in (first,second):
                    row.update(max_vm_diff_mV=delta, max_disc_diff_mV=gap)
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    print(row, flush=True)
