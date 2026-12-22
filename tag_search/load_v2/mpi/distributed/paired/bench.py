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
from select_maps import CASES, geometry
import signal


HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("study", type=Path)
parser.add_argument("opencarp", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("meshes", nargs="+", choices=CASES)
parser.add_argument("--repeats", type=int, default=1)
parser.add_argument("--previous", action="store_true")
parser.add_argument("--mode", choices=("p1","adaptive"))
args = parser.parse_args()
root = args.study.resolve()
sys.path.insert(0, str(root))
import measure
sys.path.insert(0,str(root/'tag_search'))
import large_guard


def run(mesh, mode, version, path):
    name = (root / "xavier10" / mesh / "name").read_text().strip()
    folder = path / version
    folder.mkdir()
    source = root / "xavier10" / mesh
    for ext in (".elem", ".pts", ".extra", ".intra", ".lon"):
        (folder / (name+ext)).symlink_to((source / (name+ext)).resolve(strict=True))
    maps = HERE.parent / "results" / mode if version == "previous" else HERE / version
    shutil.copyfile(maps / (name+".part"), folder / (name+".part"))
    aa = mode == "adaptive"
    options = "-emip2_aa_matrix_free true " if aa else ""
    options += f"-log_view ascii:{folder}/profile.csv:ascii_csv"
    command = [os.environ.get("MPIEXEC", "mpiexec"), "-n", "10", "/usr/bin/time", "-l",
               args.opencarp.resolve(), "+F", root / "screen.par",
               "-meshname", folder / name, "-simID", folder / "out", "-flavor", "petsc",
               "-phys_region[0].ptype", "7" if aa else "6",
               "-p2_parab_pc", str(int(aa)), "-emip2_aa", str(int(aa)), "-emi_balance_bath", "0"]
    if mesh=="rmtest":
        command.extend(["-stim[0].elec.geomID","139"])
    env=dict(os.environ,PETSC_OPTIONS=options)
    if mesh=="rmtest" and aa:
        env.update(MallocNanoZone="0", MallocSpaceEfficient="1", MallocMaxMagazines="1")
    info=geometry(mesh,folder/(name+".part"))
    if shutil.disk_usage(folder).free < 7*2**30:
        raise RuntimeError("low disk space")
    tic = time.monotonic()
    with (folder / "out.log").open("w") as log:
        proc = subprocess.Popen(command, cwd=folder, env=env, stdout=log,
                                stderr=subprocess.STDOUT, start_new_session=True)
        try:
            if mesh in ("animal","rmtest","gonzo"):
                large_guard.wait(proc, mesh+"_"+mode+"_"+version)
            else:
                proc.wait(timeout=240)
        finally:
            if proc.poll() is None:
                os.killpg(proc.pid,signal.SIGTERM)
                proc.wait()
    seconds = time.monotonic()-tic
    text = (folder / "out.log").read_text(errors="replace")
    rss = re.findall(r"(\d+) +maximum resident set size", text)
    if (proc.returncode or len(rss) != 10 or re.search("PETSC ERROR|DIVERGED|did not converge|failed to converge", text, re.I)
            or (folder / "out/petsc_err_log.txt").read_text().strip()):
        log = args.output.with_name(f"{args.output.stem}-{mesh}-{mode}-{version}-error.log")
        errors = folder / 'out/petsc_err_log.txt'
        detail = errors.read_text(errors="replace") if errors.exists() else ""
        log.write_text(text+"\n"+detail)
        raise RuntimeError(f"status {proc.returncode}, RSS reports {len(rss)}, log {log}")
    counts=re.search(r'min/max number of local-element ranges:\s+emi_mesh:\s+min=(\d+) on rank=\d+,\s+max=(\d+)',text)
    if not counts or list(map(int,counts.groups()))!=[info["min_tets"],info["max_tets"]]:
        raise ValueError(f"{mesh} {version} map load mismatch")
    with (folder / "profile.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream)
                if r["Stage Name"] == "Main Stage" and r["Event Name"] == "summary"]
    if {int(r["Rank"]) for r in rows} != set(range(10)):
        raise ValueError("incomplete PETSc log")
    mib = sum(float(r["Message Length"]) for r in rows)/2**21
    fields = measure.read(folder, "out", name)
    if len(fields.v) != 3 or abs(fields.dt-10) > 1.e-5:
        raise ValueError("unexpected time series")
    if fields.v[-1].max()<=-60:
        raise ValueError("stimulus failed")
    return fields, dict(mesh=mesh, case=mode, version=version, seconds=seconds,
                        peak_MiB=max(map(int,rss))/2**20, payload_MiB=mib,
                        revision=re.search(r"GIT hash:\s+(\w+)",text)[1])


if args.repeats<1:
    raise ValueError('repeats must be positive')
with args.output.open("x", newline="") as stream:
    writer=None
    for repeat in range(args.repeats):
        for mesh in args.meshes:
            for index,mode in enumerate(("p1","adaptive")):
                if args.mode and args.mode!=mode:
                    continue
                versions=["revised","ptscotch"]
                if args.previous:
                    versions.append("previous")
                if (CASES.index(mesh)+index)%2:
                    versions.reverse()
                offset=repeat%len(versions)
                versions=versions[offset:]+versions[:offset]
                data={}
                for order,version in enumerate(versions):
                    with tempfile.TemporaryDirectory() as work:
                        fields,row=run(mesh,mode,version,Path(work))
                        data[version]=(fields,dict(row,repeat=repeat+1,order=order+1))
                        print(mesh,mode,version,repeat+1,round(row['seconds'],3),flush=True)
                a,base=data['ptscotch']
                checked=[]
                for version,(b,row) in data.items():
                    if row['revision']!=base['revision'] or not np.array_equal(a.keys,b.keys) or not np.array_equal(a.mem,b.mem):
                        raise ValueError("different builds or interface geometry")
                    delta=float(np.max(np.abs(a.v-b.v)))
                    gap=float(np.max(np.abs(a.gap-b.gap)))
                    row.update(max_vm_diff_mV=delta,max_disc_diff_mV=gap)
                    checked.append(row)
                for row in checked:
                    if not max(row["max_vm_diff_mV"],row["max_disc_diff_mV"])<1.e-3:
                        from select_maps import write
                        write(args.output.with_name(f"{args.output.stem}-{mesh}-{mode}-invalid.csv"), checked)
                        raise ValueError(f"Voltage mismatch in {mesh} {mode}: {row}")
                for row in checked:
                    if writer is None:
                        writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                stream.flush()
                data.clear()
                del a,b,fields
