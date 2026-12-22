# SPDX-License-Identifier: Apache-2.0
"""Short, paired PETSc smoke runs, using the existing local EMI study helpers."""
import argparse
import hashlib
import csv
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"paired"))
from select_maps import CASES, geometry


HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("study", type=Path)
parser.add_argument("opencarp", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("meshes", nargs="+", choices=CASES)
parser.add_argument("--repeats", type=int, default=1)
parser.add_argument("--joint", action="store_true", help="compare selected joint map against PT-SCOTCH")
parser.add_argument("--steps", type=int, default=10)
parser.add_argument("--maps", type=Path, required=True)
parser.add_argument("--mode", choices=("p1","adaptive"))
parser.add_argument("--probe",type=Path,help="macOS rank profiler for pilot runs only")
parser.add_argument("--candidate",choices=("joint","profiled","ptscotch"))
parser.add_argument("--verify-probe",action="store_true",help="compare pilot and uninstrumented traces on the same map")
parser.add_argument("--wait-study",type=int,choices=(1,2,3),help="profile a matched triplet, rotating launch order by trial")
parser.add_argument("--pilot-tags",type=Path,help="export per-tag P1 rising face counts for partition selection")
parser.add_argument("--auto-study",type=int,choices=(1,2,3),help="pilot ablation, matched trial number")
parser.add_argument("--memory-study",type=int,choices=(1,2,3),help="matched PT-SCOTCH, archived pilot and memory-aware maps")
parser.add_argument("--tight-p1", action="store_true", help="use 1e-10 CG tolerance for all P1 maps in this trial")
parser.add_argument("--selection-trial",type=int,choices=(1,2),help="frozen map vs PT-SCOTCH at four steps")
args = parser.parse_args()
if args.selection_trial:
    if (args.steps!=4 or not args.mode or args.memory_study or args.auto_study or
        args.wait_study or len(args.meshes)!=1):
        parser.error("selection trial requires one mesh, one solver and four steps")
    args.auto_study=args.selection_trial
if args.tight_p1 and (not (args.memory_study or args.selection_trial) or args.mode!="p1"):
    parser.error("--tight-p1 requires a P1 memory or selection trial")
if args.memory_study:
    if args.auto_study:
        parser.error("select only one study")
    # Use the same probe, validation and launch-order rotation as the pilot study.
    args.auto_study = args.memory_study
if args.auto_study and (args.wait_study or not args.mode):
    parser.error("automatic study requires one mode and no wait study")
trial=args.auto_study or args.wait_study
if args.pilot_tags and (args.mode!="p1" or args.candidate!="ptscotch" or args.repeats!=1):
    parser.error("pilot requires a single P1 PT-SCOTCH launch per mesh")
if trial and (args.verify_probe or args.candidate or args.joint or not args.probe or (not args.selection_trial and args.steps!=2)):
    parser.error("wait study requires --probe and two steps without another mode")
if args.verify_probe and not args.probe:
    parser.error("--verify-probe requires --probe")
if args.probe and (not args.probe.is_file() or (args.candidate is None and not trial) or args.repeats!=1):
    parser.error("pilot requires a probe library, --candidate, and a single observation")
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
    maps = map_dir(version)
    shutil.copyfile(maps / (name+".part"), folder / (name+".part"))
    aa = mode == "adaptive"
    options = "-emip2_aa_matrix_free true " if aa else ""
    options += f"-log_view ascii:{folder}/profile.csv:ascii_csv"
    command = [os.environ.get("MPIEXEC", "mpiexec"), "-n", "10", "/usr/bin/time", "-l",
               args.opencarp.resolve(), "+F", root / "screen.par",
               "-meshname", folder / name, "-simID", folder / "out", "-flavor", "petsc",
               "-phys_region[0].ptype", "7" if aa else "6",
               "-p2_parab_pc", str(int(aa)), "-emip2_aa", str(int(aa)), "-emi_balance_bath", "0"]
    command.extend(["-tend",str(args.steps/100)])
    if args.tight_p1:
        command.extend(["-cg_tol_parab","1e-10"])
    if mesh=="rmtest":
        command.extend(["-stim[0].elec.geomID","139"])
    env=dict(os.environ,PETSC_OPTIONS=options)
    if mesh=="rmtest" and aa:
        env.update(MallocNanoZone="0", MallocSpaceEfficient="1", MallocMaxMagazines="1")
    if args.probe:
        # Keep instrumentation confined to simulator processes launched by MPI.
        command[3:5]=["-env","DYLD_INSERT_LIBRARIES",str(args.probe.resolve()),
                      "-env","EMI_PROFILE",str(folder)]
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
    if (proc.returncode or (not args.probe and len(rss)!=10) or re.search("PETSC ERROR|DIVERGED|did not converge|failed to converge", text, re.I)
            or (folder / "out/petsc_err_log.txt").read_text().strip()):
        log = args.output.with_name(f"{args.output.stem}-{mesh}-{mode}-{version}-error.log")
        errors = folder / 'out/petsc_err_log.txt'
        detail = errors.read_text(errors="replace") if errors.exists() else ""
        log.write_text(text+"\n"+detail)
        raise RuntimeError(f"status {proc.returncode}, RSS reports {len(rss)}, log {log}")
    if args.probe:
        sys.path.insert(0,str(HERE/"profile"))
        from collect import save
        destination=args.output.parent/args.output.stem/mesh/mode/version
        save(folder,destination)
        if args.auto_study:
            sys.path.insert(0,str(HERE/"auto"))
            from layout import collect_layout
            rss=collect_layout(folder,destination,args.steps)
    counts=re.search(r'min/max number of local-element ranges:\s+emi_mesh:\s+min=(\d+) on rank=\d+,\s+max=(\d+)',text)
    if not counts or list(map(int,counts.groups()))!=[info["min_tets"],info["max_tets"]]:
        raise ValueError(f"{mesh} {version} map load mismatch")
    with (folder / "profile.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream)
                if r["Stage Name"] == "Main Stage" and r["Event Name"] == "summary"]
    if len(rows) != 10 or {int(r["Rank"]) for r in rows} != set(range(10)):
        raise ValueError("incomplete PETSc log")
    mib = sum(float(r["Message Length"]) for r in rows)/2**21
    fields = measure.read(folder, "out", name)
    if len(fields.v) != args.steps+1 or abs(fields.dt-10) > 1.e-5:
        raise ValueError("unexpected time series")
    # The 20 us pulse ends at step 2. A cell can repolarize before
    # step 4, so test for a response during the observed time course.
    if args.selection_trial:
        maxima = np.max(fields.v[1:].reshape(args.steps,-1),axis=1)
        if not np.all(np.isfinite(maxima)):
            raise ValueError("nonfinite membrane voltage")
        print(mesh,mode,version,"post-step maxima (mV)",maxima.tolist(),flush=True)
        response = max(maxima)
    else:
        response = fields.v[-1].max()
    if response<=-60:
        raise ValueError("stimulus failed")
    if args.pilot_tags:
        sys.path.insert(0,str(HERE/"auto"))
        from pilot import save_pilot
        save_pilot(fields,source/name,args.pilot_tags/(mesh+".csv"))
    messages=sum(float(r["Num Messages"]) for r in rows)/2
    reductions=sum(float(r["Num Reductions"]) for r in rows)/10
    iterations=sum(int(line.split()[4]) for line in
                   (folder/"out/par_stats.dat").read_text().splitlines()[3:])
    edges=max([int(i) for i in re.findall(r"active_edges=(\d+)/",text)] or [0])
    if aa and (not edges or "matrix-free tetrahedral" not in text):
        raise ValueError("matrix-free enrichment missing")
    digest = hashlib.sha256()
    for array in (fields.keys,fields.mem,fields.v,fields.gap):
        digest.update(np.ascontiguousarray(array).view(np.uint8))
    return fields, dict(mesh=mesh, case=mode, version=version, steps=args.steps,
                        trace_sha256=digest.hexdigest(),
                        messages=messages,reductions=reductions, iterations=iterations,
                        active_max=edges, seconds=seconds,
                        peak_MiB="" if args.probe and not args.auto_study else max(map(int,rss))/2**20, payload_MiB=mib,
                        revision=re.search(r"GIT hash:\s+(\w+)",text)[1])


def map_dir(version):
    if args.memory_study and version=="front":
        return HERE/"auto/results/maps/front"
    if version == "ptscotch":
        return HERE.parent/"paired"/"ptscotch"
    if args.wait_study and version=="profiled":
        return HERE/"profile/results/profiled"
    return args.maps/version


def validate(ref, fields):
    if not np.array_equal(ref.keys, fields.keys) or not np.array_equal(ref.mem, fields.mem):
        raise ValueError("different interfaces")
    return [float(np.max(np.abs(a-b), initial=0))
            for a,b in [(ref.v,fields.v),(ref.gap,fields.gap)]]


if args.repeats < 1 or args.steps < 2:
    raise ValueError("need a positive repeat count and at least two steps")
with args.output.open("x", newline="") as stream:
    writer = None
    for repeat in range(args.repeats):
        for mesh in args.meshes:
            versions = ["ptscotch","joint"] if args.joint else ["ptscotch","hybrid","independent"]
            if args.selection_trial:
                versions=["ptscotch","selected"]
            elif args.memory_study:
                versions=["ptscotch","front","memory"]
            elif args.auto_study:
                versions=["ptscotch","static","front"]
            elif args.wait_study:
                versions=["ptscotch","profiled","wait"]
            elif args.candidate:
                versions=[args.candidate] if args.probe or args.candidate=="ptscotch" else ["ptscotch",args.candidate]
            for mode in ("p1","adaptive"):
                if args.mode and args.mode != mode:
                    continue
                offset = (repeat + (trial or 1)-1 + CASES.index(mesh) + int(mode=="adaptive"))%len(versions)
                data = {}
                orderings = versions[offset:]+versions[:offset]
                if not trial and not args.joint and not args.candidate and mesh=="rmtest" and mode=="adaptive":
                    orderings = ["ptscotch","independent","hybrid"]
                stopped = None
                for order,version in enumerate(orderings):
                    with tempfile.TemporaryDirectory() as work:
                        try:
                            fields,row = run(mesh, mode, version, Path(work))
                        except RuntimeError as err:
                            if "Resource limit" in str(err) and "ptscotch" in data:
                                stopped = err
                                break
                            if trial or args.joint or args.candidate or "RSS reports" not in str(err):
                                raise
                            print(mesh,mode,version,err,flush=True)
                            continue
                        # Keep just one copy of potentially large interface geometry.
                        if data:
                            first = next(iter(data.values()))[0]
                            if (not np.array_equal(first.keys, fields.keys)
                                    or not np.array_equal(first.mem, fields.mem)):
                                raise ValueError("different interfaces")
                            fields.keys,fields.mem = first.keys,first.mem
                            del first
                        del fields.area,fields.gap_area,fields.t,fields.log
                        if args.selection_trial:
                            row["part_sha256"]=hashlib.sha256((map_dir(version) / (
                                (root/"xavier10"/mesh/"name").read_text().strip()+".part")).read_bytes()).hexdigest()
                        if args.memory_study or args.selection_trial:
                            row["cg_tol_parab"]="1e-10" if args.tight_p1 else "1e-8"
                        data[version] = (fields,dict(row,repeat=trial or repeat+1,order=order+1))
                        print(mesh,mode,version,row["messages"],round(row["payload_MiB"],3),
                              round(row["seconds"],2),flush=True)
                        del fields
                if args.verify_probe:
                    instrumented,row=data[args.candidate]
                    probe=args.probe
                    args.probe=None
                    try:
                        with tempfile.TemporaryDirectory() as work:
                            plain,control=run(mesh,mode,args.candidate,Path(work))
                    finally:
                        args.probe=probe
                    vm,gap=validate(plain,instrumented)
                    for key in ("payload_MiB","messages","reductions","iterations","active_max","revision"):
                        if control[key]!=row[key]:
                            raise ValueError(f"probe mismatch: {key}")
                    if not max(vm,gap)<.001:
                        raise ValueError("probe changed the solution")
                    row.update(plain_sha256=control["trace_sha256"],max_vm_diff_mV=vm,max_disc_diff_mV=gap)
                    if writer is None:
                        writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    data.clear()
                    del instrumented,plain
                    continue
                if args.probe and not trial and args.candidate!="ptscotch":
                    row=data[args.candidate][1]
                    row.update(max_vm_diff_mV="",max_disc_diff_mV="",voltage_ok="",traffic_ok="")
                    if writer is None:
                        writer=csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    data.clear()
                    continue
                if "ptscotch" not in data:
                    raise RuntimeError(f"No valid control for {mesh} {mode}")
                ref,control = data["ptscotch"]
                for version,(fields,row) in data.items():
                    if row["revision"] != control["revision"]:
                        raise ValueError("different builds")
                    vm,gap = validate(ref,fields)
                    row.update(max_vm_diff_mV=vm,max_disc_diff_mV=gap,
                               voltage_ok=max(vm,gap)<1.e-3,
                               traffic_ok=(row["payload_MiB"]<=control["payload_MiB"]
                                           and row["messages"]<=control["messages"]))
                    if trial:
                        if not row['voltage_ok'] or row['active_max']!=control['active_max']:
                            raise ValueError(f"{mesh} {mode} consistency check failed")
                        reference='front' if args.memory_study else ('static' if args.auto_study else 'profiled')
                        if reference in data:
                            va,ga=validate(data[reference][0],fields)
                            if not max(va,ga)<1.e-3:
                                raise ValueError(f"{mesh} {mode} {version} vs {reference} voltage mismatch: {va} mV, disc {ga} mV")
                            row.update(previous_vm_mV=va,previous_disc_mV=ga)
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                stream.flush()
                if stopped is not None:
                    raise stopped
                data.clear()
                del fields,ref
