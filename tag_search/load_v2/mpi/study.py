# SPDX-License-Identifier: Apache-2.0
"""Generate new study maps in an empty directory, preserving previous experiments."""
import argparse
import csv
import subprocess
from pathlib import Path

from verify import HERE, STUDY, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("meshes", type=Path, help="directory with one subfolder per mesh")
    parser.add_argument("destination", type=Path, help="a new output directory")
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--trials", type=int, default=10)
    parser.add_argument("--study-bound", action="store_true",
                        help="also require strictly fewer copies than the reference")
    args = parser.parse_args()
    if args.workers < 1 or args.trials < 1:
        parser.error("workers and trials must be positive")
    with (STUDY / "geometry.csv").open() as stream:
        caps = {r["mesh"]: r["maximum"] for r in csv.DictReader(stream) if r["mode"] == "ext"}
    with (STUDY / "restarts.csv").open() as stream:
        reference = {r["mesh"]: r["best"] for r in csv.DictReader(stream)}
    args.destination.mkdir(parents=True, exist_ok=False)
    failed = []
    with (args.destination / "generation.csv").open("x", newline="") as stream:
        writer = None
        for mesh, halo in reference.items():
            name = (STUDY / mesh / "name").read_text().strip()
            stem = args.meshes / mesh / name
            command = [args.mpiexec, "-n", str(args.workers), HERE / "emi-partition",
                       stem, args.destination / (name + ".part"), "10", str(args.trials),
                       caps[mesh]]
            if args.study_bound:
                command.append(halo)
            run = subprocess.run(command, stdout=subprocess.PIPE, text=True)
            if run.returncode:
                failed.append(mesh)
                continue
            stats = dict(mesh=mesh, trials=args.trials,
                         **dict(item.split("=") for item in run.stdout.splitlines()[-1].split()))
            if args.study_bound:
                stats["halo_bound"] = halo
            verify(mesh, args.destination, stats)
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=stats, lineterminator="\n")
                writer.writeheader()
            writer.writerow(stats)
            stream.flush()
    if failed:
        raise SystemExit("Failed to generate maps for " + ", ".join(failed))


if __name__ == "__main__":
    main()
