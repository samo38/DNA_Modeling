import argparse
from importlib import import_module
import numpy as np
import subprocess
from secrets import randbits
from pathlib import Path
import sys
import tempfile
import shutil


#########
#########
#########


centerline = import_module("1_make_centerline")


def centerline_pdb(path: Path):
    centerline = path / "centerline"
    datafile = path / "data.lmp"
    pdbfile = path / "data.pdb"
    cmd = [
        "uv",
        "run",
        "2_centerline_to_data.py",
        "--centerline",
        f"{centerline}",
        "--sequence",
        "sequence.dat",
        "--output",
        f"{datafile}",
    ]
    subprocess.run(cmd, text=True, capture_output=True)
    if not datafile.exists():
        return False

    cmd = [
        "uv",
        "run",
        "3_convert_traj.py",
        "--input",
        f"{datafile}",
        "--resolution",
        "aa",
        "--output",
        f"{pdbfile}",
    ]
    subprocess.run(cmd, text=True, capture_output=True)
    if pdbfile.exists():
        return True
    else:
        return False


#########
#########
#########


parser = argparse.ArgumentParser(
    description="Generate batch of DNA structures",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter,
)
parser.add_argument(
    "--path",
    type=Path,
    required=True,
    default=argparse.SUPPRESS,
    help="Output directory",
)
parser.add_argument(
    "--rg_min",
    type=float,
    required=True,
    help="Minimum rg value",
)
parser.add_argument(
    "--rg_max",
    type=float,
    required=True,
    help="Maximum rg value",
)
parser.add_argument(
    "--rg_num",
    type=int,
    required=True,
    help="Number of rg values between min/max",
)
parser.add_argument(
    "--pl_min",
    type=float,
    required=True,
    help="Minimum pl value",
)
parser.add_argument(
    "--pl_max",
    type=float,
    required=True,
    help="Maximum pl value",
)
parser.add_argument(
    "--pl_num",
    type=int,
    required=True,
    help="Number of pl values between min/max",
)
parser.add_argument(
    "--attempts",
    type=int,
    default=100,
    help="Maximum number of candidate chains per persistence length, shared across Rg targets",
)
parser.add_argument(
    "--rg-tolerance-nm", type=centerline.positive_float, default=5.0,
    help="Maximum difference between measured and target Rg in nm",
)

args = parser.parse_args()

path = Path(args.path)
if path.exists():
    print(f"{path} exist!")
    print("please rename it first")
    sys.exit(1)

rg_min = args.rg_min
rg_max = args.rg_max
rg_num = args.rg_num

pl_min = args.pl_min
pl_max = args.pl_max
pl_num = args.pl_num

if not np.isfinite([rg_min, rg_max]).all() or not 0 < rg_min <= rg_max or rg_num <= 0:
    print("BAD --rg input")
    sys.exit(1)

if not np.isfinite([pl_min, pl_max]).all() or not 0 < pl_min <= pl_max or pl_num <= 0:
    print("BAD --pl input")
    sys.exit(1)

if args.attempts < 1:
    print("BAD --attempts")
    sys.exit(1)

sequence = "".join(Path("sequence.dat").read_text().split()).upper()
count = len(sequence)
if count < 2 or set(sequence) - set("ACGT"):
    parser.error("sequence must contain at least two bases and use only A, C, G, and T")
max_rg = centerline.radius_of_gyration(centerline.linear_centerline(count))
tolerance = args.rg_tolerance_nm
targets = np.unique(np.linspace(rg_min, rg_max, rg_num))
feasible = [rg for rg in targets if rg - tolerance <= max_rg]
for rg in targets:
    if rg - tolerance > max_rg:
        print(f"Skipping Rg {rg:g} nm for all PL values; straight-chain bound is {max_rg:.3f} nm.")
if not feasible:
    sys.exit(0)

pl_list = np.unique(np.linspace(pl_min, pl_max, pl_num))
path.mkdir()
num_pdb = 0

for pl in pl_list:
    pending = list(feasible)
    rng = np.random.default_rng(randbits(64))
    print(f"PL {pl:g} nm: searching for {len(pending)} Rg targets", flush=True)
    for attempt in range(1, args.attempts + 1):
        try:
            points = centerline.grow_random_chain(count, pl, 3.0, rng)
        except ValueError as error:
            print(f"  Cannot generate candidates: {error}")
            break
        if points is None:
            continue
        measured_rg = centerline.radius_of_gyration(points)
        rg = min(pending, key=lambda target: abs(target - measured_rg))
        if abs(rg - measured_rg) > tolerance:
            continue
        with tempfile.TemporaryDirectory() as tmp_dir:
            tmp_path = Path(tmp_dir)
            np.savetxt(tmp_path / "centerline", points / centerline.OXDNA_LENGTH_NM, fmt="%.9f")
            if centerline_pdb(tmp_path):
                shutil.copy(tmp_path / "data.pdb", path / f"rg{rg}_pl{pl}.pdb")
                num_pdb += 1
                print(f"  Rg {rg:g} nm: saved {measured_rg:.3f} nm on attempt {attempt}", flush=True)
            else:
                print(f"  Rg {rg:g} nm: conversion failed", flush=True)
        pending.remove(rg)
        if not pending:
            break
    if pending:
        missing = ", ".join(f"{rg:g}" for rg in pending)
        print(f"  No match in {attempt} attempts for Rg targets (nm): {missing}", flush=True)

if num_pdb == 0:
    path.rmdir()
