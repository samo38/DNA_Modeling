import argparse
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


def make_centerline(rg: float, pl: float, path: Path, attempts: int):
    output = path / "centerline"
    cmd = [
        "uv",
        "run",
        "1_make_centerline.py",
        "random",
        "--sequence",
        "sequence.dat",
        "--persistence-length-nm",
        str(pl),
        "--target-rg-nm",
        str(rg),
        "--seed",
        str(randbits(64)),
        "--attempts",
        str(attempts),
        "--output",
        f"{output}",
    ]
    subprocess.run(cmd, text=True, capture_output=True)
    if output.exists():
        return True
    else:
        return False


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
    help="Number of attempts to make a centerline",
)

args = parser.parse_args()

path = Path(args.path)
if path.exists():
    print(f"{path} exist!")
    print("please rename it first")
    sys.exit(1)
path.mkdir()

rg_min = args.rg_min
rg_max = args.rg_max
rg_num = args.rg_num

pl_min = args.pl_min
pl_max = args.pl_max
pl_num = args.pl_num

if rg_min <= 0 or rg_max <= 0 or rg_num <= 0:
    print("BAD --rg input")
    sys.exit(1)

if pl_min <= 0 or pl_max <= 0 or pl_num <= 0:
    print("BAD --pl input")
    sys.exit(1)

if args.attempts < 1:
    print("BAD --attemps")
    sys.exit(1)

rg_list = np.linspace(rg_min, rg_max, rg_num)
pl_list = np.linspace(pl_min, pl_max, pl_num)

rg_pl = []
for rg in rg_list:
    for pl in pl_list:
        rg_pl.append([rg, pl])

num_pairs = len(rg_pl)
num_pdb = 0

for ii in range(num_pairs):
    rg, pl = rg_pl[ii]
    print(f"{ii + 1}/{num_pairs} - RG = {rg:.3f}, PL = {pl:.3f}", end=" ", flush=True)
    file_path = path / f"rg{rg}_pl{pl}.pdb"
    with tempfile.TemporaryDirectory() as tmp_dir:
        tmp_path = Path(tmp_dir)
        if not make_centerline(rg, pl, tmp_path, args.attempts):
            print("Failed")
            continue
        if not centerline_pdb(tmp_path):
            print("Failed")
            continue
        shutil.copy(tmp_path / "data.pdb", file_path)
        num_pdb += 1
        print(f"Succeed, {num_pdb}")

if num_pdb == 0:
    path.rmdir()
