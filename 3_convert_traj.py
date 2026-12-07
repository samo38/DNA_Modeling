#!/usr/bin/env python3
"""Convert an oxDNA2 LAMMPS dump to coarse-grained or reconstructed atomistic coordinates."""

import argparse
import math
import re
import sys
from itertools import chain
from pathlib import Path
from tempfile import NamedTemporaryFile

ANGSTROM_PER_UNIT = 8.518
BASES = {1: "A", 2: "C", 3: "G", 4: "T"}
CHAIN_IDS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"

# DNA fragments from the bundled oxDNA analysis tools PDB templates.
# Coordinates are in angstroms in the nucleotide body frame.
TEMPLATE_DATA = """
DA
N9 0.3627 0.0116 -0.2812
C8 0.1918 -1.3419 -0.2838
N7 1.2771 -2.0570 -0.2846
C5 2.2706 -1.0792 -0.2829
C6 3.6664 -1.1547 -0.2824
N6 4.3764 -2.3938 -0.2718
N1 4.3476 -0.0006 -0.2824
C2 3.6966 1.1553 -0.2827
N3 2.3889 1.3547 -0.2826
C4 1.7239 0.1781 -0.2823
H8 -0.7956 -1.8031 -0.2846
H61 5.3855 -2.3813 -0.2271
H62 3.8658 -3.2648 -0.3075
H2 4.3151 2.0527 -0.2823
P -4.7375 -1.9523 0.9303
OP1 -6.0434 -1.2684 1.0742
OP2 -4.5570 -2.9638 -0.1364
O5' -3.5845 -0.8357 0.7579
C5' -3.6371 0.4167 1.4619
C4' -2.6455 1.4442 0.9094
O4' -1.2665 1.0531 1.0523
C3' -2.8509 1.7682 -0.5744
O3' -2.6851 3.1753 -0.8147
C2' -1.8102 0.8631 -1.2085
C1' -0.6515 1.0859 -0.2465
H5' -3.4086 0.2416 2.5132
H5'' -4.6437 0.8288 1.3836
H4' -2.7833 2.3723 1.4648
H3' -3.8650 1.5037 -0.8784
H2' -2.1412 -0.1696 -1.0954
H2'' -1.5603 1.0988 -2.2431
H1' -0.2011 2.0620 -0.4319
DA3
N1 4.3407 0.0323 -0.7508
C2 3.6087 1.1639 -0.7578
N3 2.2840 1.2523 -0.7522
C4 1.7153 0.0308 -0.7531
C5 2.3355 -1.2123 -0.7553
C6 3.7586 -1.1962 -0.7544
N6 4.5613 -2.2894 -0.7512
N7 1.3714 -2.2192 -0.7575
C8 0.2200 -1.5742 -0.7541
N9 0.3627 -0.2074 -0.7561
P -5.0633 -0.8676 2.2231
OP1 -6.1821 -0.4026 3.0685
OP2 -5.3228 -1.5220 0.9182
C5' -2.7653 0.2065 1.6269
O5' -4.1151 0.3972 2.0038
C4' -2.2896 1.3919 0.8216
O4' -0.8689 1.2349 0.6000
C3' -2.9132 1.4937 -0.5656
O3' -2.8979 2.8558 -1.0334
C2' -2.0010 0.5662 -1.3728
C1' -0.6392 0.8654 -0.7478
DA5
N1 3.5499 0.0097 -0.2745
C2 2.8556 1.1542 -0.2730
N3 1.5359 1.3276 -0.2745
C4 0.8999 0.1451 -0.2741
C5 1.4772 -1.1108 -0.2736
C6 2.8828 -1.1639 -0.2741
N6 3.5753 -2.3079 -0.2741
N7 0.5066 -2.0976 -0.2721
C8 -0.6212 -1.4281 -0.2721
N9 -0.4576 -0.0709 -0.2748
C5' -3.9895 -0.6161 1.2418
O5' -3.5248 -0.9286 2.5498
C4' -3.5684 0.7871 0.8442
O4' -2.1328 0.9195 0.9952
C3' -3.8561 1.1684 -0.6019
O3' -4.0266 2.5781 -0.7023
C2' -2.5962 0.6922 -1.3161
C1' -1.5100 0.9419 -0.2739
DC
N1 0.8257 0.5377 0.4893
C2 2.1350 1.0376 0.4895
O2 2.3281 2.2687 0.4857
N3 3.1598 0.1412 0.4903
C4 2.9373 -1.1788 0.4876
N4 3.9931 -2.0159 0.4854
C5 1.6074 -1.6943 0.4912
C6 0.6015 -0.8095 0.4885
P -3.2691 -2.3631 -1.1454
OP1 -4.7471 -2.3621 -1.1354
OP2 -2.5324 -2.7121 -2.3957
C5' -3.2937 -0.2882 0.4912
O5' -2.7191 -0.9414 -0.6491
C4' -2.6455 1.0733 0.7233
O4' -1.3363 0.9100 1.3263
C3' -2.4608 1.9205 -0.5293
O3' -2.7554 3.2836 -0.2257
C2' -0.9868 1.7160 -0.8669
C1' -0.3418 1.4767 0.4993
DC3
N1 0.8550 0.4673 -0.0627
C2 2.1348 1.0073 -0.0635
O2 2.3301 2.2210 -0.0648
N3 3.1899 0.1583 -0.0633
C4 3.0201 -1.1656 -0.0627
N4 4.1802 -2.0006 -0.0527
C5 1.7132 -1.7424 -0.0634
C6 0.6653 -0.8922 -0.0633
H41 5.0860 -1.5571 -0.0074
H42 4.0839 -3.0052 -0.0878
H5 1.5704 -2.8237 -0.0644
H6 -0.3435 -1.3055 -0.0610
P -3.0230 -2.6134 0.0233
OP1 -4.4423 -2.4027 -0.3434
OP2 -2.1286 -3.3348 -0.9110
O5' -2.3589 -1.1695 0.3124
C5' -2.9958 -0.1783 1.1375
C4' -2.4121 1.2317 0.9382
O4' -0.9990 1.2666 1.2113
C3' -2.5501 1.7754 -0.4900
O3' -2.4782 3.2060 -0.5056
C2' -1.3388 1.1314 -1.1326
C1' -0.2994 1.4062 -0.0418
H5' -2.8608 -0.4595 2.1820
H5'' -4.0634 -0.1499 0.9174
H4' -2.9136 1.9080 1.6300
H3' -3.4934 1.4651 -0.9386
HO3' -3.0912 3.5277 0.1588
H2' -1.5258 0.0595 -1.1869
H2'' -1.0528 1.5327 -2.1048
H1' 0.0420 2.4364 -0.1396
DC5
N1 0.5836 0.3317 -0.0923
C2 1.8245 0.9601 -0.0917
O2 1.9387 2.1824 -0.0935
N3 2.9386 0.1862 -0.0919
C4 2.8635 -1.1463 -0.0921
N4 4.0767 -1.9035 -0.0912
C5 1.5991 -1.8121 -0.0920
C6 0.4942 -1.0377 -0.0916
H41 4.9548 -1.4060 -0.0531
H42 4.0474 -2.9125 -0.1268
H5 1.5282 -2.9003 -0.0922
H6 -0.4811 -1.5249 -0.0875
HO5' -3.1438 -1.1970 -0.3829
O5' -3.0101 -1.3721 0.5511
C5' -3.4983 -0.2296 1.2639
C4' -2.7722 1.0641 0.8723
O4' -1.3577 0.9858 1.1445
C3' -2.8993 1.4351 -0.6112
O3' -2.9510 2.8590 -0.7831
C2' -1.6463 0.7923 -1.1732
C1' -0.6417 1.1796 -0.0873
H5' -3.3564 -0.3971 2.3315
H5'' -4.5638 -0.1185 1.0618
H4' -3.1870 1.8831 1.4589
H3' -3.8128 1.0175 -1.0340
H2' -1.7829 -0.2893 -1.1479
H2'' -1.3529 1.1354 -2.1651
H1' -0.3918 2.2347 -0.2034
DG
N9 0.1572 -0.2573 -0.1828
C8 0.0911 -1.6205 -0.1828
N7 1.2279 -2.2508 -0.1842
C5 2.1464 -1.2021 -0.1832
C6 3.5627 -1.2378 -0.1825
O6 4.3123 -2.2112 -0.1774
N1 4.1056 0.0320 -0.1830
C2 3.3852 1.2058 -0.1831
N2 4.1360 2.4156 -0.1923
N3 2.0546 1.2477 -0.1826
C4 1.5014 0.0135 -0.1830
H8 -0.8593 -2.1539 -0.1824
H1 5.1149 0.0481 -0.1800
H21 5.1436 2.3579 -0.1535
H22 3.6525 3.3015 -0.2380
P -4.4275 -2.8163 0.7713
OP1 -5.8488 -2.4716 1.0090
OP2 -4.0773 -3.7288 -0.3425
O5' -3.5945 -1.4514 0.5647
C5' -3.8894 -0.2531 1.2989
C4' -3.0170 0.9328 0.8678
O4' -1.6132 0.6875 1.0963
C3' -3.1460 1.2910 -0.6192
O3' -2.9873 2.7071 -0.8216
C2' -2.0240 0.4474 -1.1932
C1' -0.9335 0.7409 -0.1684
H5' -3.7255 -0.4350 2.3620
H5'' -4.9357 0.0083 1.1431
H4' -3.3095 1.8041 1.4541
H3' -4.1283 1.0060 -0.9964
H2' -2.3028 -0.6023 -1.1039
H2'' -1.7315 0.7019 -2.2119
H1' -0.5404 1.7430 -0.3391
DG3
N9 0.2356 -0.3464 -0.1886
C8 0.2018 -1.7111 -0.1893
N7 1.3542 -2.3128 -0.1895
C5 2.2456 -1.2402 -0.1899
C6 3.6619 -1.2410 -0.1894
O6 4.4331 -2.1953 -0.1803
N1 4.1737 0.0425 -0.1896
C2 3.4275 1.1986 -0.1895
N2 4.1491 2.4291 -0.1863
N3 2.0933 1.2094 -0.1899
C4 1.5721 -0.0413 -0.1891
H8 -0.7355 -2.2656 -0.1890
H1 5.1829 0.0888 -0.1905
H21 5.1580 2.4080 -0.2130
H22 3.6465 3.3052 -0.1571
P -4.2478 -2.9720 0.7300
OP1 -5.6753 -2.6017 0.8768
OP2 -3.8374 -3.8643 -0.3788
O5' -3.3859 -1.6147 0.6032
C5' -3.7339 -0.4350 1.3462
C4' -2.9273 0.7938 0.9111
O4' -1.5146 0.6038 1.1110
C3' -3.0932 1.1477 -0.5730
O3' -2.8923 2.5485 -0.7968
C2' -1.9846 0.3041 -1.1713
C1' -0.8730 0.6281 -0.1744
H5' -3.5477 -0.6134 2.4053
H5'' -4.7937 -0.2256 1.2056
H4' -3.2491 1.6438 1.5124
H3' -4.0860 0.8794 -0.9344
HO3' -3.4917 3.0160 -0.2114
H2' -2.2514 -0.7471 -1.0656
H2'' -1.7180 0.5499 -2.1992
H1' -0.4968 1.6310 -0.3757
DG5
N9 -0.1376 -0.5068 0.0361
C8 -0.1091 -1.8706 0.0349
N7 1.0692 -2.4211 0.0348
C5 1.9130 -1.3113 0.0362
C6 3.3305 -1.2426 0.0364
O6 4.1511 -2.1570 0.0361
N1 3.7795 0.0641 0.0363
C2 2.9727 1.1785 0.0362
N2 3.6072 2.4489 0.0167
N3 1.6429 1.1233 0.0363
C4 1.1834 -0.1458 0.0363
H8 -1.0194 -2.4694 0.0345
H1 4.7851 0.1582 0.0371
H21 4.6064 2.5153 0.1513
H22 3.0147 3.2516 -0.1394
HO5' -2.9805 -2.0306 0.2663
O5' -3.9024 -1.9225 0.0228
C5' -4.4091 -0.8374 0.8064
C4' -3.5260 0.4132 0.7118
O4' -2.1754 0.1375 1.1418
C3' -3.4035 0.9905 -0.7037
O3' -3.2679 2.4212 -0.6416
C2' -2.1661 0.2605 -1.1900
C1' -1.2898 0.4206 0.0422
H5' -4.4527 -1.1545 1.8488
H5'' -5.4167 -0.5932 0.4685
H4' -3.9436 1.1844 1.3582
H3' -4.2922 0.7639 -1.2920
H2' -2.4017 -0.7971 -1.3088
H2'' -1.7170 0.6756 -2.0923
H1' -0.9449 1.4526 0.1019
DT
N1 0.9751 0.5138 0.0837
C2 2.2427 1.0682 0.0866
O2 2.4701 2.2684 0.0892
N3 3.2639 0.1534 0.0841
C4 3.1696 -1.2217 0.0853
O4 4.1661 -1.9430 0.0866
C5 1.8244 -1.7377 0.0850
C6 0.8092 -0.8595 0.0857
C7 1.5920 -3.2186 0.0841
P -4.1970 -1.9043 0.3686
OP1 -5.6255 -1.7300 0.7185
OP2 -3.8085 -2.9887 -0.5626
C5' -3.7568 0.6910 0.5530
O5' -3.6228 -0.5173 -0.2060
C4' -2.5147 1.5680 0.4629
O4' -1.3223 0.8004 0.7680
C3' -2.2453 2.2118 -0.9034
O3' -2.3622 3.6469 -0.7977
C2' -0.8196 1.7825 -1.2677
C1' -0.2384 1.4162 0.0960
DT3
N1 1.1784 0.5061 -0.0003
C2 2.4428 1.0640 0.0009
O2 2.6705 2.2586 0.0018
N3 3.4677 0.1554 0.0000
C4 3.3706 -1.2194 0.0002
O4 4.3679 -1.9331 -0.0005
C5 2.0254 -1.7405 0.0004
C6 1.0102 -0.8638 0.0006
C7 1.7935 -3.2227 -0.0008
P -5.0597 -1.5367 0.9412
OP1 -6.3920 -1.2900 1.5425
OP2 -4.9744 -2.4060 -0.2546
C5' -3.2489 -0.0606 -0.2724
O5' -4.3718 -0.1353 0.6112
C4' -2.3612 1.1361 0.0560
O4' -1.0975 0.6867 0.6215
C3' -2.0182 2.0590 -1.1120
O3' -2.2163 3.4304 -0.7494
C2' -0.5545 1.7306 -1.3886
C1' -0.0325 1.3813 0.0022
DT5
N1 0.2438 0.6937 0.1655
C2 1.5612 1.1323 0.1665
O2 1.9308 2.2875 0.1671
N3 2.4853 0.1141 0.1680
C4 2.2530 -1.2464 0.1656
O4 3.1511 -2.0750 0.1613
C5 0.8719 -1.6332 0.1664
C6 -0.0433 -0.6579 0.1682
C7 0.4898 -3.0777 0.1606
C5' -3.4428 -0.7849 0.7239
O5' -4.7852 -0.7379 1.1966
C4' -3.0132 0.5594 0.1629
O4' -1.9427 1.1069 0.9871
C3' -2.3920 0.5135 -1.2288
O3' -3.3574 0.3413 -2.3007
C2' -1.5896 1.8146 -1.1956
C1' -0.9207 1.6498 0.1654
"""


def load_templates(hydrogens=False):
    templates = {}
    for line in TEMPLATE_DATA.strip().splitlines():
        name, *coordinates = line.split()
        if not coordinates:
            templates[name] = []
        else:
            element = next(character for character in name if character.isalpha())
            if element == "H" and not hydrogens:
                continue
            templates[next(reversed(templates))].append((name, element, tuple(map(float, coordinates))))
    return templates


def read_fields(source, label):
    fields = source.readline().split()
    if not fields:
        raise ValueError(f"missing {label}")
    return fields


def expect(source, header):
    fields = read_fields(source, header)
    prefix = header.split()
    if fields[:len(prefix)] != prefix:
        raise ValueError(f"expected {header}, found {' '.join(fields)}")
    return fields[len(prefix):]


def read_frame(source):
    timestep, = map(int, read_fields(source, "timestep"))
    expect(source, "ITEM: NUMBER OF ATOMS")
    count, = map(int, read_fields(source, "atom count"))
    if count < 1:
        raise ValueError("atom count must be positive")
    boundaries = expect(source, "ITEM: BOX BOUNDS")
    if len(boundaries) != 3 or any(len(flag) != 2 for flag in boundaries):
        raise ValueError("only orthogonal simulation boxes are supported")
    bounds = []
    for _ in range(3):
        lower, upper = map(float, read_fields(source, "box bounds"))
        if not math.isfinite(upper - lower) or upper <= lower:
            raise ValueError("invalid box bounds")
        bounds.append((lower, upper))
    lengths = tuple(upper - lower for lower, upper in bounds)

    names = expect(source, "ITEM: ATOMS")
    columns = {name: index for index, name in enumerate(names)}
    unwrapped = all(name in columns for name in ("xu", "yu", "zu"))
    position = ("xu", "yu", "zu") if unwrapped else ("x", "y", "z")
    images = ("ix", "iy", "iz")
    quaternion = next(
        (keys for keys in (tuple(f"c_quat[{i}]" for i in range(1, 5)),
                           ("quatw", "quati", "quatj", "quatk"),
                           tuple(f"c_quat{i}" for i in range(1, 5)))
         if all(key in columns for key in keys)), None
    )
    missing = set(("id", "mol", "type", *position)) - columns.keys()
    if missing:
        raise ValueError(f"missing dump columns: {', '.join(sorted(missing))}")
    if quaternion is None:
        raise ValueError("missing four w, x, y, z quaternion columns")

    atoms = {}
    for _ in range(count):
        fields = read_fields(source, "atom record")
        if len(fields) != len(names):
            raise ValueError("atom record does not match dump columns")
        atom_id, molecule, atom_type = (int(fields[columns[key]]) for key in ("id", "mol", "type"))
        if atom_id in atoms or atom_id <= 0 or atom_type not in BASES:
            raise ValueError(f"invalid or duplicate nucleotide ID/type: {atom_id}/{atom_type}")
        xyz = tuple(float(fields[columns[key]]) for key in position)
        if not unwrapped and all(key in columns for key in images):
            xyz = tuple(p + int(fields[columns[key]]) * size for p, key, size in zip(xyz, images, lengths))
        rotation = tuple(float(fields[columns[key]]) for key in quaternion)
        if not all(map(math.isfinite, xyz)):
            raise ValueError(f"invalid position for nucleotide {atom_id}")
        atoms[atom_id] = (molecule, BASES[atom_type], xyz, rotation)
    return timestep, boundaries, bounds, atoms


def read_data_snapshot(source, title):
    """Read the hybrid bond/ellipsoid/oxdna layout used by read_data and write_data."""
    timestamp = re.search(r"\btimestep\s*=\s*(-?\d+)", title)
    timestep = int(timestamp.group(1)) if timestamp else None
    units = re.search(r"\bunits\s*=\s*(\w+)", title)
    if units and units.group(1) != "lj":
        raise ValueError("expected LAMMPS data in reduced LJ units")

    bounds = {}
    count = None
    positions = {}
    rotations = {}
    section = ""
    for number, line in enumerate(source, start=2):
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        if fields[0].isalpha():
            section = " ".join(fields)
            continue
        try:
            if not section:
                if fields[1:] == ["atoms"]:
                    count = int(fields[0])
                elif fields[-2:] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
                    bounds[fields[-2][0]] = tuple(map(float, fields[:2]))
                elif fields[-3:] == ["xy", "xz", "yz"] or fields[-1] in {"avec", "bvec", "cvec", "origin"}:
                    raise ValueError("only orthogonal simulation boxes are supported")
            elif section == "Atoms":
                if len(fields) not in (8, 11):
                    raise ValueError("expected hybrid Atoms fields: id type x y z mol ellipsoidflag density [ix iy iz]")
                atom_id, atom_type = map(int, fields[:2])
                xyz = tuple(map(float, fields[2:5]))
                molecule, ellipsoid = map(int, fields[5:7])
                images = tuple(map(int, fields[8:])) if len(fields) == 11 else (0, 0, 0)
                if atom_id <= 0 or atom_id in positions or atom_type not in BASES or ellipsoid != 1:
                    raise ValueError(f"invalid or duplicate oxDNA nucleotide ID/type: {atom_id}/{atom_type}")
                positions[atom_id] = molecule, BASES[atom_type], xyz, images
            elif section == "Ellipsoids":
                if len(fields) != 8:
                    raise ValueError("expected Ellipsoids fields: id shapex shapey shapez qw qx qy qz")
                atom_id = int(fields[0])
                if atom_id in rotations:
                    raise ValueError(f"duplicate ellipsoid for nucleotide {atom_id}")
                rotations[atom_id] = tuple(map(float, fields[4:]))
        except ValueError as error:
            raise ValueError(f"data line {number}: {error}") from error

    if not count or count != len(positions):
        raise ValueError("data atom count does not match the Atoms section")
    if rotations.keys() != positions.keys():
        raise ValueError("expected exactly one Ellipsoids record per nucleotide")
    if bounds.keys() != set("xyz"):
        raise ValueError("expected xlo/xhi, ylo/yhi, and zlo/zhi for an orthogonal box")
    ordered_bounds = [bounds[axis] for axis in "xyz"]
    lengths = [hi - lo for lo, hi in ordered_bounds]
    if any(not math.isfinite(length) or length <= 0 for length in lengths):
        raise ValueError("invalid box bounds")

    atoms = {}
    for atom_id, (molecule, base, xyz, images) in positions.items():
        xyz = tuple(p + image * length for p, image, length in zip(xyz, images, lengths))
        if not all(map(math.isfinite, xyz)):
            raise ValueError(f"invalid position for nucleotide {atom_id}")
        atoms[atom_id] = molecule, base, xyz, rotations[atom_id]
    # Data files omit boundary flags. The project inputs use periodic boxes.
    return timestep, ("pp", "pp", "pp"), ordered_bounds, atoms


def read_snapshots(source):
    title = source.readline()
    first = title if title.strip() else next((line for line in source if line.strip()), None)
    if first is None:
        raise ValueError("empty input")
    if not first.lstrip().startswith("ITEM:"):
        records = source if title.strip() else chain((first,), source)
        yield read_data_snapshot(records, title)
        return

    frame = 0
    for line in chain((first,), source):
        if not line.strip():
            continue
        frame += 1
        try:
            if line.split() != ["ITEM:", "TIMESTEP"]:
                raise ValueError("expected ITEM: TIMESTEP")
            yield read_frame(source)
        except ValueError as error:
            raise ValueError(f"frame {frame}: {error}") from error


def body_axes(rotation):
    magnitude = math.hypot(*rotation)
    if not magnitude or not math.isfinite(magnitude):
        raise ValueError("invalid quaternion")
    w, x, y, z = (component / magnitude for component in rotation)
    return (
        (1-2*(y*y+z*z), 2*(x*y+w*z), 2*(x*z-w*y)),
        (2*(x*y-w*z), 1-2*(x*x+z*z), 2*(y*z+w*x)),
        (2*(x*z+w*y), 2*(y*z-w*x), 1-2*(x*x+y*y)),
    )


def iter_sites(atoms, templates, circular, strand_order, pdb):
    strands = {}
    for atom_id in sorted(atoms, reverse=pdb and strand_order == "35"):
        molecule = atoms[atom_id][0]
        strands.setdefault(molecule, []).append(atom_id)

    for chain_index, molecule in enumerate(sorted(strands)):
        ids = strands[molecule]
        first_end, last_end = ("5", "3") if pdb or strand_order == "53" else ("3", "5")
        for residue, atom_id in enumerate(ids, 1):
            _, base, position, rotation = atoms[atom_id]
            if templates:
                end = ""
                if not circular and len(ids) > 1:
                    end = first_end if residue == 1 else last_end if residue == len(ids) else ""
                fragment = templates[f"D{base}{end}"]
            else:
                fragment = (("BB", "P", (-0.3400, 0.3408, 0.0)), ("BA", "C", (0.4, 0.0, 0.0)))

            axes = body_axes(rotation)
            for name, element, local in fragment:
                if templates:
                    xyz = tuple(p * ANGSTROM_PER_UNIT + sum(a*c for a, c in zip(axis, local))
                                for p, axis in zip(position, zip(*axes)))
                else:
                    scale = ANGSTROM_PER_UNIT if pdb else 1
                    xyz = tuple((p + sum(a*c for a, c in zip(axis, local))) * scale
                                for p, axis in zip(position, zip(*axes)))
                yield name, element, base, chain_index, residue, atom_id, molecule, xyz


def pdb_number(value, width):
    if value < 10**width:
        return f"{value:>{width}}"
    value += 10 * 36**(width-1) - 10**width
    if value >= 36**width:
        raise ValueError("PDB hybrid-36 index exceeded; use XYZ")
    digits = []
    for _ in range(width):
        value, remainder = divmod(value, 36)
        digits.append(DIGITS[remainder])
    return "".join(reversed(digits))


def write_pdb(output, sites, timestep, frame):
    if frame > 9999:
        raise ValueError("PDB MODEL number exceeded 9999; use XYZ")
    # Translate only axes that overflow an 8.3 PDB coordinate field.
    offsets = []
    for axis in zip(*(site[-1] for site in sites)):
        low, high = min(axis), max(axis)
        offsets.append(0 if low >= -999.998 and high <= 9999.998 else (low + high) / 2 - 4500)
    output.write(f"MODEL     {frame:4d}\n")
    if timestep is not None:
        output.write(f"REMARK   1 LAMMPS TIMESTEP {timestep}\n")
    if any(offsets):
        output.write("REMARK   1 COORDINATE OFFSET (ANGSTROM) " + " ".join(f"{x:.6f}" for x in offsets) + "\n")
    previous_chain = None
    for serial, (name, element, base, chain, residue, _, _, xyz) in enumerate(sites, 1):
        if chain >= len(CHAIN_IDS):
            raise ValueError("PDB chain identifiers exhausted; use XYZ")
        if previous_chain is not None and previous_chain != chain:
            output.write("TER\n")
        previous_chain = chain
        coordinates = [f"{x-offset:8.3f}" for x, offset in zip(xyz, offsets)]
        if any(len(value) != 8 for value in coordinates):
            raise ValueError("coordinate span exceeds PDB field width; use XYZ")
        atom_name = f" {name:<3}" if len(name) < 4 else name
        output.write(
            f"ATOM  {pdb_number(serial, 5)} {atom_name}  D{base} {CHAIN_IDS[chain]}"
            f"{pdb_number(residue, 4)}    {''.join(coordinates)}  1.00  0.00          {element:>2}\n"
        )
    output.write("TER\nENDMDL\n")


def write_xyz(output, sites, timestep, flags, bounds, all_atom):
    scale = ANGSTROM_PER_UNIT if all_atom else 1
    units = "angstrom" if all_atom else "oxDNA-reduced"
    lx, ly, lz = [(hi-lo)*scale for lo, hi in bounds]
    origin = " ".join(f"{lo*scale:.12g}" for lo, _ in bounds)
    pbc = " ".join("T" if flag == "pp" else "F" for flag in flags)
    time_metadata = f" Timestep={timestep}" if timestep is not None else ""
    output.write(
        f'{len(sites)}\nLattice="{lx:.12g} 0 0 0 {ly:.12g} 0 0 0 {lz:.12g}" '
        f'Origin="{origin}" pbc="{pbc}"{time_metadata} Units="{units}" '
        'Properties=species:S:1:pos:R:3:id:I:1:NucleotideID:I:1:molecule:I:1:atom_name:S:1\n'
    )
    for serial, (name, element, base, _, _, atom_id, molecule, xyz) in enumerate(sites, 1):
        species = element if all_atom else "Backbone" if name == "BB" else base
        x, y, z = xyz
        output.write(f"{species} {x:.10g} {y:.10g} {z:.10g} {serial} {atom_id} {molecule} {name}\n")


def convert(args, fmt):
    if args.input.resolve() == args.output.resolve():
        raise ValueError("input and output must be different files")
    templates = load_templates(args.add_h) if args.resolution == "aa" else None
    temporary = None
    written = 0
    try:
        with args.input.open() as source, NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as output:
            temporary = Path(output.name)
            for frame, (timestep, boundaries, bounds, atoms) in enumerate(read_snapshots(source), 1):
                if (frame - 1) % args.stride:
                    continue
                try:
                    sites = list(iter_sites(atoms, templates, args.circular, args.strand_order, fmt == "pdb"))
                    if fmt == "pdb":
                        write_pdb(output, sites, timestep, written + 1)
                    else:
                        write_xyz(output, sites, timestep, boundaries, bounds, templates is not None)
                    written += 1
                    step = f" (timestep {timestep})" if timestep is not None else ""
                    print(f"Converted {written} snapshot(s){step}", file=sys.stderr, flush=True)
                    if written == args.max_frames:
                        break
                except ValueError as error:
                    raise ValueError(f"frame {frame}: {error}") from error
            if not written:
                raise ValueError("no trajectory frames")
            if fmt == "pdb":
                output.write("END\n")
        temporary.replace(args.output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return written


def main():
    parser = argparse.ArgumentParser(
        description="Convert an oxDNA2 LAMMPS trajectory dump or data snapshot to extended XYZ or PDB. "
                    "The input format is detected automatically. CG XYZ uses reduced oxDNA units; "
                    "all other outputs use angstroms. Data snapshots are assumed periodic.",
        epilog="Example: python3 %(prog)s --input md.lammpstrj --output snapshot.pdb "
               "--resolution aa --max-frames 1",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", type=Path, required=True, default=argparse.SUPPRESS,
                        help="LAMMPS custom dump with id, mol, type, positions, and quaternions, "
                             "or a hybrid data file with Atoms and Ellipsoids sections")
    parser.add_argument("--output", type=Path, required=True, default=argparse.SUPPRESS,
                        help="destination file; the .xyz or .pdb extension selects the format")
    parser.add_argument("--resolution", choices=("cg", "aa"), default="cg",
                        help="cg writes backbone and base sites; aa reconstructs all-atom DNA from templates")
    parser.add_argument("--add_H", dest="add_h", action="store_true",
                        help="include hydrogen atoms with --resolution aa")
    parser.add_argument("--strand-order", choices=("35", "53"), default="53",
                        help="direction of ascending nucleotide IDs within each strand")
    parser.add_argument("--circular", action="store_true",
                        help="use internal templates at every residue when reconstructing closed strands")
    parser.add_argument("--stride", type=int, default=1, help="write every nth frame, starting with the first")
    parser.add_argument("--max-frames", type=int,
                        help="maximum number of selected frames to write (default: %(default)s, no limit)")
    args = parser.parse_args()
    fmt = args.output.suffix.lower().lstrip(".")
    if fmt not in ("xyz", "pdb"):
        parser.error("output must end in .xyz or .pdb")
    if args.stride < 1 or (args.max_frames is not None and args.max_frames < 1):
        parser.error("stride and maximum frame count must be positive")
    try:
        written = convert(args, fmt)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {written} frame(s) to {args.output}")


if __name__ == "__main__":
    main()
