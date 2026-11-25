#!/usr/bin/env python3
"""Build an oxDNA2 LAMMPS data file directly from a DNA duplex centerline."""

import argparse
import math
from pathlib import Path

BASE_TYPES = dict(zip("ACGT", (1, 2, 3, 4)))
COMPLEMENT = str.maketrans("ACGT", "TGCA")
MASS = 3.1575
DIAMETER = 1.1739845031423408


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def add(a, b, scale=1.0):
    return tuple(x + scale * y for x, y in zip(a, b))


def unit(a):
    length = math.hypot(*a)
    if length < 1e-12:
        raise ValueError("centerline has coincident points or a 180-degree turn")
    return tuple(x / length for x in a)


def transport(vector, start, end):
    axis = cross(start, end)
    cosine = dot(start, end)
    if cosine <= -1 + 1e-12:
        raise ValueError("centerline tangent reverses by 180 degrees")
    first = cross(axis, vector)
    return add(add(vector, first), cross(axis, first), 1 / (1 + cosine))


def quaternion(a1, a3):
    a2 = cross(a3, a1)
    # Choose the largest quaternion component before dividing.
    x, y, z = a1[0], a2[1], a3[2]
    squared = (1+x+y+z, 1+x-y-z, 1-x+y-z, 1-x-y+z)
    index = max(range(4), key=squared.__getitem__)
    candidates = (
        (squared[0], a2[2]-a3[1], a3[0]-a1[2], a1[1]-a2[0]),
        (a2[2]-a3[1], squared[1], a1[1]+a2[0], a1[2]+a3[0]),
        (a3[0]-a1[2], a1[1]+a2[0], squared[2], a2[2]+a3[1]),
        (a1[1]-a2[0], a1[2]+a3[0], a2[2]+a3[1], squared[3]),
    )
    return unit(candidates[index])


def duplex_frames(points, circular, bases_per_turn):
    edges = [unit(add(b, a, -1)) for a, b in zip(points, points[1:])]
    if circular:
        edges.append(unit(add(points[0], points[-1], -1)))
        tangents = [unit(add(edges[i-1], edge)) for i, edge in enumerate(edges)]
    else:
        tangents = [edges[0], *(unit(add(a, b)) for a, b in zip(edges, edges[1:])), edges[-1]]

    reference = min(((1, 0, 0), (0, 1, 0), (0, 0, 1)), key=lambda axis: abs(dot(axis, tangents[0])))
    normal = unit(add(reference, tangents[0], -dot(reference, tangents[0])))
    normals = [normal]
    for start, end in zip(tangents, tangents[1:]):
        normals.append(unit(transport(normals[-1], start, end)))

    twist = math.tau / bases_per_turn
    if circular:
        returned = transport(normals[-1], tangents[-1], tangents[0])
        mismatch = math.atan2(dot(tangents[0], cross(returned, normal)), dot(returned, normal))
        twist = (math.tau * round(len(points) / bases_per_turn) + mismatch) / len(points)

    for i, (a3, normal) in enumerate(zip(tangents, normals)):
        phase = i * twist
        a1 = add(tuple(math.cos(phase) * c for c in normal), cross(a3, normal), math.sin(phase))
        yield a1, a3


def read_sequence(path):
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if lines and lines[0].startswith(">"):
        lines.pop(0)
    sequence = "".join("".join(lines).split()).upper()
    if not sequence or set(sequence) - BASE_TYPES.keys():
        raise ValueError("expected one DNA sequence containing only A, C, G and T")
    return sequence


def read_points(path, scale):
    points = []
    for number, line in enumerate(path.read_text().splitlines(), start=1):
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        point = tuple(float(field) * scale for field in fields)
        if len(point) != 3 or not all(map(math.isfinite, point)):
            raise ValueError(f"centerline line {number}: expected three finite coordinates")
        points.append(point)
    return points


def format_numbers(values):
    return " ".join(f"{value:.12g}" for value in values)


def write_data(destination, points, sequence, circular, padding, bases_per_turn):
    # oxDNA body axes follow 3' to 5'. Atom IDs follow the input geometry
    # from the 5' end, so build the frames along the reverse traversal.
    frames = list(duplex_frames(points[::-1], circular, bases_per_turn))[::-1]
    strand1 = [(BASE_TYPES[b], add(p, a1, -0.6), quaternion(a1, a3))
               for p, b, (a1, a3) in zip(points, sequence, frames)]
    strand2 = [(BASE_TYPES[b], add(p, a1, 0.6),
                quaternion(tuple(-x for x in a1), tuple(-x for x in a3)))
               for p, b, (a1, a3) in zip(points, sequence.translate(COMPLEMENT), frames)]
    strand2.reverse()
    nucleotides = strand1 + strand2
    size = len(sequence)
    coordinates = list(zip(*(entry[1] for entry in nucleotides)))
    low = [min(axis) for axis in coordinates]
    high = [max(axis) for axis in coordinates]
    box = max(b - a for a, b in zip(low, high)) + 2 * padding
    shift = tuple((box - a - b) / 2 for a, b in zip(low, high))

    with destination.open("w") as output:
        output.write(f"LAMMPS oxDNA2 duplex\n\n{2*size} atoms\n{2*size} ellipsoids\n")
        output.write(f"{2*(size if circular else size-1)} bonds\n\n4 atom types\n1 bond types\n\n")
        for axis in "xyz":
            output.write(f"0 {box:.12g} {axis}lo {axis}hi\n")
        output.write("\nMasses\n\n")
        for atom_type in BASE_TYPES.values():
            output.write(f"{atom_type} {MASS}\n")
        output.write("\nAtoms # hybrid\n\n")
        for index, (atom_type, position, _) in enumerate(nucleotides, 1):
            molecule = 1 if index <= size else 2
            output.write(f"{index} {atom_type} {format_numbers(add(position, shift))} {molecule} 1 1\n")
        output.write("\nEllipsoids\n\n")
        for index, (_, _, rotation) in enumerate(nucleotides, 1):
            output.write(f"{index} {DIAMETER} {DIAMETER} {DIAMETER} {format_numbers(rotation)}\n")
        output.write("\nBonds\n\n")
        bond_id = 0
        for first in (1, size+1):
            for i in range(size if circular else size-1):
                bond_id += 1
                output.write(f"{bond_id} 1 {first+(i+1)%size} {first+i}\n")


def main():
    parser = argparse.ArgumentParser(
        description="Build a coarse-grained DNA duplex and write it directly as an oxDNA2 LAMMPS data file. "
                    "The complementary strand is generated automatically. Atom IDs run 5′ to 3′ on each strand.",
        epilog="Example: python3 %(prog)s --centerline centerline --sequence sequence.dat --output duplex.data",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--centerline", type=Path, required=True, default=argparse.SUPPRESS,
                        help="input file with three coordinate columns and one point per base pair")
    parser.add_argument("--sequence", type=Path, required=True, default=argparse.SUPPRESS,
                        help="plain DNA sequence or single-record FASTA containing A, C, G, and T")
    parser.add_argument("--output", type=Path, required=True, default=argparse.SUPPRESS,
                        help="destination LAMMPS data file for read_data")
    parser.add_argument("--sequence-order", choices=("53", "35"), default="53",
                        help="direction of the input letters; 53 is standard FASTA order")
    parser.add_argument("--units", choices=("oxdna", "nm", "angstrom"), default="oxdna",
                        help="units of the input centerline; use oxdna for 1_make_centerline.py output")
    parser.add_argument("--circular", action="store_true",
                        help="join the ends of both strands of a circular centerline")
    parser.add_argument("--padding", type=float, default=10,
                        help="minimum clearance to each face of the cubic box, in reduced oxDNA units")
    parser.add_argument("--bases-per-turn", type=float, default=10.5,
                        help="base pairs per turn of the DNA double helix around the centerline")
    args = parser.parse_args()
    try:
        if args.output.resolve() in (args.centerline.resolve(), args.sequence.resolve()):
            raise ValueError("output must be different from the inputs")
        if any(not math.isfinite(x) or x <= 0 for x in (args.padding, args.bases_per_turn)):
            raise ValueError("padding and bases per turn must be finite and positive")
        sequence = read_sequence(args.sequence)
        if args.sequence_order == "35":
            sequence = sequence[::-1]
        points = read_points(args.centerline, {"oxdna": 1, "nm": 1/0.8518, "angstrom": 1/8.518}[args.units])
        if len(points) != len(sequence) or len(points) < (3 if args.circular else 2):
            raise ValueError("expected one point per base pair and enough points for the chosen topology")
        write_data(args.output, points, sequence, args.circular, args.padding, args.bases_per_turn)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {2*len(points)} nucleotides to {args.output}")


if __name__ == "__main__":
    main()
