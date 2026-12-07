"""Write one centerline point per base pair in reduced oxDNA units."""

import argparse
from collections import defaultdict
from itertools import product
import math
from pathlib import Path
from secrets import randbits

import numpy as np

OXDNA_LENGTH_NM = 0.8518
SPACING_NM = 0.34
NEARBY_CELLS = tuple(product((-1, 0, 1), repeat=3))


def positive_float(value):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("expected a finite positive number")
    return number


def radius_of_gyration(points):
    offsets = points - points.mean(axis=0)
    return np.sqrt(np.sum(offsets ** 2) / len(points))


def linear_centerline(count):
    points = np.zeros((count, 3))
    points[:, 2] = np.arange(count) * SPACING_NM
    return points


def circular_centerline(count):
    # The closing edge has the same length as all other edges.
    radius = SPACING_NM / (2 * math.sin(math.pi / count))
    angle = np.arange(count) * (math.tau / count)
    return np.column_stack((radius * np.cos(angle), radius * np.sin(angle), np.zeros(count)))


def helical_centerline(count, radius, axial_length):
    rise = axial_length / (count - 1)
    if rise >= SPACING_NM:
        raise ValueError("axial length must be less than the straight centerline length")
    chord = math.sqrt(SPACING_NM ** 2 - rise ** 2)
    if chord >= 2 * radius:
        raise ValueError("coil radius is too small for the requested axial length and spacing")

    # Solve for the rotation per step that gives the requested 3D point spacing.
    angle = np.arange(count) * (2 * math.asin(chord / (2 * radius)))
    return np.column_stack((radius * np.cos(angle), radius * np.sin(angle), np.arange(count) * rise))


def grow_random_chain(count, persistence_length, min_separation, rng):
    points = np.zeros((count, 3))
    direction = np.array([0.0, 0.0, 1.0])
    # A random azimuth with this turn angle gives the desired one-step
    # tangent correlation before enforcing excluded volume.
    turn_cos = math.exp(-SPACING_NM / persistence_length)
    turn_sin = math.sqrt(-math.expm1(-2 * SPACING_NM / persistence_length))
    if turn_sin < 1e-5:
        raise ValueError("persistence length is too large to resolve random bends")
    if min_separation >= (count - 1) * SPACING_NM:
        raise ValueError("minimum separation must be shorter than the contour length")

    # Exclude local neighbors along the contour from the separation check.
    local_steps = math.floor(min_separation / SPACING_NM) + 1
    cells = defaultdict(list)
    cells[(0, 0, 0)].append(0)
    min_distance_sq = min_separation ** 2

    for index in range(1, count):
        reference = np.eye(3)[np.argmin(np.abs(direction))]
        normal = np.cross(direction, reference)
        normal /= np.linalg.norm(normal)
        binormal = np.cross(direction, normal)
        for azimuth in rng.uniform(0, math.tau, size=24):
            tangent = turn_cos * direction + turn_sin * (
                math.cos(azimuth) * normal + math.sin(azimuth) * binormal
            )
            point = points[index - 1] + SPACING_NM * tangent
            cx, cy, cz = (math.floor(component / min_separation) for component in point)
            if any(
                index - earlier > local_steps
                and np.sum((point - points[earlier]) ** 2) < min_distance_sq
                for dx, dy, dz in NEARBY_CELLS
                for earlier in cells.get((cx + dx, cy + dy, cz + dz), ())
            ):
                continue
            points[index] = point
            direction = tangent
            cells[(cx, cy, cz)].append(index)
            break
        else:
            return None
    return points


def random_centerline(count, args):
    rng = np.random.default_rng(args.seed)
    closest_rg = None
    target = args.target_rg_nm
    for _ in range(args.attempts):
        points = grow_random_chain(count, args.persistence_length_nm, args.min_separation_nm, rng)
        if points is None:
            continue
        if target is None:
            return points
        rg = radius_of_gyration(points)
        if abs(rg - target) <= args.rg_tolerance_nm:
            return points
        if closest_rg is None or abs(rg - target) < abs(closest_rg - target):
            closest_rg = rg
    message = f"no random centerline met the requirements in {args.attempts} attempts"
    if closest_rg is not None:
        message += f" (closest centerline Rg: {closest_rg:.3f} nm)"
    raise ValueError(message)


def plot_centerline(points, shape, pyplot):
    if shape == "circular":
        points = np.vstack((points, points[0]))

    figure = pyplot.figure()
    axes = figure.add_subplot(projection="3d")
    axes.plot(*points.T)
    axes.set(xlabel="X (nm)", ylabel="Y (nm)", zlabel="Z (nm)")
    axes.set_aspect("equal")
    pyplot.show()


def main():
    parser = argparse.ArgumentParser(
        description="Generate a DNA centerline with one point per base pair at 0.34 nm spacing. "
                    "Choose a shape and run SHAPE --help for its options.",
        epilog="Example: python3 %(prog)s random --sequence sequence.dat --output centerline "
               "--target-rg-nm 100 --seed 42",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    shapes = parser.add_subparsers(dest="shape", metavar="SHAPE", required=True)
    shapes.add_parser("random-seed", help="print a seed from system entropy and exit")
    linear = shapes.add_parser("linear", help="straight centerline along Z",
                               description="Place points along the Z axis starting at the origin.")
    circular = shapes.add_parser("circular", help="full circle in the XY plane",
                                 description="Place points around a full circle. The sequence length and "
                                             "spacing determine the radius.")
    helix = shapes.add_parser("helical", help="helix with a specified radius and axial length",
                              description="Wind the centerline around the Z axis. The radius and axial "
                                          "length determine the number of turns for the given sequence length.")
    coil = shapes.add_parser("random", help="random coil with an optional target Rg",
                             description="Grow a random 3D coil with controlled bending and separation. "
                                         "Optionally select a coil by its centerline radius of gyration (Rg).")
    for shape_parser in (linear, circular, helix, coil):
        shape_parser.formatter_class = argparse.ArgumentDefaultsHelpFormatter
        shape_parser.add_argument("--sequence", type=Path, required=True, default=argparse.SUPPRESS,
                                  help="plain DNA sequence file containing A, C, G, and T")
        shape_parser.add_argument("--output", type=Path, required=True, default=argparse.SUPPRESS,
                                  help="write three coordinate columns in reduced oxDNA units")
        shape_parser.add_argument("--plot", action="store_true",
                                  help="show an interactive 3D Matplotlib plot with axes in nm")

    helix.add_argument("--radius-nm", type=positive_float, required=True, default=argparse.SUPPRESS,
                       help="distance from the helix axis to the centerline, in nm")
    helix.add_argument("--axial-length-nm", type=positive_float, required=True, default=argparse.SUPPRESS,
                       help="distance between the ends measured along the helix axis, in nm")
    coil.add_argument("--persistence-length-nm", type=positive_float, default=50.0,
                      help="bending persistence length in nm; larger values produce gentler bends")
    coil.add_argument("--min-separation-nm", type=positive_float, default=3.0,
                      help="minimum distance in nm between points that are distant along the chain")
    coil.add_argument("--target-rg-nm", type=positive_float,
                      help="target centerline Rg in nm (default: %(default)s, accept the first valid coil)")
    coil.add_argument("--rg-tolerance-nm", type=positive_float, default=5.0,
                      help="maximum absolute deviation from the target Rg, in nm")
    coil.add_argument("--seed", type=int,
                      help="integer seed for reproducible coils (default: %(default)s, use system entropy)")
    coil.add_argument("--attempts", type=int, default=100, help="maximum number of candidate coils to try")
    args = parser.parse_args()
    if args.shape == "random-seed":
        print(randbits(63))
        return
    if args.plot:
        try:
            from matplotlib import pyplot
        except ImportError as error:
            parser.error(f"--plot requires Matplotlib ({error})")
    try:
        sequence = "".join(args.sequence.read_text().split()).upper()
        count = len(sequence)
        if count < 2 or set(sequence) - set("ACGT"):
            raise ValueError("sequence must contain at least two bases and use only A, C, G, and T")
        straight_points = linear_centerline(count)
        straight_rg = radius_of_gyration(straight_points)
        print(f"Straight centerline Rg for {count} base pairs: {straight_rg:.3f} nm", flush=True)
        if args.shape == "linear":
            points = straight_points
        elif args.shape == "circular":
            if count < 3:
                raise ValueError("a full circle requires at least three bases")
            points = circular_centerline(count)
        elif args.shape == "helical":
            points = helical_centerline(count, args.radius_nm, args.axial_length_nm)
        else:
            if args.attempts < 1:
                raise ValueError("--attempts must be positive")
            if args.seed is None:
                args.seed = randbits(63)
            print(f"Random seed: {args.seed}", flush=True)
            points = random_centerline(count, args)
        np.savetxt(args.output, points / OXDNA_LENGTH_NM, fmt="%.9f")
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {count} {args.shape} points to {args.output} (centerline Rg: {radius_of_gyration(points):.3f} nm)")
    if args.plot:
        plot_centerline(points, args.shape, pyplot)


if __name__ == "__main__":
    main()
