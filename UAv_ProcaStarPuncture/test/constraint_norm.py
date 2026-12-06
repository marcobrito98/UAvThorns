#!/usr/bin/env python3
"""Summarize a scalar or vector CarpetIOASCII xyz file outside a puncture mask."""

import argparse
import math
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("files", nargs="+", type=Path)
parser.add_argument("--center", nargs=3, type=float, required=True, metavar=("X", "Y", "Z"))
parser.add_argument("--radius", type=float, required=True)
parser.add_argument("--box", type=float, required=True, help="Use |x|, |y|, |z| < this value")
args = parser.parse_args()
if args.radius < 0 or args.box <= 0:
    parser.error("radius must be non-negative and box must be positive")
for path in args.files:
    count, sumsq, maximum = 0, 0.0, 0.0
    coordinates = set()
    slice_id, component_count = None, None
    with path.open() as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            data = line.split()
            # CarpetIOASCII columns: iteration, tl, rl, c, ml, indices,
            # time, x, y, z, one or more data components. This script expects
            # a single iteration and refinement level.
            if len(data) < 13:
                raise ValueError(f"Unexpected row in {path}: {line}")
            if component_count is None:
                component_count = len(data)-12
            elif component_count != len(data)-12:
                raise ValueError(f"Inconsistent component count in {path}")
            this_slice = (data[0], data[2], data[4])
            if slice_id is None:
                slice_id = this_slice
            elif slice_id != this_slice:
                raise ValueError(f"{path} contains multiple iterations or grid levels")
            x, y, z = map(float, data[9:12])
            if max(abs(x), abs(y), abs(z)) >= args.box:
                continue
            if sum((a-b)**2 for a, b in zip((x, y, z), args.center)) <= args.radius**2:
                continue
            point = (x, y, z)
            if point in coordinates:
                raise ValueError(f"Duplicate grid point {point} in {path}; check MPI ghost or overlapping output")
            coordinates.add(point)
            values = tuple(map(float, data[12:]))
            if not all(math.isfinite(value) for value in values):
                raise ValueError(f"Non-finite constraint value in {path} at {(x,y,z)}")
            magnitude = math.hypot(*values)
            count += 1
            sumsq += magnitude*magnitude
            maximum = max(maximum, magnitude)
    if not count:
        raise ValueError(f"No points selected from {path}")
    print(f"{path}: points={count} rms={math.sqrt(sumsq/count):.9g} max={maximum:.9g}")
