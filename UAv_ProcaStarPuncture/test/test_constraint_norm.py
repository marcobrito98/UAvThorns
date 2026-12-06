#!/usr/bin/env python3
"""Exercise scalar/vector norms and masking independently of Cactus."""

import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).with_name("constraint_norm.py")


def row(x, values, iteration=0):
    return f"{iteration} 0 0 0 0 0 0 0 0 {x} 0 0 " + " ".join(map(str, values)) + "\n"


class ConstraintNormTest(unittest.TestCase):
    def run_norm(self, rows):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "constraint.xyz.asc"
            path.write_text("".join(rows))
            return subprocess.run(
                [sys.executable, str(SCRIPT), "--center", "0", "0", "0",
                 "--radius", "0.1", "--box", "3", str(path)],
                capture_output=True, text=True, check=False,
            )

    def test_scalar_and_mask(self):
        result = self.run_norm([row(0, [99]), row(1, [3]), row(2, [4]), row(4, [99])])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("points=2", result.stdout)
        self.assertAlmostEqual(float(re.search(r"rms=([^ ]+)", result.stdout)[1]),
                               math.sqrt(12.5), places=8)
        self.assertIn("max=4", result.stdout)

    def test_vector_norm(self):
        result = self.run_norm([row(1, [3, 4, 0]), row(2, [0, 0, 12])])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertAlmostEqual(float(re.search(r"rms=([^ ]+)", result.stdout)[1]),
                               math.sqrt(84.5), places=8)
        self.assertIn("max=12", result.stdout)

    def test_rejects_mixed_iterations_and_nonfinite_components(self):
        for rows in ([row(1, [1]), row(2, [1], iteration=1)],
                     [row(1, [1, "nan", 2])],
                     [row(1, [1, 2]), row(2, [1])]):
            self.assertNotEqual(self.run_norm(rows).returncode, 0)

    def test_rejects_duplicate_grid_points(self):
        result = self.run_norm([row(1, [1, 2, 3]), row(1, [1, 2, 3])])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Duplicate grid point', result.stderr)


if __name__ == "__main__":
    unittest.main()
