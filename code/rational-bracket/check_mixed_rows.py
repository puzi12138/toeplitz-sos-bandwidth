"""Audit selected exact Toeplitz rows in the original partner-depth coordinates."""

from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations
import json
import os
from pathlib import Path
import random
import struct
import subprocess
from tempfile import TemporaryDirectory


HARNESS = r"""
using System;
using System.IO;
using System.Numerics;
using ToeplitzCertificate;

internal static class Comparison
{
    public static void Main(string[] args)
    {
        using (BinaryReader input = new BinaryReader(File.OpenRead(args[0])))
        {
            int mesh = input.ReadInt32(), fine = input.ReadInt32();
            int c = input.ReadInt32(), power = input.ReadInt32(), count = input.ReadInt32();
            int[] starts = new int[count], cutoffs = new int[count];
            for (int i = 0; i < count; ++i) starts[i] = input.ReadInt32();
            for (int i = 0; i < count; ++i) cutoffs[i] = input.ReadInt32();
            long[,] weights = new long[mesh + 1, 2 * mesh + 1];
            for (int j = 0; j <= mesh; ++j)
                for (int i = 0; i <= 2 * mesh; ++i)
                    weights[j, i] = input.ReadInt64();
            var exact = new ExactMixedRows(mesh, fine, c, power, starts, cutoffs, weights, 64);
            var table = new ExactMixedRows(mesh, fine, c, power, starts, cutoffs, weights, 64, true);
            int rows = input.ReadInt32();
            for (int i = 0; i < rows; ++i)
            {
                int s = input.ReadInt32(), d = input.ReadInt32();
                var a = exact.Evaluate(s, d);
                var b = table.Evaluate(s, d);
                Console.WriteLine("{0} {1} {2} {3} {4} {5} {6}", s, d, a.Lower, a.Upper,
                    b.Lower, b.Upper, table.WeightNumerator(s, d));
            }
        }
    }
}
"""


def interpolation(s, d, mesh, weights):
    x, y = s * mesh, d * mesh
    i = min(x.numerator // x.denominator, 2 * mesh - 1)
    j = min(y.numerator // y.denominator, mesh - 1)
    t, u = x - i, y - j
    return ((1 - t) * (1 - u) * weights[j][i] + t * (1 - u) * weights[j][i + 1]
            + (1 - t) * u * weights[j + 1][i] + t * u * weights[j + 1][i + 1])


def quadrature():
    nodes = tuple(F(j, 6) for j in range(1, 6))
    weights = []
    for root in nodes:
        polynomial = [F(1)]
        for other in nodes:
            if other == root:
                continue
            product = [F(0)] * (len(polynomial) + 1)
            for k, coefficient in enumerate(polynomial):
                product[k] -= other * coefficient / (root - other)
                product[k + 1] += coefficient / (root - other)
            polynomial = product
        weights.append(sum(x / (j + 1) for j, x in enumerate(polynomial)))
    assert all(sum(v * x**j for x, v in zip(nodes, weights)) == F(1, j + 1)
               for j in range(6))
    return tuple(zip(nodes, weights))


RULE = quadrature()


def direct_row(s, d, c, gaps, cutoffs, power, mesh, weights):
    p, q = (s + d) / 2, (s - d) / 2

    def fiber(lower, upper, partner_slope, partner_intercept, receive):
        # Represent all eight lengths as affine pairs (slope, intercept) in r.
        lengths = [(0, p), (0, q), (1, 0), (partner_slope, partner_intercept),
                   (0, 1 - p), (0, 1 - q), (-1, 1),
                   (-partner_slope, 1 - partner_intercept)]
        extra = [(0, value) for value in cutoffs if value is not None]
        roots = {lower, upper}

        def add(x):
            if lower < x < upper:
                roots.add(x)

        for (a, b), (v, w) in combinations(lengths + extra, 2):
            if a != v:
                add((F(w) - b) / (a - v))
        for gap in gaps:
            add(p - gap)
            add(p + gap)
        for sign in (-1, 1):
            slope = 1 + sign * partner_slope
            if slope:
                for i in range(0 if sign == 1 else -mesh, (2 if sign == 1 else 1) * mesh + 1):
                    add((F(i, mesh) - sign * partner_intercept) / slope)

        def integrand(r):
            t = partner_slope * r + partner_intercept
            length = min(p, q, r, t, 1 - p, 1 - q, 1 - r, 1 - t)
            lower_maximum = max(min(p, r), min(q, t))
            cutoff = cutoffs[bisect_right(gaps, abs(r - p)) - 1]
            kept = 0 if cutoff is None else min(1, (lower_maximum / cutoff)**power)
            fraction = 1 - kept if receive else kept
            return length * fraction * interpolation(r + t, abs(r - t), mesh, weights)

        ordered = sorted(roots)
        return sum((b - a) * sum(v * integrand(a + (b - a) * t) for t, v in RULE)
                   for a, b in zip(ordered, ordered[1:]))

    old = fiber(c + d, F(1), 1, -d, False)
    moved = fiber(max(c, s - 1), min(F(1), s - c), -1, s, True)
    return 4 * (old + moved)


def rows_at(fine, twice_c, depths, seed):
    top = fine - twice_c // 2
    rows = set()
    for d in depths:
        left, right = twice_c + d, 2 * fine - d
        for s in (left, left + 1, (left + right) // 2, right - 1, right):
            if left <= s <= right:
                rows.add((s, d))
    generator = random.Random(seed)
    for _ in range(9):
        d = generator.randrange(top + 1)
        rows.add((generator.randint(twice_c + d, 2 * fine - d), d))
    return sorted(rows)


def pack(path, mesh, fine, c, power, gaps, cutoffs, weights, rows):
    def ints(values):
        return struct.pack(f"<{len(values)}i", *values)

    with path.open("wb") as output:
        output.write(ints((mesh, fine, int(2 * c * fine), power, len(gaps))))
        output.write(ints(tuple(int(2 * fine * v) for v in gaps)))
        output.write(ints(tuple(0 if v is None else int(2 * fine * v) for v in cutoffs)))
        for row in weights:
            output.write(struct.pack(f"<{len(row)}q", *row))
        output.write(ints((len(rows),)))
        for row in rows:
            output.write(ints(row))


def compare(exe, temporary, mesh, fine, c, power, gaps, cutoffs, weights, rows):
    path = temporary / "input.bin"
    pack(path, mesh, fine, c, power, gaps, cutoffs, weights, rows)
    values = subprocess.check_output([str(exe), str(path)], text=True).splitlines()
    assert len(values) == len(rows)
    widest = 0
    for expected, line in zip(rows, values):
        s, d, lo, hi, table_lo, table_hi, z = map(int, line.split())
        assert (s, d) == expected
        raw = direct_row(F(s, fine), F(d, fine), c, gaps, cutoffs, power, mesh, weights)
        value = 64 * fine**2 * raw
        assert lo <= value <= hi, (expected, value, lo, hi)
        assert table_lo <= value <= table_hi, (expected, value, table_lo, table_hi)
        assert z == (fine // mesh)**2 * interpolation(F(s, fine), F(d, fine), mesh, weights)
        widest = max(widest, table_hi - table_lo)
    print("Verified", len(rows), "rows at power", power, "fine denominator", fine,
          "widest primitive interval", widest, flush=True)


def quadratic_minimum(a, b, c):
    values = [a, a + b + c]
    if c > 0 and 0 < -b < 2 * c:
        values.append(F(a) - F(b*b, 4*c))
    return min(values)


def check_actual_weight(mesh, weights):
    # The six nonpositive vertices all lie exactly one step past s+d=2.
    negative = [(i, j) for j, row in enumerate(weights) for i, value in enumerate(row)
                if value <= 0]
    assert len(negative) == 6
    minimum = min(value for row in weights for value in row if value > 0)
    for i, j in negative:
        assert i + j == 2 * mesh + 1 and i - j >= 3
        # Only the cell with the negative vertex at its upper-right corner
        # has an interior physical intersection. There it is the half x+y<=1.
        a, b = weights[j - 1][i - 1], weights[j - 1][i]
        c, d = weights[j][i - 1], weights[j][i]
        assert min(a, b, c) > 0
        # Restrict the bilinear spline to the oblique edge x=t,y=1-t.
        twist = d - b - c + a
        minimum = min(minimum, quadratic_minimum(c, b - c + twist, -twist))
    assert minimum > 0
    print("Physical weight bounded below by", minimum, "using six diagonal tests", flush=True)


def main():
    certificate = Path(__file__).resolve().parent / "depth127"
    profile_path = certificate / "profile-127-128-coarse.json"
    source = certificate / "ExactMixedRows.cs"
    profile = json.loads(profile_path.read_text("utf-8-sig"))
    actual = json.loads((certificate / "weights-127-128.json").read_text("utf-8-sig"))
    denominator = profile["mesh"]
    profile_gaps = [F(x, denominator) for x in profile["offsets"]]
    profile_cutoffs = [None if x is None else F(x, denominator) for x in profile["cutoffs"]]

    compiler = Path(os.environ["WINDIR"]) / "Microsoft.NET/Framework64/v4.0.30319/csc.exe"
    with TemporaryDirectory() as directory:
        temporary = Path(directory)
        harness = temporary / "Compare.cs"
        harness.write_text(HARNESS, encoding="utf-8")
        exe = temporary / "Compare.exe"
        subprocess.run([str(compiler), "/nologo", "/optimize+", "/r:System.Numerics.dll",
                        f"/out:{exe}", str(source), str(harness)], check=True)
        mesh, fine, c = 8, 96, F(1, 8)
        signed = [[17 * (i - 9) + 6 * (j - 3) + (i * j % 13)
                   for i in range(2 * mesh + 1)] for j in range(mesh + 1)]
        gaps = [F(0), F(1, 16), F(1, 8), F(3, 16)]
        cutoffs = [F(1, 4), F(7, 16), F(11, 16), None]
        rows = rows_at(fine, int(2*c*fine), (0, 1, 12, 24, 83, 84), 8046)
        for power in range(1, 4):
            compare(exe, temporary, mesh, fine, c, power, gaps, cutoffs, signed, rows)
        mesh, fine, c = 128, 1536, F(1, 128)
        check_actual_weight(mesh, actual["weights"])
        rows = rows_at(fine, int(2*c*fine), (0, 1, 12, 24, 1457, 1464, 1511, 1524), 36104)
        compare(exe, temporary, mesh, fine, c, 2, profile_gaps, profile_cutoffs,
                actual["weights"], rows)


if __name__ == "__main__":
    main()
