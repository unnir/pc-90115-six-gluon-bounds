#!/usr/bin/env python3
"""Check the line model using explicit spinors and test the cubic using truncated series."""

from collections import Counter
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import oracle  # checks the pinned reference digests and installs the two local import paths
import directions as lines
from expressions import raw, check
from src.kinematics import SpinorKinematics
from src.oracle import eval_nmhv_135, eval_nmhv_123, eval_nmhv_124

P = lines.P


def spinors(d):
    """Replace one row direction with a rank-one change of the required trace."""
    a, b = d[:2]
    u, v, c = d[2:6], d[6:10], d[10:]
    dual = lines.dual(lines.FRAME)

    def lift(frame, block, trace, side):
        direction = next((col for col in zip(*block, strict=True) if any(col)), (1, 0))
        i = 0 if direction[0] else 1
        s = trace * pow(direction[i], -1, P) % P
        tails = [tuple(direction[j] * s * int(k == i) % P for k in range(2)) for j in range(2)]
        derivatives = [
            (tails[j] + block[j]) if not side else (block[j] + tails[j]) for j in range(2)
        ]
        out = []
        for k, r in enumerate(zip(*frame, strict=True)):
            out.append(
                [
                    (
                        frame[side * 4 + j][k],
                        sum(f * x for f, x in zip(derivatives[j], r, strict=True)) % P,
                    )
                    for j in range(2)
                ]
            )
        return out

    return (
        lift(lines.FRAME, (u[:2] + c[:2], u[2:] + c[2:]), a, 0),
        lift(dual, ((-c[0], -c[2], *v[:2]), (-c[1], -c[3], *v[2:])), b, 1),
    )


def evaluate(pair, t):
    return [[tuple((base + t * slope) % P for base, slope in leg) for leg in side] for side in pair]


def audit_line(d):
    pair = spinors(d)
    checked = skipped = 0
    for t in range(23):
        left, right = evaluate(pair, t)
        k = SpinorKinematics(left, right, P)
        check(
            all(
                sum(r[i] * s[j] for r, s in zip(left, right, strict=True)) % P == 0
                for i, j in product(range(2), repeat=2)
            ),
            "line momentum",
        )
        for actual, required in zip((k.ang, k.sq), lines.at(d, t), strict=True):
            check(
                all(actual(*divmod(key, 10)) == val for key, val in required.items()),
                "line bracket",
            )
        for legs, swap in lines.GROUP:
            permuted = [[side[i - 1] for i in legs] for side in (left, right)]
            if swap:
                permuted.reverse()
            p = SpinorKinematics(*permuted, P)
            a, b = [{e: f(*divmod(e, 10)) for e in lines.EDGES} for f in (p.ang, p.sq)]
            U, V, J, S, core, W = raw(a, b)
            if S * core * W % P == 0:
                skipped += 1
                continue
            z = pow(S * core, -1, P)
            actual = U * z * pow(W, -1, P) % P, V * z % P, J * z % P
            expected = eval_nmhv_135(p), eval_nmhv_123(p), eval_nmhv_124(p)
            check(actual == expected, "finite-field oracle")
            checked += 1
    return checked, skipped


class Series(tuple):
    """Coefficients of a polynomial modulo t^5."""

    def __add__(self, other):
        return Series((x + y) % P for x, y in zip(self, other, strict=True))

    def __mul__(self, other):
        return Series(sum(self[i] * other[k - i] for i in range(k + 1)) % P for k in range(5))


def series_direct(d):
    # Evaluate (X^3 E + Y^3 H)/K before multiplying by the common factors DXY.
    a, b = [
        {e: Series((c, lines.dot(row, d), 0, 0, 0)) for e, (c, row) in forms.items()}
        for forms in (lines.ANG, lines.SQ)
    ]

    def g(e):
        return a[e] * b[e]

    E = (g(34) + g(35) + g(45)) * a[34] * a[45] * b[16] * b[12]
    H = (g(15) + g(16) + g(56)) * a[16] * a[56] * b[23] * b[34]
    X = a[12] * b[24] + a[13] * b[34]
    Y = a[13] * b[16] + a[23] * b[26]
    K = a[15] * b[12] + a[56] * b[26]
    r = pow(K[0], -1, P)
    u = Series((0, *(-x * r % P for x in K[1:])))
    unit = Series((1, 0, 0, 0, 0))
    w = (X * X * X * E + Y * Y * Y * H) * (unit + u + u * u + u * u * u + u * u * u * u)
    return tuple(a * r % P for a in w)


def audit_cubic():
    directions = set(lines.STATIONARY)
    for eq, flat in lines.joint_patterns():
        basis, powers = lines.fourth_powers([lines.LINEAR[i] for i in eq], flat)
        if powers:
            for n in (1, 2, 3):
                for v in lines.multisets(len(basis), n):
                    directions.add(tuple(sum(basis[j][l] for j in v) % P for l in range(14)))
    for d in sorted(directions):
        check(series_direct(d) == lines.taylor(d), "Taylor coefficients")
    print(f"PASS  All {len(directions)} distinct test directions agree through order four.")


def main():
    directions = [lines.FULL, *lines.alternating_samples(Counter())]
    check(len(directions) == 11, "line count")
    a, b = map(sum, zip(*(audit_line(d) for d in directions), strict=True))
    print("PASS  Explicit spinors reproduce the 30 bracket pencils on all 11 lines.")
    print(
        f"PASS  Three oracle outputs agree on {a} regular field cases. Skipped {b} singular cases."
    )
    audit_cubic()


if __name__ == "__main__":
    main()
