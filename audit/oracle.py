#!/usr/bin/env python3
"""Compare the formulas with the pinned benchmark's rational oracle."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"
DIGESTS = {
    "__init__.py": "fdd2bb18e7f835ea4e8d15959eeec4bb58628e391e6201aba9c097b144233eec",
    "kinematics.py": "bc7070bf2cc4b85d4e3e1900e0409a8b8da9e768bd388e4f8b76ce2919e835db",
    "oracle.py": "6fcc85ebd3747c423273a6d5052f3a304ed1ba9149486a31313636f434445468",
}
for name, digest in DIGESTS.items():
    if sha256((REF / "src" / name).read_bytes()).hexdigest() != digest:
        raise RuntimeError(f"unrecognized reference file {name}")
sys.path[:0] = [str(REF), str(HERE), str(HERE.parent / "submission")]
from src.kinematics import RationalSpinorKinematics, sample_kinematics_rational
from src.oracle import eval_nmhv_135_rational, eval_nmhv_123_rational, eval_nmhv_124_rational
import six_space as proof

EDGES = [10 * i + j for i, j in combinations(range(1, 7), 2)]


def spin(brackets):
    """Recover a pair of rows in a chart where the chosen minor is nonzero."""
    e = next(e for e, v in brackets.items() if v)
    i, j = divmod(e, 10)

    def get(x, y):
        if x == y:
            return 0
        return brackets[10 * x + y] if x < y else -brackets[10 * y + x]

    return [(Fraction(get(k, j), brackets[e]), Fraction(get(i, k))) for k in range(1, 7)]


def compare(a, b, p):
    u, v, joint, extra, core, w = proof.raw(a, b)
    d = extra * core
    for i, j in product(range(2), repeat=2):
        proof.check(
            sum(x[i] * y[j] for x, y in zip(p.lambdas, p.tilde_lambdas, strict=True)) == 0,
            "momentum",
        )
    proof.check(
        all(p.ang(*divmod(e, 10)) == a[e] and p.sq(*divmod(e, 10)) == b[e] for e in EDGES),
        "brackets",
    )
    proposed = Fraction(u, w * d), Fraction(v, d), Fraction(joint, d)
    expected = eval_nmhv_135_rational(p), eval_nmhv_123_rational(p), eval_nmhv_124_rational(p)
    proof.check(proposed == expected, "oracle mismatch")


def regular(a, b):
    _, _, _, extra, core, w = proof.raw(a, b)
    return bool(extra * core * w)


def main():
    a, b = proof.frame(proof.MATRIX)
    x, y = proof.X0, proof.Y0
    count = 0
    for side in range(2):
        f = (
            proof.with_channels(b, proof.evaluate(a, x))
            if side
            else proof.with_channels(a, proof.evaluate(b, y))
        )
        for i, j in combinations(proof.LABELS, 2):
            direction = proof.cross(f[i], f[j])
            n = 0
            for t in range(100):

                def shift(z):
                    return tuple(r + t * s for r, s in zip(z, direction, strict=True))

                left = proof.evaluate(a, x if side else shift(x))
                right = proof.evaluate(b, shift(y) if side else y)
                if not regular(left, right):
                    continue
                compare(left, right, RationalSpinorKinematics(spin(left), spin(right)))
                n += 1
                count += 1
                if n == 26:
                    break
            proof.check(n == 26, "not enough regular points on a pencil")
    print(f"PASS  All three rational oracle outputs agree at {count} points on 72 lines.")
    n = 0
    for seed in range(1000):
        p = sample_kinematics_rational(seed)
        left, right = [{e: f(*divmod(e, 10)) for e in EDGES} for f in (p.ang, p.sq)]
        if not regular(left, right):
            continue
        compare(left, right, p)
        n += 1
        if n == 256:
            break
    proof.check(n == 256, "not enough independent samples")
    print(f"PASS  {n} further rational samples agree. Skipped {seed + 1 - n} singular formulas.")


if __name__ == "__main__":
    main()
