"""Supplementary checks on a family of six-dimensional linear spaces.

There are three free coefficients for each kind of spinor bracket.
A direction keeping two of the nine forms constant leaves seven moving
poles. We test every 1+2+4 assignment as in the main certificate.
The proof for ten gates is independent of these additional checks.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "submission"))
from expressions import ADJACENT, TRIPLES, raw, check
from itertools import combinations
from math import prod

LABELS = ADJACENT + (1, 2, 3)
SPLIT = ((34, 45, 56, 16, 2, 3), (16, 12, 23, 34, 2, 3))
IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
MATRIX = ((2, -1, 4), (4, -1, 1), (1, 4, 2))
X0 = (3, -3, -2)
Y0 = (3, 4, 4)


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def scale(a, k):
    return tuple(k * x for x in a)


def frame(matrix):
    """Coefficient vectors of the minors on the two triples of variables."""

    def minors(cols):
        return {
            10 * (i + 1) + (j + 1): cross(cols[i], cols[j]) for i, j in combinations(range(6), 2)
        }

    c = IDENTITY + tuple(zip(*matrix, strict=True))
    d = tuple(scale(row, -1) for row in matrix) + IDENTITY
    for row in zip(*c, strict=True):
        for dual in zip(*d, strict=True):
            check(dot(row, dual) == 0, "row spaces do not annihilate one another")
    return minors(c), minors(d)


def evaluate(forms, x):
    return {e: dot(v, x) for e, v in forms.items()}


def with_channels(forms, fixed):
    """Include the three bilinear channels with the opposite side fixed."""
    out = dict(forms)
    for k, edges in enumerate(TRIPLES, 1):
        out[k] = tuple(sum(forms[e][j] * fixed[e] for e in edges) for j in range(3))
    return out


def pole_point(forms, x, direction, label):
    """h*x - s*v equals h times the point at the root t = -s/h."""
    s = dot(forms[label], x)
    h = dot(forms[label], direction)
    check(h != 0, "a third factor is constant")
    point = tuple(h * u - s * v for u, v in zip(x, direction, strict=True))
    check(dot(forms[label], point) == 0, "wrong root")
    return point


def line_test(forms, x, constant, values, samples):
    i, j = constant
    direction = cross(forms[i], forms[j])
    moving = [e for e in LABELS if e not in constant]
    data = {}
    for e in moving:
        point = pole_point(forms, x, direction, e)
        u, v, joint, extra, core, w = values(point)
        other = {f: dot(forms[f], point) for f in moving if f != e}
        check(all(other.values()) and not core * w, "coincident or missing pole")
        check(u * extra != 0, "cancellation or spurious singularity on a tested root")
        samples[e].append((v, joint))
        data[e] = u, extra, other

    # L, Q, R are the possible successive divisor numerators of degrees 1,2,4.
    rejected = 0
    for first in moving:
        for second in combinations([e for e in moving if e != first], 2):
            rest = [e for e in moving if e != first and e not in second]

            def ratio(e):
                u, extra, other = data[e]
                r = prod(other[f] for f in rest)
                # U/(XYK R^2) is invariant under scaling the varying triple.
                return u, extra * r * r

            p, q = map(ratio, second)
            check(p[0] * q[1] != q[0] * p[1], "residue test inconclusive")
            rejected += 1
    return rejected


def main():
    a, b = frame(MATRIX)
    left, right = evaluate(a, X0), evaluate(b, Y0)
    check(prod(raw(left, right)) != 0, "singular base point")
    for edges in TRIPLES:
        rows = [tuple(sum(a[e][i] * b[e][j] for e in edges) for j in range(3)) for i in range(3)]
        check(dot(rows[0], cross(rows[1], rows[2])) != 0, "singular channel matrix")
    print("Three channel matrices have rank three.")
    dets = roots = pencils = partitions = independent = 0
    for side in range(2):
        forms = with_channels(b, left) if side else with_channels(a, right)
        x = Y0 if side else X0

        def values(point):
            return raw(left, evaluate(b, point)) if side else raw(evaluate(a, point), right)

        for i, j, k in combinations(LABELS, 3):
            check(dot(forms[i], cross(forms[j], forms[k])) != 0, "dependent triple")
            dets += 1
        samples = {i: [] for i in LABELS}
        for constant in combinations(LABELS, 2):
            partitions += line_test(forms, x, constant, values, samples)
            pencils += 1
            roots += 7
        # Supplement the line evaluations with a different value on the
        # opposite side. Each substitution still annihilates its tested factor.
        alt_left, alt_right = evaluate(a, Y0), evaluate(b, X0)
        alt_forms = with_channels(b, alt_left) if side else with_channels(a, alt_right)
        for e in SPLIT[side]:
            for seed in (X0, Y0, (3, 5, 7)):
                point = cross(alt_forms[e], seed)
                check(dot(alt_forms[e], point) == 0, "wrong auxiliary point")
                vals = (
                    raw(alt_left, evaluate(b, point))
                    if side
                    else raw(evaluate(a, point), alt_right)
                )
                _, v, joint, extra, core, _ = vals
                check(core == 0, "missing joint pole")
                if extra:
                    samples[e].append((v, joint))
            check(
                any(u * d - v * c != 0 for (u, v), (c, d) in combinations(samples[e], 2)),
                "proportional numerators",
            )
            independent += 1
    check(
        (dets, pencils, roots, partitions, independent) == (168, 72, 504, 7560, 12),
        "incomplete enumeration",
    )
    print(
        f"Independent triples {dets}. One-sided lines {pencils}. Simple pole evaluations {roots}."
    )
    print(
        f"Rejected 1+2+4 partitions {partitions}. Independent joint numerator tests {independent}."
    )
    print("PASS  Supplementary six-space tests.")


if __name__ == "__main__":
    main()
