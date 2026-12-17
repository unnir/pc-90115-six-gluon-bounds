#!/usr/bin/env python3
"""Audit the modular samples by interpolation instead of forward differentiation."""

from itertools import combinations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "submission"))
from expressions import raw, check

P = 101
EDGES = [10 * i + j for i, j in combinations(range(1, 7), 2)]
PLAN = (
    ("135", 91, 400),
    ("base", 98, 50),
    ("124", 192, 400),
    ("base", 199, 50),
    ("pole", 716, 110),
    ("pole", 117, 400),
    ("base", 501, 120),
)


def arguments(seed):
    x = seed
    while True:
        z = []
        for _ in range(7):
            x ^= (x << 13) & 0xFFFFFFFF
            x ^= x >> 17
            x ^= (x << 5) & 0xFFFFFFFF
            z.append(x % P)
        yield z


def brackets(z):
    x, y, v, a, b, c, d = z
    left = ((1, 0), (0, 1), (1, 1), (1, x), (1, y), (1, v))
    tail = ((a, c), (b, d), (1, 0), (0, 1))
    first = tuple(
        tuple(-sum(left[i + 2][u] * tail[i][t] for i in range(4)) % P for t in range(2))
        for u in range(2)
    )

    def det(p):
        return {
            e: (p[e // 10 - 1][0] * p[e % 10 - 1][1] - p[e // 10 - 1][1] * p[e % 10 - 1][0]) % P
            for e in EDGES
        }

    return det(left), det(first + tail)


def equation(kind, u):
    U, _, J, extra, core, _ = raw(*u)
    D = extra * core % P
    if kind == "pole":
        return D, U * J % P
    return (U if kind == "135" else J) % P, D


def shift(z, i, k):
    v = z.copy()
    v[i] = (v[i] + k) % P
    return v


# Interpolate the derivative at 0 of a polynomial of degree at most 24.
# Each individual chart parameter has degree at most one in each minor.
WEIGHTS = [(-1) ** (k - 1) * comb(24, k) * pow(k, -1, P) % P for k in range(1, 25)]


def normal(kind, z):
    return [
        sum(c * equation(kind, brackets(shift(z, i, j)))[0] for j, c in enumerate(WEIGHTS, 1)) % P
        for i in range(7)
    ]


def normalized(z):
    a, b = brackets(z)
    f = (1, 1, 1, *z[:3])
    t = {e: f[e // 10 - 1] * f[e % 10 - 1] % P for e in EDGES}
    # Each entry is represented by its numerator and denominator separately.
    return [(a[e], t[e]) for e in EDGES[6:]] + [(b[e] * t[e] % P, b[12]) for e in EDGES[1:]]


def samples(kind, seed):
    for z in arguments(seed):
        ab = brackets(z)
        if any(0 in group.values() for group in ab):
            continue
        if kind == "base":
            pivot = -1
        else:
            u, d = equation(kind, ab)
            if u or not d:
                continue
            grad = normal(kind, z)
            pivot = next((i for i, v in enumerate(grad) if v), None)
            if pivot is None:
                continue
        base = normalized(z)
        # Numerators and denominators in normalized() have degree <= 2
        # in each parameter. Central differences recover derivatives exactly.
        m = []
        for i in range(7):
            lo, hi = normalized(shift(z, i, -1)), normalized(shift(z, i, 1))
            m.append(
                [
                    ((x - u) * pow(2 * r, -1, P) - (y - v) * pow(2 * s, -1, P)) % P
                    for (x, y), (u, v), (r, s) in zip(hi, lo, base, strict=True)
                ]
            )
        if pivot >= 0:
            m = [
                [
                    (a - b * grad[i] * pow(grad[pivot], -1, P)) % P
                    for a, b in zip(row, m[pivot], strict=True)
                ]
                for i, row in enumerate(m)
                if i != pivot
            ]
        yield [a for row in m for a in row]


def main():
    n = entries = 0
    for kind, seed, count in PLAN:
        stream = samples(kind, seed)
        for i in range(count):
            expected = next(stream)
            got = [int(w) for w in sys.stdin.readline().split()]
            check(expected == got, f"mismatch at {kind}, seed {seed}, sample {i}")
            n += 1
            entries += len(expected)
    check(not sys.stdin.read().strip(), "trailing rows")
    print(f"PASS  All {n} tangent matrices match interpolation ({entries} field entries).")


if __name__ == "__main__":
    main()
