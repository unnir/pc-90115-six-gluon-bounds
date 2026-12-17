#!/usr/bin/env python3
"""All physical lines and the ten-gate obstruction for both tiers.

The witness field is used only for the target identities and rank tests.
See the paper for the geometric and specialization arguments.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from expressions import ADJACENT, TRIPLES, check, raw

P = 65519
FRAME = (
    (21222, 62119, 9886, 25875, 42659, 3164),
    (4747, 53823, 35119, 6168, 23965, 38193),
    (3801, 59618, 33255, 14070, 2457, 5632),
    (28419, 27405, 4578, 15772, 5944, 36113),
    (27821, 3873, 54188, 37057, 8113, 62092),
    (14630, 41328, 41119, 38207, 62109, 4054),
)
H = (13992, 62730, 18258, 57378, 4468, 8608, 64366, 47579, 16901, 1574, 14947, 5218, 65252, 5406)
FULL = (9, -66, 5, 5, 10, 10, 21, 24, 28, 32, 3, 4, 6, 8)
# Two independent fourth powers for the unique two-point mixed section.
TWO = (
    (25461, 31078, 46702, 30344, 61242, 23161, 48323, 17688, 60673, 1, 55271, 48183, 17622, 4646),
    (38885, 60201, 49886, 52535, 16983, 10371, 60471, 12430, 57728, 1, 60622, 46137, 30328, 19811),
)
CHANNELS = (1, 2, 3)
BRACKETS = ADJACENT + tuple(-e for e in ADJACENT)
EDGES = tuple(10 * i + j for i, j in combinations(range(1, 7), 2))


def inv(x):
    return pow(x, -1, P)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True)) % P


def add(a, b):
    return tuple((x + y) % P for x, y in zip(a, b, strict=True))


def unit(n, i):
    return tuple(int(k == i) for k in range(n))


I = [unit(14, j) for j in range(14)]
BLOCK = I[10:]


def kernel(rows, n):
    """Right kernel basis by exact forward elimination and back substitution."""
    pivots = {}
    for row in rows:
        check(len(row) == n, "matrix width")
        v = [x % P for x in row]
        for j in range(n):
            if v[j] == 0:
                continue
            if j not in pivots:
                c = inv(v[j])
                pivots[j] = [c * x % P for x in v]
                if len(pivots) == n:
                    return []
                break
            c = v[j]
            v = [(x - c * y) % P for x, y in zip(v, pivots[j], strict=True)]
    out = []
    for j in range(n):
        if j in pivots:
            continue
        v = list(unit(n, j))
        for i in sorted(pivots, reverse=True):
            v[i] = -dot(pivots[i], v) % P
        out.append(tuple(v))
    return out


def dual(rows):
    out = []
    for j in range(6):
        system = [list(v) + [-int(i == j)] for i, v in enumerate(rows)]
        (solution,) = kernel(system, 7)
        check(solution[-1] == 1, "singular frame")
        out.append(solution[:-1])
    check(
        all(dot(a, b) == int(i == j) for i, a in enumerate(rows) for j, b in enumerate(out)),
        "duality",
    )
    return out


def bracket_pencils(frame, side):
    """(base coefficient, slope as a linear functional of the 14 coordinates)."""
    table = {}
    for e in EDGES:
        i, j = e // 10 - 1, e % 10 - 1

        def minor(r, s):
            return (frame[r][i] * frame[s][j] - frame[r][j] * frame[s][i]) % P

        l = 4 * side

        def replace(r, k):
            return minor(k, l + 1) if r == 0 else minor(l, k)

        s = [0] * 14
        s[side] = minor(l, l + 1)
        for r, k in product(range(2), repeat=2):
            s[2 + 4 * side + 2 * r + k] = replace(r, 2 + k)
            s[10 + 2 * r + k] = (-replace(k, r) if side else replace(r, 4 + k)) % P
        table[e] = (s[side], tuple(s))
    return table


ANG = bracket_pencils(FRAME, 0)
SQ = bracket_pencils(dual(FRAME), 1)


def slopes():
    out = {e: ANG[e][1] for e in EDGES}
    out.update({-e: SQ[e][1] for e in EDGES})
    for j, edges in enumerate(TRIPLES, 1):
        out[j] = tuple(
            sum(ANG[e][0] * SQ[e][1][i] + ANG[e][1][i] * SQ[e][0] for e in edges) % P
            for i in range(14)
        )
    return out


LINEAR = slopes()


def quadrics(d, flat):
    """Both rank-one conditions, quadratic momentum, then chosen channels."""
    a, b = d[:2]
    u, v, c = d[2:6], d[6:10], d[10:]
    t = u[:2] + c[:2] + u[2:] + c[2:]
    w = v[:2] + c[::2] + v[2:] + c[1::2]
    m = [
        (s[i] * s[j + 4] - s[j] * s[i + 4]) % P
        for s in (t, w)
        for i, j in combinations(range(4), 2)
    ]
    m.extend(
        ((b - a) * c[2 * i + j] + dot(u[2 * i : 2 * i + 2], v[2 * j : 2 * j + 2])) % P
        for i, j in product(range(2), repeat=2)
    )
    for j in flat:
        m.append(sum(dot(LINEAR[e], d) * dot(LINEAR[-e], d) for e in TRIPLES[j - 1]) % P)
    return m


def polar(x, y, flat):
    return [
        (v - a - b) % P
        for v, a, b in zip(
            quadrics(add(x, y), flat), quadrics(x, flat), quadrics(y, flat), strict=True
        )
    ]


def permute_edge(e, legs):
    i, j = legs[e // 10 - 1], legs[e % 10 - 1]
    return (10 * i + j, 1) if i < j else (10 * j + i, -1)


GROUP = [
    (tuple((k + sign * i) % 6 + 1 for i in range(6)), swap)
    for k, sign, swap in product(range(6), (-1, 1), (False, True))
]


def action(legs, swap):
    m = {i: permute_edge(abs(i), legs)[0] * (-1 if (i < 0) ^ swap else 1) for i in BRACKETS}
    triples = [{1, 2, 3}, {3, 4, 5}, {1, 5, 6}]
    for j, s in enumerate(triples, 1):
        u = {legs[i - 1] for i in s}
        m[j] = next(k for k, t in enumerate(triples, 1) if t == u or t.isdisjoint(u))
    return m


def patterns():
    """Choose upper degrees summing to seven. A channel can use two slots."""
    group = [action(*g) for g in GROUP]
    seen = set()
    count = 0
    for ds in product(range(3), repeat=3):
        fixed = tuple(j for j, k in enumerate(ds, 1) if k == 0)
        flat = tuple(j for j, k in enumerate(ds, 1) if k < 2)
        for edges in combinations(BRACKETS, 5 + sum(ds)):
            count += 1
            eq = edges + fixed
            if (frozenset(eq), frozenset(flat)) in seen:
                continue
            seen.update((frozenset(g[i] for i in eq), frozenset(g[i] for i in flat)) for g in group)
            yield eq, flat
    check(count == len(seen) == 13311, "pattern cover")


@lru_cache(None)
def multisets(n, k):
    return tuple(combinations_with_replacement(range(n), k))


@lru_cache(None)
def multipliers(n):
    index = {v: i for i, v in enumerate(multisets(n, 4))}
    return [[index[tuple(sorted(t + w))] for t in multisets(n, 2)] for w in multisets(n, 2)]


def fourth_powers(rows, flat):
    """Eliminate linear equations. Multiply each remaining quadratic by all quadratics."""
    basis = kernel(rows, 14)
    n = len(basis)
    size = len(multisets(n, 4))
    if not n:
        return [], []
    polys = tuple(
        zip(
            *(
                quadrics(basis[i], flat) if i == j else polar(basis[i], basis[j], flat)
                for i, j in multisets(n, 2)
            ),
            strict=True,
        )
    )

    def equations():
        for idx in multipliers(n):
            for f in polys:
                if not any(f):
                    continue
                row = [0] * size
                for j, a in zip(idx, f, strict=True):
                    row[j] = a
                yield row

    return basis, kernel(equations(), size)


def from_power(basis, tensor, k):
    """Recover a projective point from its degree-k monomial values."""
    n = len(basis)
    values = dict(zip(multisets(n, k), tensor, strict=True))
    i = next(i for i in range(n) if values[(i,) * k])
    a = values[(i,) * k]
    point = [values[tuple(sorted((i,) * (k - 1) + (j,)))] * inv(a) % P for j in range(n)]
    check(
        all(a * prod(point[j] for j in t) % P == v for t, v in values.items()), "not a pure power"
    )
    return tuple(dot(c, point) for c in zip(*basis, strict=True))


def isolated(rows, flat, basis, powers):
    if len(powers) != 1:
        return False
    d = from_power(basis, powers[0], 4)
    check(not any(d[10:]) and not any(quadrics(d, flat)), "boundary point")
    jac = list(zip(*(polar(d, e, flat) for e in I), strict=True))
    # Do not impose the four extra boundary equations on this tangent.
    return len(kernel(rows + jac, 14)) == 1


def boundary_lower(eq):
    """A characteristic-zero lower bound for the pure square part on the slice."""
    edges = {-i for i in eq if i < 0}
    fixed = {i for i in eq if i in CHANNELS}
    if len(edges) + len(fixed) <= 2:
        return 2
    if len(edges) == 2 and len(fixed) == 1:
        # All constrained square edges lie in a single fixed three-leg channel.
        j = next(iter(fixed))
        triple = ({1, 2, 3}, {3, 4, 5}, {1, 5, 6})[j - 1]
        legs = {k for e in edges for k in divmod(e, 10)}
        if legs == triple or legs == set(range(1, 7)) - triple:
            return 1
    return 0


def mixed_points(rows, flat, basis, powers, pure):
    """All possible reduced mixed points, including over residue field extensions."""
    h = len(powers)
    if h == 1:
        check(pure == 0, "pure slot")
        candidates = [from_power(basis, powers[0], 4)]
    elif h == 2 and pure == 1:
        # In this case the pure square line fills one slot even before
        # specialization. Contracting by the first cross coordinate C_11
        # kills the pure tensor and leaves a single cubic power.
        n = len(basis)
        cubic = []
        for tensor in powers:
            val = dict(zip(multisets(n, 4), tensor, strict=True))
            cubic.append(
                [
                    sum(basis[j][10] * val[tuple(sorted((*m, j)))] for j in range(n)) % P
                    for m in multisets(n, 3)
                ]
            )
        check(len(kernel(zip(*cubic, strict=True), 2)) == 1, "contraction rank")
        candidates = [from_power(basis, next(v for v in cubic if any(v)), 3)]
    else:
        check(h == 2 and pure == 0, "unexpected slice dimension")
        # These two distinct projective solutions supply two independent
        # fourth powers. Their span contains no third projective fourth power.
        candidates = TWO
        check(not kernel(zip(*TWO, strict=True), 2), "coincident fourth powers")
    for d in candidates:
        check(
            any(d[10:]) and all(not dot(r, d) for r in rows) and not any(quadrics(d, flat)),
            "invalid slice direction",
        )
    return candidates


def at(d, t):
    def group(forms):
        return {e: (a + t * dot(v, d)) % P for e, (a, v) in forms.items()}

    return group(ANG), group(SQ)


def pole_roots(d, wanted):
    """Split all factors. The chosen examples have simple roots in the prime field."""
    roots = []
    for e in BRACKETS:
        s = dot(d, LINEAR[e])
        if s:
            f = (ANG if e > 0 else SQ)[abs(e)][0]
            roots.append(-f * inv(s) % P)
    for i, edges in enumerate(TRIPLES, 1):
        a = sum(dot(LINEAR[e], d) * dot(LINEAR[-e], d) for e in edges) % P
        b = dot(LINEAR[i], d)
        c = sum(ANG[e][0] * SQ[e][0] for e in edges) % P
        check(c != 0, "bad base channel")
        if a:
            disc = (b * b - 4 * a * c) % P
            s = pow(disc, (P + 1) // 4, P)
            check(s * s % P == disc, "quadratic must split in this witness")
            roots.extend((-b + v) * inv(2 * a) % P for v in (s, -s))
        elif b:
            roots.append(-c * inv(b) % P)
    check(len(roots) == len(set(roots)) == wanted and 0 not in roots, "pole set")
    for t in roots:
        *_, core, w = raw(*at(d, t))
        check(core * w % P == 0, "incorrect pole")
    return roots


def full_witness():
    check(not any(quadrics(FULL, ())), "invalid full line")
    check(any(FULL[10:]), "missing cross block")
    check(all(raw(*at(FULL, 0))[j] % P for j in (0, 3, 4, 5)), "base")
    for t in pole_roots(FULL, 18):
        a, b = at(FULL, t)
        u, v, j, s, core, _ = raw(a, b)
        eh = prod(a[e] if e > 0 else b[-e] for e in SPLIT if abs(e) > 3) * prod(
            sum(a[e] * b[e] for e in edges) for edges in TRIPLES[1:]
        )
        if core % P == 0:
            check(j % P != 0, "missing joint pole")
        if eh % P == 0:
            check(v % P != 0, "missing split pole")
        check(u * s % P != 0, "missing generic pole")
    print("Generic full line   simple poles 18   cancellations 0")


def observations(d, legs, swap):
    labels = {e: permute_edge(e, legs) for e in EDGES}

    def relabel(table):
        return {e: s * table[f] % P for e, (f, s) in labels.items()}

    for t in range(23):
        a, b = at(d, t)
        if swap:
            a, b = b, a
        u, _, _, s, _, _ = raw(relabel(a), relabel(b))
        yield u % P, s % P


def obstruction(d, roots, legs, swap):
    data = list(observations(d, legs, swap))
    check(data[0][1] != 0, "spurious base zero")
    good = [i for i, (_, s) in enumerate(data) if s][:9]
    check(len(good) == 9, "interpolation points")
    c = {i: data[i][0] * inv(data[i][1] * prod(i - j for j in good if i != j)) % P for i in good}

    def n(t):
        return sum(c[i] * prod(t - j for j in good if j != i) for i in good) % P

    if any((n(t) * s - u) % P for t, (u, s) in enumerate(data)):
        return "degree"
    values = {t: n(t) for t in roots}
    for l in roots:
        for i, j in combinations([r for r in roots if r != l], 2):
            other = [r for r in roots if r not in (l, i, j)]

            def fourth(t):
                return prod(t - r for r in other) % P

            check((values[i] * fourth(j) ** 2 - values[j] * fourth(i) ** 2) % P, "residue survivor")
    return "residue"


SPLIT = (34, 45, 56, 16, -16, -12, -23, -34, 2, 3)
JOINT = SPLIT + (23, -45, 1)


def joint_patterns():
    """Upper degree 3 for DEH, at most 1 of which is spent on EH."""
    edges = tuple(e for e in JOINT if abs(e) > 3)
    for ds in product(range(3), repeat=3):
        if sum(ds) > 3 or ds[1] + ds[2] > 1:
            continue
        fixed = tuple(j for j, k in enumerate(ds, 1) if k == 0)
        flat = tuple(j for j, k in enumerate(ds, 1) if k < 2)
        for moving in combinations(edges, 3 - sum(ds)):
            if sum(e in SPLIT for e in moving) + ds[1] + ds[2] <= 1:
                yield tuple(e for e in edges if e not in moving) + fixed, flat


def weights():
    """First five Taylor coefficients by interpolation at 0,...,20."""
    out = []
    for i in range(21):
        c = [1, 0, 0, 0, 0]
        for j in range(21):
            if j != i:
                c = [((c[k - 1] if k else 0) - j * c[k]) * inv(i - j) % P for k in range(5)]
        out.append(c)
    return list(zip(*out, strict=True))


WEIGHTS = weights()


@lru_cache(None)
def taylor(d):
    # EH f_123 = V/(D S). Degrees before division are at most 20 and 10.
    num, den = [], []
    for t in range(21):
        a, b = at(d, t)
        _, v, _, s, _, _ = raw(a, b)
        D = sum(a[e] * b[e] for e in TRIPLES[0]) * a[23] * b[45]
        num.append(v % P)
        den.append(D * s % P)
    z = [dot(w, den) for w in WEIGHTS]
    q = []
    for i, w in enumerate(WEIGHTS):
        q.append((dot(w, num) - sum(z[j] * q[i - j] for j in range(1, i + 1))) * inv(z[0]) % P)
    return tuple(q)


def cubic(d):
    return taylor(d)[3]


def cubic_constraints(basis, powers):
    # Polarize a cubic with multiplicity factors for repeated indices.
    n = len(basis)
    c = {}
    for m in multisets(n, 3):
        x, y, z = (basis[j] for j in m)
        mixed = (
            cubic(add(x, add(y, z)))
            - cubic(add(x, y))
            - cubic(add(x, z))
            - cubic(add(y, z))
            + cubic(x)
            + cubic(y)
            + cubic(z)
        )
        c[m] = mixed * inv(6 if m[0] == m[2] else 2 if len(set(m)) == 2 else 1) % P
    values = [dict(zip(multisets(n, 4), t, strict=True)) for t in powers]
    return [
        [sum(a * v[tuple(sorted((*m, j)))] for m, a in c.items()) % P for v in values]
        for j in range(n)
    ]


STATIONARY = (
    (1, 36344, 35232, 17418, 20165, 60704, 2158, 15117, 37414, 49744, 7629, 47013, 38437, 5680),
    (
        1,
        51817,
        21372,
        20263,
        57487,
        40822,
        33386,
        16479,
        16119,
        13822,
        48965,
        35806,
        16154,
        10480,
    ),
)


def stationary_split():
    # If EH is constant, all its factors are constant. The remaining
    # affine denominator permits a geometric tail in the Taylor series.
    basis, powers = fourth_powers([LINEAR[i] for i in SPLIT], (2, 3))
    check(len(powers) == 2, "stationary fourth powers")
    check(not kernel(zip(*STATIONARY, strict=True), 2), "stationary examples coincide")
    for d in STATIONARY:
        check(
            all(not dot(LINEAR[i], d) for i in SPLIT) and not any(quadrics(d, (2, 3))),
            "stationary line",
        )
        _, _, c2, c3, c4 = taylor(d)
        check(c4 == 0 and c3 != 0, "stationary coefficients")
        check((c3 * c3 - c2 * c4) % P != 0, "geometric tail")
    print("Stationary EH   two projective candidates   geometric tails 0")


def joint_test():
    for eq in combinations(JOINT, 10):
        check(not kernel(BLOCK + [LINEAR[i] for i in eq], 14), "joint boundary rank")
    print("Joint boundary after six freezes   full-rank tests 286")
    counts = Counter()
    for eq, flat in joint_patterns():
        basis, powers = fourth_powers([LINEAR[i] for i in eq], flat)
        counts[len(powers)] += 1
        if powers:
            check(
                not kernel(cubic_constraints(basis, powers), len(powers)), "joint cubic condition"
            )
    print(
        "Joint degree patterns",
        sum(counts.values()),
        "  fourth-power nullities",
        sorted(counts.items()),
    )
    print("  remaining nullity after cubic constraints 0")
    stationary_split()
    print("PASS  mul_div >= 10 in the joint tier.")


def alternating_samples(counts):
    for eq, flat in patterns():
        rows = [LINEAR[i] for i in eq]
        basis, powers = fourth_powers(rows + [H], flat)
        if not powers:
            counts["empty"] += 1
            continue
        b0, k0 = fourth_powers(rows + BLOCK, flat)
        if not k0:
            counts["misses"] += 1
            continue
        if isolated(rows, flat, b0, k0):
            counts["isolated"] += 1
            continue
        pure = boundary_lower(eq)
        check(pure <= len(powers), "boundary lower bound")
        if pure == len(powers):
            counts["pure"] += 1
            continue
        counts["residual"] += 1
        yield from mixed_points(rows + [H], flat, basis, powers, pure)


def main():
    check(P % 4 == 3 and all(P % i for i in range(2, isqrt(P) + 1)), "prime")
    full_witness()
    joint_test()
    for eq in combinations(BRACKETS + CHANNELS, 12):
        check(not kernel(BLOCK + [LINEAR[i] for i in eq], 14), "three-pole boundary")
    print("Boundary after seven freezes   full-rank tests 455")
    counts = Counter()
    tests = Counter()
    for d in alternating_samples(counts):
        roots = pole_roots(d, 7)
        for legs, swap in GROUP:
            tests[obstruction(d, roots, legs, swap)] += 1
    print("Degree patterns 13311   orbits", sum(counts.values()))
    print("  empty slice {empty}   misses boundary {misses}   isolated {isolated}".format(**counts))
    print("  pure slice {pure}   residual {residual}".format(**counts))
    print(
        "  relabelings",
        sum(tests.values()),
        "  degree failures",
        tests["degree"],
        "  residue failures",
        tests["residue"],
    )
    check(sum(counts.values()) == 624 and sum(tests.values()) == 240, "incomplete test")
    print("PASS  mul_div >= 10 in the alternating tier.")


if __name__ == "__main__":
    main()
