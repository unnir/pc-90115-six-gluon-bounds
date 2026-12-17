"""Three benchmark formulas and shared notation. See Section 2 of the paper."""

# An edge ij has label 10*i + j. Labels 1, 2 and 3 denote A, B and C.
ADJACENT = (12, 23, 34, 45, 56, 16)
TRIPLES = ((12, 13, 23), (34, 35, 45), (15, 16, 56))


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def raw(a, b):
    """Return U, V, J, XYK, DEH, W in the notation of the paper."""
    A, B, C = (sum(a[e] * b[e] for e in edges) for edges in TRIPLES)
    D = A * a[23] * b[45]
    E = B * a[34] * a[45] * b[16] * b[12]
    H = C * a[16] * a[56] * b[23] * b[34]
    X = a[12] * b[24] + a[13] * b[34]
    Y = a[13] * b[16] + a[23] * b[26]
    K = a[15] * b[12] + a[56] * b[26]
    M = a[14] * b[16] + a[24] * b[26]
    L = a[15] * b[35] + a[16] * b[36]
    W = a[12] * b[56]
    U = (
        (a[13] * b[46]) ** 4 * E * H * K
        + (a[35] * b[26]) ** 4 * W * D * H * X
        + (a[15] * b[24]) ** 4 * W * D * E * Y
    )
    V = (X**3 * E + Y**3 * H) * D * X * Y
    J = M**4 * D * H * X + W**3 * E * H * K + L**4 * D * E * Y
    return U, V, J, X * Y * K, D * E * H, W
