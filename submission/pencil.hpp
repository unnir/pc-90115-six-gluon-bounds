// An alternating map on dimension 23 and a certificate that the kernel
// contains no pencil of simple bivectors.
#pragma once
#include "forms.hpp"

namespace cert {

// Restrict the Pluecker quadrics of Gr(2,23) to the columns of basis.
// Return a basis of symmetric matrices in their common linear kernel.
inline Mat quadratic_test(const Mat &basis) {
    int n = width(basis);
    check(height(basis) == N * (N - 1) / 2 && n == 33, "bivector kernel dimensions");
    Echelon eq(n * (n + 1) / 2);
    auto entry = [&](int i, int j) -> const Row & { return basis[pair_index(N, i, j)]; };
    for (Mask mask : sets(N, 4)) {
        auto s = members(mask);
        int i = s[0], j = s[1], k = s[2], l = s[3];
        const Row &a = entry(i, j), &b = entry(k, l), &c = entry(i, k), &d = entry(j, l),
                  &e = entry(i, l), &f = entry(j, k);
        Row row(n * (n + 1) / 2);
        for (int p = 0; p < n; p++)
            for (int q = p; q < n; q++) {
                auto product = [&](const Row &u, const Row &v) {
                    return u[p] * v[q] + (p == q ? 0 : u[q] * v[p]);
                };
                row[sym_index(n, p, q)] = mod(product(a, b) - product(c, d) + product(e, f));
            }
        eq.insert(row);
    }
    cout << "  restricted quadrics   rank " << eq.rank() << "   symmetric kernel "
         << n * (n + 1) / 2 - eq.rank() << '\n';
    return eq.kernel();
}

inline void no_pencil(const Mat &bivectors) {
    Mat s = quadratic_test(bivectors);
    int n = width(bivectors), d = width(s);
    check(d == 44, "symmetric kernel");
    // T[i,j,k] = sum_b H[i,b] S_b[j,k]. Each slice is symmetric.
    // Impose T[i,j,k] = T[j,i,k] for every i<j and all k.
    Echelon constraints(n * d);
    pairs(n, [&](int i, int j) {
        for (int k = 0; k < n; k++) {
            Row row(n * d);
            for (int b = 0; b < d; b++) {
                row[i * d + b] = s[sym_index(n, j, k)][b];
                row[j * d + b] = mod(-s[sym_index(n, i, k)][b]);
            }
            constraints.insert(row);
        }
    });
    Mat h = constraints.kernel();
    cout << "  cubic symmetry   rank " << constraints.rank() << "   symmetric tensors " << width(h)
         << '\n';
    check(width(h) == 44, "cubic kernel");
    // If a nonzero simple bivector with coordinates y lies in the chosen
    // hyperplane, y tensor y tensor y lies in the contraction kernel.
    Sequence seq(8857);
    for (int trial = 0; trial < 100; trial++) {
        Row covector(n);
        for (Entry &x : covector)
            x = seq.next();
        Mat contraction = zeros(d, width(h));
        for (int b = 0; b < d; b++)
            for (int k = 0; k < width(h); k++) {
                int t = 0;
                for (int i = 0; i < n; i++)
                    t += covector[i] * h[i * d + b][k];
                contraction[b][k] = mod(t);
            }
        if (rank(contraction) == width(h)) {
            cout << "  injective contraction   rank " << width(h) << "   covector";
            for (Entry c : covector)
                cout << " " << int(c);
            cout << '\n';
            return;
        }
    }
    throw std::runtime_error("injective contraction not found");
}

// Let t be the flattened evaluation of B(k,w). Directions in im(G) give an
// alternating map on V/ker(G). The three complementary coordinates are
// projected to coker B(im(G),V) and enumerated projectively.
inline void pole_quotient(const Mat &t, const Mat &g) {
    check(height(g) == 25 && width(g) == N && rank(g) == 22, "map G");
    const int r = 22;
    Echelon eg(g);
    auto ids = eg.indices(true);
    Mat small = columns(g, ids);
    Mat extended = join(small, identity(25));
    Mat change = columns(extended, Echelon(extended).indices(true));
    Mat lifted = transpose(change);
    Mat line = eg.kernel();
    check(width(line) == 1, "kernel line");
    vector<Mat> b;
    for (const Row &u : lifted)
        b.push_back(combine(t, u));
    int count = r * (r - 1) / 2;
    Mat joint = zeros(height(t), count + 3 * N);
    for (int m = 0; m < height(t); m++) {
        for (int i = 0; i < r; i++) {
            int val = 0;
            for (int j = 0; j < N; j++)
                val += b[i][m][j] * line[j][0];
            check(mod(val) == 0, "kernel line not annihilated");
            check(!b[i][m][ids[i]], "diagonal not zero");
            for (int j = i + 1; j < r; j++) {
                check(!mod(b[i][m][ids[j]] + b[j][m][ids[i]]), "skew symmetry");
                joint[m][pair_index(r, i, j)] = b[i][m][ids[j]];
            }
        }
        for (int j = 0; j < 3; j++)
            std::copy(b[r + j][m].begin(), b[r + j][m].end(), joint[m].begin() + count + j * N);
    }
    Echelon rowspace(joint);
    Mat reduced = rowspace.basis();
    Mat quotient;
    for (const Row &row : reduced) {
        if (std::all_of(row.begin(), row.begin() + count, [](Entry x) { return x == 0; }))
            quotient.emplace_back(row.begin() + count, row.end());
    }
    check(height(reduced) == 259 && height(quotient) == 51, "projection rank");
    cout << "  map G   rank 22   alternating image 208   quotient 51\n";
    array<int, N + 1> histogram{};
    Row exceptional;
    auto inspect = [&](Row z) {
        int nullity = N - rank(combine(quotient, z));
        histogram[nullity]++;
        if (nullity >= 4) {
            check(exceptional.empty(), "extra exceptional class");
            exceptional = z;
        }
    };
    for (int i = 0; i < P; i++) {
        for (int j = 0; j < P; j++)
            inspect({1, Entry(i), Entry(j)});
        inspect({0, 1, Entry(i)});
    }
    inspect({0, 0, 1});
    check(histogram[2] == 9999 && histogram[3] == 303 && histogram[11] == 1, "quotient histogram");
    cout << "  10303 projective classes   nullities 2,3,11   counts 9999,303,1\n";
    Mat h = multiply(columns(change, {22, 23, 24}), transpose(Mat{exceptional}));
    Mat last = combine(t, transpose(h).front());
    check(is_zero(multiply(last, line)), "exception must annihilate the kernel line");
    // Add e as the last basis vector, with C(e,v)=B(h,v).
    Mat c = zeros(height(t), N * (N - 1) / 2);
    for (int m = 0; m < height(t); m++) {
        for (int i = 0; i < r; i++) {
            for (int j = i + 1; j < r; j++)
                c[m][pair_index(N, i, j)] = b[i][m][ids[j]];
            c[m][pair_index(N, i, r)] = mod(-last[m][ids[i]]);
        }
    }
    Mat e = kernel(c);
    check(is_zero(multiply(c, e)) && rank(e) == 33, "extended alternating kernel");
    cout << "  extended alternating map   columns " << width(c) << "   kernel " << width(e) << '\n';
    no_pencil(e);
}

inline void pole_test(const Compound &c4) {
    Compound c3(3);
    Mat q = restrictions(c3, Sample::pole, 110, 716);
    Mat k = restrictions(c4, Sample::pole, 400, 117);
    check(width(q) == 1 && width(k) == 25, "pole kernels");
    Echelon eq(25 + N), tests(25 * N);
    Sequence seq(501);
    for (int i = 0; i < 120; i++) {
        Mat x = sample(seq, Sample::ordinary);
        Mat theta = multiply(c3(x), q);
        Mat four = multiply(c4(x), k);
        eq.insert(join(four, wedges(3, theta, x)));
        tests.insert(wedges(4, four, x));
    }
    check(eq.rank() == 25 && tests.rank() == 259, "ordinary evaluation rank");
    Mat all = eq.kernel();
    // With left pivots in the first 25 positions, the final 23 rows of
    // this kernel must form I. The first 25 rows solve A G = -S.
    check(Mat(all.begin() + 25, all.end()) == identity(N), "pivot block");
    Mat g(all.begin(), all.begin() + 25);
    pole_quotient(tests.basis(), g);
}
} // namespace cert
