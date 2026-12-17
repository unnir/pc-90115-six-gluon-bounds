// Relations between the logarithmic forms and their evaluation on samples.
#pragma once
#include "chart.hpp"
#include <map>

namespace cert {
using Mask = unsigned;
inline Mask bit(int i) { return 1u << i; }
inline int bit_index(Mask v) {
    int i = 0;
    while (v > 1) {
        v >>= 1;
        ++i;
    }
    return i;
}
inline int parity(Mask v) {
    int s = 1;
    while (v) {
        s = -s;
        v &= v - 1;
    }
    return s;
}

inline vector<Mask> sets(int n, int k) {
    vector<Mask> m;
    if (k == 0)
        return {0};
    for (Mask v = bit(k) - 1; v < bit(n);) {
        m.push_back(v);
        Mask low = v & -v, next = v + low;
        v = next + (((v ^ next) / low) >> 2);
    }
    return m;
}
inline vector<int> members(Mask m) {
    vector<int> v;
    for (; m; m &= m - 1)
        v.push_back(bit_index(m & -m));
    return v;
}

using Sparse = std::map<Mask, int>;
inline Sparse left_wedge(const Sparse &a, const Sparse &b) {
    Sparse out;
    for (auto [i, u] : a)
        for (auto [j, v] : b) {
            if (i & j)
                continue;
            int s = 1;
            for (Mask b = i; b; b &= b - 1)
                s *= parity(j & ((b & -b) - 1));
            out[i | j] += s * u * v;
        }
    return out;
}
inline Sparse term(int s, int i, int j, int t, int l, int m) {
    Sparse a;
    int x = coord(s, i, j), y = coord(t, l, m);
    if (x >= 0)
        a[bit(x)]++;
    if (y >= 0)
        a[bit(y)]++;
    return a;
}
inline vector<Mask> spanning_forms(int degree) {
    auto all = sets(N, degree);
    std::map<Mask, int> pos;
    for (int i = 0; i < int(all.size()); i++)
        pos[all[i]] = i;
    Echelon eq(int(all.size()));
    auto relation = [&](const vector<Sparse> &terms) {
        if (int(terms.size()) - 1 > degree)
            return;
        Sparse p{{0, 1}};
        for (int i = 1; i < int(terms.size()); i++) {
            Sparse v = terms[i];
            for (auto [j, c] : terms[0])
                v[j] -= c;
            p = left_wedge(v, p);
        }
        for (Mask m : sets(N, degree + 1 - int(terms.size()))) {
            Row r(all.size());
            for (auto [j, c] : left_wedge({{m, 1}}, p))
                r[pos.at(j)] = mod(c);
            eq.insert(r);
        }
    };
    for (int t = 0; t < 2; t++)
        for (Mask m : sets(6, 4)) {
            auto v = members(m);
            int i = v[0] + 1, j = v[1] + 1, k = v[2] + 1, l = v[3] + 1;
            relation({term(t, i, j, t, k, l), term(t, i, k, t, j, l), term(t, i, l, t, j, k)});
        }
    for (int i = 1; i <= 6; i++)
        for (int j = 1; j <= 6; j++) {
            vector<Sparse> r;
            for (int k = 1; k <= 6; k++)
                if (k != i && k != j)
                    r.push_back(term(0, i, k, 1, k, j));
            relation(r);
        }
    vector<Mask> span;
    for (int i : eq.indices(false))
        span.push_back(all[i]);
    cout << "degree " << degree << "   columns " << all.size() << "   relation rank " << eq.rank()
         << "   retained " << span.size() << '\n';
    return span;
}

inline int det3(const Row &a, const Row &b, const Row &c, int i, int j, int k) {
    return a[i] * (b[j] * c[k] - b[k] * c[j]) - a[j] * (b[i] * c[k] - b[k] * c[i]) +
           a[k] * (b[i] * c[j] - b[j] * c[i]);
}
struct Compound {
    int degree;
    vector<array<int, 4>> cols;
    explicit Compound(int k) : degree(k) {
        for (Mask m : spanning_forms(k)) {
            auto indices = members(m);
            indices.resize(4);
            cols.push_back({indices[0], indices[1], indices[2], indices[3]});
        }
    }
    int size() const { return int(cols.size()); }
    Mat operator()(const Mat &x) const {
        Mat out;
        for (Mask m : sets(height(x), degree)) {
            auto v = members(m);
            const Row &a = x[v[0]], &b = x[v[1]], &c = x[v[2]];
            Row r(size());
            if (degree == 3) {
                for (int t = 0; t < size(); t++) {
                    auto [i, j, k, l] = cols[t];
                    r[t] = mod(det3(a, b, c, i, j, k));
                }
            } else {
                const Row &d = x[v[3]];
                // Four products of entries below 101 sum with signs in
                // the determinant. Reduce three-minors first to bound int.
                for (int t = 0; t < size(); t++) {
                    auto [i, j, k, l] = cols[t];
                    r[t] = mod(
                        a[i] * mod(det3(b, c, d, j, k, l)) - a[j] * mod(det3(b, c, d, i, k, l)) +
                        a[k] * mod(det3(b, c, d, i, j, l)) - a[l] * mod(det3(b, c, d, i, j, k)));
                }
            }
            out.push_back(std::move(r));
        }
        return out;
    }
};
inline Mat restrictions(const Compound &c, Sample s, int count, unsigned seed) {
    Sequence seq(seed);
    Echelon e(c.size());
    for (int i = 0; i < count; i++)
        e.insert(c(sample(seq, s)));
    cout << "  restrictions on " << count << " samples   rank " << e.rank() << "   kernel "
         << c.size() - e.rank() << '\n';
    return e.kernel();
}

// For each input k-form and each input one-form, evaluate the exterior
// product with the one-form on the left. Columns are grouped by k-form.
inline Mat wedges(int k, const Mat &forms, const Mat &ones) {
    auto a = sets(7, k);
    auto b = sets(7, k + 1);
    check(height(forms) == int(a.size()) && height(ones) == 7, "wedge dimensions");
    Mat t = zeros(int(b.size()), width(forms) * width(ones));
    for (int l = 0; l < int(b.size()); l++) {
        int s = 1;
        for (int i : members(b[l])) {
            int j = int(std::find(a.begin(), a.end(), b[l] ^ bit(i)) - a.begin());
            for (int r = 0; r < width(forms); r++)
                for (int h = 0; h < width(ones); h++) {
                    Entry &value = t[l][r * width(ones) + h];
                    value = mod(value + s * ones[i][h] * forms[j][r]);
                }
            s = -s;
        }
    }
    return t;
}
inline Mat annihilator_test(const Compound &c4, const Mat &k, int count, unsigned seed) {
    Echelon t(width(k) * N);
    Sequence seq(seed);
    for (int h = 0; h < count; h++) {
        Mat x = sample(seq, Sample::ordinary);
        Mat forms = multiply(c4(x), k);
        t.insert(wedges(4, forms, x));
    }
    return t.basis();
}
inline Mat combine(const Mat &t, const Row &z) {
    check(width(t) == int(z.size()) * N, "coefficient length");
    Mat u = zeros(height(t), N);
    for (int i = 0; i < height(t); i++)
        for (int j = 0; j < N; j++) {
            int s = 0;
            for (int r = 0; r < int(z.size()); r++)
                s += t[i][N * r + j] * z[r];
            u[i][j] = mod(s);
        }
    return u;
}
inline void zero_test(const Compound &c4, Sample target, unsigned seed) {
    Mat k = restrictions(c4, target, 400, seed);
    check(width(k) == 2, "zero-locus restriction kernel");
    Mat t = annihilator_test(c4, k, 50, seed + 7);
    int worst = 0;
    for (int a = 0; a <= P; a++) {
        Row z = a == P ? Row{0, 1} : Row{1, Entry(a)};
        worst = std::max(worst, N - rank(combine(t, z)));
    }
    cout << "  102 projective vectors   maximum annihilator dimension " << worst << '\n';
    check(worst < 4, "four independent annihilators still possible");
}
} // namespace cert
