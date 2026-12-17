// The seven-parameter chart, the two sectors, and exact tangent samples.
#pragma once
#include "matrix.hpp"

namespace cert {
constexpr int N = 23;

// Angle and square edges occupy consecutive blocks in lexicographic order.
inline int edge(int i, int j) {
    if (i > j)
        std::swap(i, j);
    return pair_index(6, i - 1, j - 1);
}
inline bool gauge(int s, int i, int j) {
    return s == 0 ? (i == 1 || (i == 2 && j == 3)) : (i == 1 && j == 2);
}
inline int coord(int s, int i, int j) {
    if (i > j)
        std::swap(i, j);
    if (gauge(s, i, j))
        return -1;
    return s == 0 ? edge(i, j) - 6 : 9 + edge(i, j) - 1;
}

struct Jet {
    Entry val;
    array<Entry, 7> d{};
    Jet(int x = 0) : val(mod(x)) {}
    friend Jet operator+(const Jet &a, const Jet &b) {
        Jet z(a.val + b.val);
        for (int i = 0; i < 7; i++)
            z.d[i] = mod(a.d[i] + b.d[i]);
        return z;
    }
    friend Jet operator-(const Jet &a, const Jet &b) {
        Jet z(a.val - b.val);
        for (int i = 0; i < 7; i++)
            z.d[i] = mod(a.d[i] - b.d[i]);
        return z;
    }
    friend Jet operator*(const Jet &a, const Jet &b) {
        Jet z(a.val * b.val);
        for (int i = 0; i < 7; i++)
            z.d[i] = mod(a.d[i] * b.val + a.val * b.d[i]);
        return z;
    }
};
inline Jet fourth(Jet x) {
    Jet y = x * x;
    return y * y;
}
inline Jet dlog(Jet a) {
    Jet b = a * inverse(a.val);
    b.val = 0;
    return b;
}

enum class Sample { ordinary, pole, zero135, zero124 };

inline Mat sample(Sequence &sequence, Sample target) {
    for (int attempt = 0; attempt < 100000; attempt++) {
        array<Jet, 7> vars;
        for (int i = 0; i < 7; i++) {
            vars[i] = sequence.next();
            vars[i].d[i] = 1;
        }
        auto [x, y, v, a, b, c, d] = vars;
        array<Jet, 6> r{1, 0, 1, 1, 1, 1}, s{0, 1, 1, x, y, v};
        array<Jet, 6> w{0 - 1 - a - b, 0 - y - a - b * x, a, b, 1, 0};
        array<Jet, 6> h{0 - 1 - c - d, 0 - v - c - d * x, c, d, 0, 1};
        array<Jet, 15> ang, sq;
        bool ok = true;
        pairs(6, [&](int i, int j) {
            int k = pair_index(6, i, j);
            ang[k] = r[i] * s[j] - r[j] * s[i];
            sq[k] = w[i] * h[j] - w[j] * h[i];
            if (!ang[k].val || !sq[k].val)
                ok = false;
        });
        if (!ok)
            continue;
        auto A = [&](int label) { return ang[edge(label / 10, label % 10)]; };
        auto B = [&](int label) { return sq[edge(label / 10, label % 10)]; };
        auto g = [&](int label) { return A(label) * B(label); };
        Jet normal;
        int pivot = -1;
        if (target != Sample::ordinary) {
            Jet D = (g(12) + g(13) + g(23)) * A(23) * B(45);
            Jet E = (g(34) + g(35) + g(45)) * A(34) * A(45) * B(16) * B(12);
            Jet H = (g(15) + g(16) + g(56)) * A(16) * A(56) * B(23) * B(34);
            Jet X = A(12) * B(24) + A(13) * B(34);
            Jet Y = A(13) * B(16) + A(23) * B(26);
            Jet K = A(15) * B(12) + A(56) * B(26);
            Jet W = A(12) * B(56);
            Jet M = A(14) * B(16) + A(24) * B(26);
            Jet L = A(15) * B(35) + A(16) * B(36);
            Jet den = D * E * H * X * Y * K;
            Jet U = fourth(A(13) * B(46)) * E * H * K + fourth(A(35) * B(26)) * W * D * H * X +
                    fourth(A(15) * B(24)) * W * D * E * Y;
            Jet J = fourth(M) * D * H * X + W * W * W * E * H * K + fourth(L) * D * E * Y;
            if (target == Sample::pole) {
                if (den.val || !U.val || !J.val)
                    continue;
                normal = den;
            } else {
                normal = target == Sample::zero135 ? U : J;
                if (normal.val || !den.val)
                    continue;
            }
            for (int i = 0; i < 7; i++)
                if (normal.d[i]) {
                    pivot = i;
                    break;
                }
            if (pivot < 0)
                continue;
        }
        // Normalize angle ij by 1/(z_i z_j), and square ij by z_i z_j / b12.
        array<Jet, 6> z{1, 1, 1, x, y, v};
        array<Jet, N> forms;
        for (int t = 0; t < 2; t++)
            pairs(6, [&](int i, int j) {
                int k = coord(t, i + 1, j + 1);
                if (k < 0)
                    return;
                Jet offset = dlog(z[i]) + dlog(z[j]);
                int e = pair_index(6, i, j);
                forms[k] = t == 0 ? dlog(ang[e]) - offset : dlog(sq[e]) + offset - dlog(sq[0]);
            });
        Mat rows;
        for (int i = 0; i < 7; i++)
            if (i != pivot) {
                Row row(N);
                int slope = pivot < 0 ? 0 : normal.d[i] * inverse(normal.d[pivot]) % P;
                for (int j = 0; j < N; j++)
                    row[j] = mod(forms[j].d[i] - (pivot < 0 ? 0 : slope * forms[j].d[pivot]));
                rows.push_back(row);
            }
        return rows;
    }
    throw std::runtime_error("sample search exhausted");
}
} // namespace cert
