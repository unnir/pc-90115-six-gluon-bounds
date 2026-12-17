// Exact row operations over F_101. SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cert {
using std::array;
using std::cout;
using std::string;
using std::vector;

inline void check(bool ok, const string &what) {
    if (!ok)
        throw std::runtime_error(what);
}
constexpr int P = 101;
using Entry = std::uint8_t;
using Row = vector<Entry>;
using Mat = vector<Row>;

inline Entry mod(int x) { return Entry((x % P + P) % P); }
inline Entry inverse(int a) {
    for (int i = 1; i < P; i++)
        if (i * a % P == 1)
            return Entry(i);
    throw std::runtime_error("noninvertible residue");
}

inline int height(const Mat &a) { return int(a.size()); }
inline int width(const Mat &a) { return a.empty() ? 0 : int(a.front().size()); }
inline Mat zeros(int n, int m) { return Mat(n, Row(m)); }
inline Mat identity(int n) {
    Mat a = zeros(n, n);
    for (int i = 0; i < n; i++)
        a[i][i] = 1;
    return a;
}
inline Mat transpose(const Mat &a) {
    Mat b = zeros(width(a), height(a));
    for (int i = 0; i < height(a); i++)
        for (int j = 0; j < width(a); j++)
            b[j][i] = a[i][j];
    return b;
}
inline Mat join(Mat a, const Mat &b) {
    check(height(a) == height(b), "join height");
    for (int i = 0; i < height(a); i++)
        a[i].insert(a[i].end(), b[i].begin(), b[i].end());
    return a;
}
inline vector<int> range(int start, int end) {
    vector<int> v(end - start);
    std::iota(v.begin(), v.end(), start);
    return v;
}
inline Mat columns(const Mat &a, const vector<int> &ids) {
    Mat b = zeros(height(a), int(ids.size()));
    for (int i = 0; i < height(a); i++)
        for (int j = 0; j < int(ids.size()); j++)
            b[i][j] = a[i][ids[j]];
    return b;
}
inline Mat multiply(const Mat &a, const Mat &b) {
    check(width(a) == height(b) && width(a) <= 20000, "matrix product dimensions");
    Mat c = zeros(height(a), width(b));
    vector<unsigned> row(width(b));
    for (int i = 0; i < height(a); i++) {
        std::fill(row.begin(), row.end(), 0);
        for (int k = 0; k < width(a); k++) {
            unsigned s = a[i][k];
            for (int j = 0; j < width(b); j++)
                row[j] += s * b[k][j];
        }
        for (int j = 0; j < width(b); j++)
            c[i][j] = Entry(row[j] % P);
    }
    return c;
}
inline bool is_zero(const Mat &a) {
    for (const Row &r : a)
        for (Entry x : r)
            if (x)
                return false;
    return true;
}

// Store one normalized row per pivot. In insert, each cell starts below 101
// and receives at most 20000 increments, each at most 100*100.
class Echelon {
    int n_;
    Mat rows_;
    vector<unsigned> work_;
    int rank_ = 0;

  public:
    explicit Echelon(int n) : n_(n), rows_(n), work_(n) {
        check(n <= 20000, "echelon width exceeds arithmetic bound");
    }
    explicit Echelon(const Mat &a) : Echelon(width(a)) { insert(a); }
    int rank() const { return rank_; }
    void insert(const Row &r) {
        check(int(r.size()) == n_, "row width");
        if (rank_ == n_)
            return;
        std::copy(r.begin(), r.end(), work_.begin());
        for (int k = 0; k < n_; k++) {
            unsigned v = work_[k] % P;
            if (v == 0)
                continue;
            Row &b = rows_[k];
            if (b.empty()) {
                b.resize(n_);
                unsigned t = inverse(int(v));
                for (int j = k; j < n_; j++)
                    b[j] = Entry((work_[j] % P) * t % P);
                rank_++;
                return;
            }
            unsigned t = P - v;
            unsigned *dst = work_.data();
            const Entry *src = b.data();
            const int end = n_;
            for (int j = k + 1; j < end; j++)
                dst[j] += t * src[j];
        }
    }
    void insert(const Mat &a) {
        for (const auto &r : a)
            insert(r);
    }
    vector<int> indices(bool pivots) const {
        vector<int> v;
        for (int j = 0; j < n_; j++)
            if (rows_[j].empty() != pivots)
                v.push_back(j);
        return v;
    }
    Mat basis() const {
        Mat b;
        for (const Row &r : rows_)
            if (!r.empty())
                b.push_back(r);
        return b;
    }
    // Columns form a basis for the right kernel.
    Mat kernel() const {
        int d = n_ - rank_;
        Mat x = zeros(n_, d);
        vector<unsigned> buf(d);
        int k = d;
        for (int i = n_ - 1; i >= 0; i--) {
            const Row &r = rows_[i];
            if (r.empty()) {
                x[i][--k] = 1;
                continue;
            }
            std::fill(buf.begin(), buf.end(), 0);
            for (int j = i + 1; j < n_; j++)
                if (r[j]) {
                    unsigned a = r[j];
                    for (int l = 0; l < d; l++)
                        buf[l] += a * x[j][l];
                }
            for (int l = 0; l < d; l++)
                x[i][l] = mod(-int(buf[l]));
        }
        check(k == 0, "kernel dimension");
        return x;
    }
};
inline int rank(const Mat &a) { return Echelon(a).rank(); }
inline Mat kernel(const Mat &a) { return Echelon(a).kernel(); }

template <class Func> void pairs(int n, Func fn) {
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            fn(i, j);
}
inline int pair_index(int n, int i, int j) { return i * (2 * n - i - 1) / 2 + j - i - 1; }
inline int sym_index(int n, int i, int j) {
    if (i > j)
        std::swap(i, j);
    return pair_index(n + 1, i, j + 1);
}

// The random generator only orders the finite witnesses. Every accepted
// witness is tested independently. The 32-bit arithmetic here wraps by design.
class Sequence {
    std::uint32_t x_;

  public:
    explicit Sequence(std::uint32_t x) : x_(x) {}
    Entry next() {
        x_ ^= x_ << 13;
        x_ ^= x_ >> 17;
        x_ ^= x_ << 5;
        return Entry(x_ % P);
    }
};
} // namespace cert
