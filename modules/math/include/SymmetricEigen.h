// SPDX-License-Identifier: MIT
#ifndef TTTRLIB_SYMMETRICEIGEN_H
#define TTTRLIB_SYMMETRICEIGEN_H

/// Eigenvalues and orthonormal eigenvectors of a real symmetric matrix.
///
/// Householder reduction to tridiagonal form, then QR steps with Wilkinson's
/// shift (Golub & Van Loan, Matrix Computations, chapter 8.3). O(n^3). The
/// inverse of the eigenvector matrix is its transpose, so nothing has to be
/// inverted, and equal eigenvalues are no problem.

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace tttrlib {

/// @param a       n*n symmetric matrix, row-major. On return row k holds the
///                eigenvector of values[k].
/// @param n       matrix dimension
/// @param values  output: the n eigenvalues, in no special order
/// @return        false if the matrix is not finite or the steps do not converge
inline bool symmetric_eigen(std::vector<double>& a, int n, std::vector<double>& values) {
    for (double x : a) if (!std::isfinite(x)) return false;
    const auto at = [n](int i, int j) { return static_cast<size_t>(i) * n + j; };

    std::vector<double> basis(a.size(), 0.0);
    for (int i = 0; i < n; ++i) basis[at(i, i)] = 1.0;
    std::vector<double> off(static_cast<size_t>(std::max(n, 1)), 0.0);
    std::vector<double> v(n), w(n), mix(n);

    // One reflection per column clears everything below the subdiagonal.
    for (int k = 0; k + 1 < n; ++k) {
        double below = 0.0;
        for (int i = k + 2; i < n; ++i) below += a[at(i, k)] * a[at(i, k)];
        const double head = a[at(k + 1, k)];
        if (below == 0.0) { off[k] = head; continue; }
        const double length = std::sqrt(head * head + below);
        off[k] = head > 0.0 ? -length : length;
        for (int i = k + 1; i < n; ++i) v[i] = a[at(i, k)];
        v[k + 1] -= off[k];
        const double beta = 2.0 / (v[k + 1] * v[k + 1] + below);

        // A <- H A H on the trailing block, as a rank-two update
        double vw = 0.0;
        for (int i = k + 1; i < n; ++i) {
            double sum = 0.0;
            for (int j = k + 1; j < n; ++j) sum += a[at(i, j)] * v[j];
            w[i] = beta * sum;
            vw += v[i] * w[i];
        }
        for (int i = k + 1; i < n; ++i) w[i] -= 0.5 * beta * vw * v[i];
        for (int i = k + 1; i < n; ++i)
            for (int j = k + 1; j < n; ++j)
                a[at(i, j)] -= v[i] * w[j] + w[i] * v[j];

        std::fill(mix.begin(), mix.end(), 0.0);
        for (int i = k + 1; i < n; ++i)
            for (int j = 0; j < n; ++j) mix[j] += v[i] * basis[at(i, j)];
        for (int i = k + 1; i < n; ++i)
            for (int j = 0; j < n; ++j) basis[at(i, j)] -= beta * v[i] * mix[j];
    }

    values.resize(n);
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        values[i] = a[at(i, i)];
        norm = std::max(norm, std::abs(values[i]) + std::abs(off[i]));
    }
    const double small = std::numeric_limits<double>::epsilon() * norm;

    int budget = 60 * n;
    for (int last = n - 1; last > 0;) {
        if (std::abs(off[last - 1]) <= small) { off[--last] = 0.0; continue; }
        if (budget-- == 0) return false;
        int first = last - 1;
        while (first > 0 && std::abs(off[first - 1]) > small) --first;

        const double half = 0.5 * (values[last - 1] - values[last]);
        const double coupling = off[last - 1];
        const double shift = values[last]
            - coupling * coupling / (half + std::copysign(std::hypot(half, coupling), half));
        double x = values[first] - shift, z = off[first];
        for (int k = first; k < last; ++k) {
            const double r = std::hypot(x, z);
            const double c = r > 0.0 ? x / r : 1.0, s = r > 0.0 ? z / r : 0.0;
            if (k > first) off[k - 1] = r;
            const double p = values[k], q = values[k + 1], e = off[k];
            values[k] = c * c * p + 2.0 * c * s * e + s * s * q;
            values[k + 1] = s * s * p - 2.0 * c * s * e + c * c * q;
            off[k] = c * s * (q - p) + (c * c - s * s) * e;
            if (k + 1 < last) {
                x = off[k];
                z = s * off[k + 1];
                off[k + 1] *= c;
            }
            double* upper = &basis[at(k, 0)];
            double* lower = &basis[at(k + 1, 0)];
            for (int j = 0; j < n; ++j) {
                const double u = upper[j], l = lower[j];
                upper[j] = c * u + s * l;
                lower[j] = c * l - s * u;
            }
        }
    }
    a.swap(basis);
    return true;
}

} // namespace tttrlib

#endif // TTTRLIB_SYMMETRICEIGEN_H
