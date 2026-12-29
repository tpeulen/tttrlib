// fconv_per_cs_ad advances FCONV_AD_BLOCK lifetimes at once: each is a serial chain over
// the channels, and one at a time leaves the pipeline mostly empty. The result has to be
// the sum over the lifetimes, one by one, to a few ULP.
//
// Header-only, like its neighbours: nothing to link, runnable by hand.
//
//     c++ -std=c++17 -O2 -I modules/spectroscopy/decay/include \
//         -I modules/math/include -o t test/cpp/test_fconv_interleave.cpp && ./t
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "DecayConvolution.h"

static int failures = 0;

static void check(bool ok, const char *what, double detail) {
    std::printf("  %-4s  %-56s (%.3g)\n", ok ? "ok" : "FAIL", what, detail);
    if (!ok) failures++;
}

static const int N = 512;
static const double DT = 0.032;
static const double PERIOD = 1000.0 / 80.0;

static std::vector<double> irf() {
    std::vector<double> lamp(N);
    double total = 0.0;
    for (int i = 0; i < N; i++) {
        const double t = i * DT, z = (t - 1.0) / 0.08;
        lamp[i] = std::exp(-0.5 * z * z);
        total += lamp[i];
    }
    for (int i = 0; i < N; i++) lamp[i] /= total;
    return lamp;
}

// A spectrum whose lifetimes span the range a distance distribution produces:
// a donor at ~4 ns down to a strongly quenched 0.1 ns.
static std::vector<double> spectrum(int numexp) {
    std::vector<double> x(2 * numexp);
    for (int k = 0; k < numexp; k++) {
        x[2 * k] = (1.0 + 0.3 * std::sin((double)k)) / numexp;
        x[2 * k + 1] = 0.1 + 3.9 * (k + 1.0) / numexp;
    }
    return x;
}

int main() {
    const std::vector<double> lamp = irf();

    std::printf("together vs one by one, block = %d\n", FCONV_AD_BLOCK);
    for (int numexp : {1, 2, 3, 4, 5, 7, 8, 9, 16, 17, 53, 97}) {
        const std::vector<double> x = spectrum(numexp);
        std::vector<double> a(N, 0.0), b(N, 0.0);
        for (int k = 0; k < numexp; k++) {
            fconv_per_cs_ad<double>(b.data(), x.data() + 2 * k, lamp.data(), 1,
                                    N - 1, N, PERIOD, N - 1, DT);
            for (int i = 0; i < N; i++) a[i] += b[i];
        }
        fconv_per_cs_ad<double>(b.data(), x.data(), lamp.data(), numexp,
                                N - 1, N, PERIOD, N - 1, DT);
        double peak = 0.0, worst = 0.0;
        for (int i = 0; i < N; i++) peak = std::max(peak, std::fabs(a[i]));
        for (int i = 0; i < N; i++) worst = std::max(worst, std::fabs(a[i] - b[i]));
        const double rel = peak > 0.0 ? worst / peak : worst;

        char what[96];
        std::snprintf(what, sizeof what, "numexp %d: agrees to a few ULP", numexp);
        // 1e-13 is two orders inside the tightest tolerance any caller pins a curve at.
        check(rel < 1e-13, what, rel);
        // The curve must not be empty, or the comparison above is vacuous --
        // the failure mode a padding lane could produce is *everything* zero.
        if (peak <= 0.0) check(false, "the reference curve is not identically zero", peak);
    }

    // A block boundary is where a padding lane would show up, so the counts
    // either side of one are checked above (7/8/9, 16/17). This pins the
    // reason: padding lanes must contribute exactly nothing, so appending
    // zero-amplitude species must not change the answer at all.
    {
        const int numexp = 5;
        std::vector<double> x = spectrum(numexp);
        std::vector<double> padded = x;
        for (int k = 0; k < 3; k++) {          // three lanes of nothing
            padded.push_back(0.0);              // amplitude
            padded.push_back(2.0);              // a real lifetime, zero weight
        }
        std::vector<double> a(N, 0.0), b(N, 0.0);
        fconv_per_cs_ad<double>(a.data(), x.data(), lamp.data(), numexp,
                                N - 1, N, PERIOD, N - 1, DT);
        fconv_per_cs_ad<double>(b.data(), padded.data(), lamp.data(), numexp + 3,
                                N - 1, N, PERIOD, N - 1, DT);
        double worst = 0.0, peak = 0.0;
        for (int i = 0; i < N; i++) peak = std::max(peak, std::fabs(a[i]));
        for (int i = 0; i < N; i++) worst = std::max(worst, std::fabs(a[i] - b[i]));
        check(worst / peak < 1e-13,
              "zero-amplitude species change nothing", worst / peak);
    }

    std::printf(failures ? "\n%d check(s) FAILED\n" : "\nall checks passed\n",
                failures);
    return failures ? 1 : 0;
}
