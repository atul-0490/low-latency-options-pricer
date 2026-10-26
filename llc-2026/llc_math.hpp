#pragma once

#include <cmath>

// Shared Black–Scholes helpers. Included by the solution and by the numerical tests.
namespace llc {

constexpr double kRate = 0.04;
constexpr double kMinSigma = 1e-4;
constexpr double kReexpand = 0.02;

constexpr double kCdfLo = -9.0;
constexpr double kCdfHi = 9.0;
constexpr double kCdfScale = 128.0;
constexpr double kCdfStep = 1.0 / kCdfScale;
constexpr int kCdfSize = static_cast<int>((kCdfHi - kCdfLo) * kCdfScale) + 1;
constexpr double kInvSqrt2Pi = 0.39894228040143267794;

struct CdfNode {
    double cdf;
    double pdf;
};

inline CdfNode gCdf[kCdfSize];
inline bool gCdfReady = false;

inline void initCdfTable() {
    if (gCdfReady) return;
    for (int k = 0; k < kCdfSize; ++k) {
        const double x = kCdfLo + k * kCdfStep;
        const double tail = 0.5 * std::erfc(std::fabs(x) * M_SQRT1_2);
        gCdf[k].cdf = x < 0 ? tail : 1.0 - tail;
        gCdf[k].pdf = kInvSqrt2Pi * std::exp(-0.5 * x * x);
    }
    gCdfReady = true;
}

inline double normCdf(double x) {
    if (!(x > kCdfLo)) return 0.0;
    if (x >= kCdfHi) return 1.0;
    const int k = static_cast<int>((x - kCdfLo) * kCdfScale + 0.5);
    const double x0 = kCdfLo + k * kCdfStep;
    const double d = x - x0;
    const double x2 = x0 * x0;
    const double c2 = -0.5 * x0;
    const double c3 = (x2 - 1.0) * (1.0 / 6.0);
    const double c4 = -x0 * (x2 - 3.0) * (1.0 / 24.0);
    const double c5 = (x2 * (x2 - 6.0) + 3.0) * (1.0 / 120.0);
    const double poly = d * (1.0 + d * (c2 + d * (c3 + d * (c4 + d * c5))));
    return gCdf[k].cdf + gCdf[k].pdf * poly;
}

inline double normCdfPdf(double x, double& pdf) {
    if (!(x > kCdfLo)) {
        pdf = 0.0;
        return 0.0;
    }
    if (x >= kCdfHi) {
        pdf = 0.0;
        return 1.0;
    }
    const int k = static_cast<int>((x - kCdfLo) * kCdfScale + 0.5);
    const double x0 = kCdfLo + k * kCdfStep;
    const double d = x - x0;
    const double x2 = x0 * x0;
    const double h1 = -x0;
    const double h2 = x2 - 1.0;
    const double h3 = -x0 * (x2 - 3.0);
    const double h4 = x2 * (x2 - 6.0) + 3.0;
    const double p = gCdf[k].pdf;
    pdf = p * (1.0 + d * (h1 + d * (h2 * 0.5 + d * (h3 * (1.0 / 6.0) + d * h4 * (1.0 / 24.0)))));
    const double poly =
        d * (1.0 + d * (h1 * 0.5 + d * (h2 * (1.0 / 6.0) + d * (h3 * (1.0 / 24.0) + d * h4 * (1.0 / 120.0)))));
    return gCdf[k].cdf + p * poly;
}

inline double refCdf(double x) { return 0.5 * std::erfc(-x * M_SQRT1_2); }
inline double refPdf(double x) { return kInvSqrt2Pi * std::exp(-0.5 * x * x); }

struct Greeks {
    double price;
    double vega;
    double volga;
};

inline Greeks expand(double S, double lnS, double lnK, double kDisc, double T, double sqrtT, double sig) {
    Greeks g;
    if (sqrtT == 0.0 || !(sig > 0.0) || !std::isfinite(sig) || !std::isfinite(S) || !(S > 0.0)) {
        g.price = std::max(S - kDisc, 0.0);
        if (!std::isfinite(g.price)) g.price = 0.0;
        g.vega = 0.0;
        g.volga = 0.0;
        return g;
    }
    const double sst = sig * sqrtT;
    const double d1 = (lnS - lnK + (kRate + 0.5 * sig * sig) * T) / sst;
    const double d2 = d1 - sst;
    double pdf1 = 0.0;
    const double n1 = normCdfPdf(d1, pdf1);
    const double c = S * n1 - kDisc * normCdf(d2);
    g.price = c > 0.0 && std::isfinite(c) ? c : 0.0;
    g.vega = std::isfinite(pdf1) ? S * pdf1 * sqrtT : 0.0;
    g.volga = (sig > 0.0 && std::isfinite(d1) && std::isfinite(d2)) ? g.vega * d1 * d2 / sig : 0.0;
    if (!std::isfinite(g.volga)) g.volga = 0.0;
    return g;
}

inline double priceNear(double c0, double vega, double volga, double ds) {
    const double c = c0 + ds * (vega + 0.5 * ds * volga);
    if (!std::isfinite(c) || c < 0.0) return 0.0;
    return c;
}

inline double bsExact(double S, double K, double T, double sig) {
    if (!(S > 0.0) || !(K > 0.0) || !std::isfinite(S) || !std::isfinite(K)) return 0.0;
    if (!(T > 0.0) || !(sig > 0.0) || !std::isfinite(T) || !std::isfinite(sig)) {
        return std::max(S - K * std::exp(-kRate * std::max(T, 0.0)), 0.0);
    }
    const double st = sig * std::sqrt(T);
    const double d1 = (std::log(S / K) + (kRate + 0.5 * sig * sig) * T) / st;
    return S * refCdf(d1) - K * std::exp(-kRate * T) * refCdf(d1 - st);
}

}  // namespace llc
