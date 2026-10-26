// Numerical checks for the CDF table, PDF, Taylor vol expansion, and call bounds.
#include "../llc_math.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>

static int gFails = 0;

static void fail(const char* what, double got, double ref, double tol) {
    std::fprintf(stderr, "FAIL %s got=%.16g ref=%.16g err=%.3g tol=%.3g\n", what, got, ref, got - ref, tol);
    ++gFails;
}

static void expectNear(const char* what, double got, double ref, double atol, double rtol) {
    if (!std::isfinite(got)) {
        fail(what, got, ref, atol);
        return;
    }
    const double err = std::fabs(got - ref);
    const double tol = atol + rtol * std::fabs(ref);
    if (err > tol) fail(what, got, ref, tol);
}

static void testCdf() {
    llc::initCdfTable();
    double worstAbs = 0, worstPdf = 0;
    for (int i = 0; i <= 4000; ++i) {
        const double x = -10.0 + 20.0 * i / 4000.0;
        const double c = llc::normCdf(x);
        const double rc = llc::refCdf(x);
        double pdf = 0;
        const double c2 = llc::normCdfPdf(x, pdf);
        const double rp = llc::refPdf(x);
        worstAbs = std::max(worstAbs, std::fabs(c - rc));
        worstPdf = std::max(worstPdf, std::fabs(pdf - rp));
        expectNear("cdf", c, rc, 5e-15, 0);
        expectNear("cdf via pdf", c2, rc, 5e-15, 0);
        expectNear("pdf", pdf, rp, 5e-14, 0);
        if (c < 0.0 || c > 1.0) fail("cdf range", c, 0.5, 0);
        if (pdf < 0.0) fail("pdf sign", pdf, 0, 0);
    }
    expectNear("cdf(-inf)", llc::normCdf(-1e9), 0, 0, 0);
    expectNear("cdf(+inf)", llc::normCdf(1e9), 1, 0, 0);
    expectNear("cdf(nan)", llc::normCdf(NAN), 0, 0, 0);
    // Grid boundaries: exactly on a node and halfway between nodes.
    for (double x : {-9.0, -8.0 + 1.0 / 256.0, 0.0, 1.0 / 256.0, 8.9921875, 9.0}) {
        expectNear("cdf node", llc::normCdf(x), llc::refCdf(x), 2e-15, 0);
    }
    std::printf("cdf max |N-erfc| = %.3g   max |pdf-ref| = %.3g\n", worstAbs, worstPdf);
}

static void testTaylorAndBounds() {
    llc::initCdfTable();
    double worstNear = 0, worstExpand = 0, worstVega = 0, worstVolga = 0;
    double worstM = 0, worstT = 0, worstSig = 0, worstDs = 0;
    const double S0 = 100.0;
    const double moneyness[] = {0.4, 0.7, 0.9, 1.0, 1.1, 1.4, 2.5};
    const double mats[] = {1e-4, 0.01, 0.05, 0.25, 1.0, 3.0};
    const double sigs[] = {1e-4, 0.01, 0.1, 0.2, 0.5, 1.0, 2.0};
    const double dsigs[] = {-0.02, -0.01, -0.001, 0.0, 0.001, 0.01, 0.02, 0.05};

    for (double m : moneyness) {
        const double K = S0 * m;
        const double lnK = std::log(K);
        for (double T : mats) {
            const double sqrtT = std::sqrt(T);
            const double kDisc = K * std::exp(-llc::kRate * T);
            const double lnS = std::log(S0);
            for (double sig : sigs) {
                const llc::Greeks g = llc::expand(S0, lnS, lnK, kDisc, T, sqrtT, sig);
                const double exact = llc::bsExact(S0, K, T, sig);
                worstExpand = std::max(worstExpand, std::fabs(g.price - exact));
                expectNear("expand vs exact", g.price, exact, 5e-12, 1e-11);
                if (!(g.price >= 0.0) || !std::isfinite(g.price)) fail("price finite+", g.price, 0, 0);
                const double discK = kDisc;
                if (g.price > S0 + 1e-9) fail("price <= S", g.price, S0, 0);
                if (g.price + 1e-9 < std::max(S0 - discK, 0.0) && T > 1e-3 && sig > 1e-3)
                    fail("price >= intrinsic", g.price, S0 - discK, 0);

                const double h = std::max(1e-6, 1e-4 * sig);
                const double up = llc::bsExact(S0, K, T, sig + h);
                const double dn = llc::bsExact(S0, K, T, std::max(sig - h, 1e-8));
                const double vegaFd = (up - dn) / (2 * (sig + h - std::max(sig - h, 1e-8)) * 0.5);
                // Central difference around sig with step h: (up - dn) / (2h) when sig-h > 0.
                const double vegaRef = (sig > h) ? (up - llc::bsExact(S0, K, T, sig - h)) / (2 * h) : (up - exact) / h;
                worstVega = std::max(worstVega, std::fabs(g.vega - vegaRef));
                if (T >= 0.01 && sig >= 0.05 && m > 0.7 && m < 1.4) {
                    expectNear("vega", g.vega, vegaRef, 1e-4, 2e-3);
                    const double up2 = llc::bsExact(S0, K, T, sig + h);
                    const double dn2 = llc::bsExact(S0, K, T, sig - h);
                    const double volgaRef = (up2 - 2 * exact + dn2) / (h * h);
                    worstVolga = std::max(worstVolga, std::fabs(g.volga - volgaRef));
                    expectNear("volga", g.volga, volgaRef, 5e-3, 5e-2);
                }
                (void)vegaFd;

                for (double ds : dsigs) {
                    const double sig2 = sig + ds;
                    if (sig2 <= 0.0) continue;
                    const double near = llc::priceNear(g.price, g.vega, g.volga, ds);
                    const double ref = llc::bsExact(S0, K, T, sig2);
                    if (!std::isfinite(near) || near < 0.0) fail("near finite+", near, 0, 0);
                    const double err = std::fabs(near - ref);
                    if (std::fabs(ds) <= llc::kReexpand && err >= worstNear) {
                        worstNear = err;
                        worstM = m;
                        worstT = T;
                        worstSig = sig;
                        worstDs = ds;
                    }
                    if (std::fabs(ds) <= 0.001 && T >= 0.05 && sig >= 0.1) {
                        expectNear("taylor tight", near, ref, 5e-6, 1e-5);
                    }
                    if (std::fabs(ds) <= llc::kReexpand && T >= 0.05 && sig >= 0.1 && m > 0.7 && m < 1.4) {
                        expectNear("taylor 0.02", near, ref, 1e-2, 5e-3);
                    }
                }
            }
        }
    }

    // Degenerate inputs.
    expectNear("T=0", llc::expand(100, std::log(100), std::log(90), 90, 0, 0, 0.2).price, 10, 1e-12, 0);
    expectNear("sig=0 ITM", llc::expand(100, std::log(100), std::log(90), 90, 1, 1, 0).price, 10, 1e-12, 0);
    expectNear("sig=0 OTM", llc::expand(80, std::log(80), std::log(90), 90, 1, 1, 0).price, 0, 1e-12, 0);
    const auto nanG = llc::expand(NAN, NAN, 0, 90, 1, 1, 0.2);
    if (nanG.price < 0 || !std::isfinite(nanG.price)) fail("nan S price", nanG.price, 0, 0);
    const auto negS = llc::expand(-10, 0, 0, 90, 1, 1, 0.2);
    expectNear("neg S", negS.price, 0, 0, 0);

    std::printf("expand max |C-exact| = %.3g   taylor(|ds|<=0.02) max |err| = %.3g at m=%.2f T=%.4g sig=%.4g ds=%.3f\n",
                worstExpand, worstNear, worstM, worstT, worstSig, worstDs);
    std::printf("vega max |err| (ATM-ish) = %.3g   volga max |err| = %.3g\n", worstVega, worstVolga);
}

int main() {
    testCdf();
    testTaylorAndBounds();
    if (gFails) {
        std::fprintf(stderr, "%d check(s) failed\n", gFails);
        return 1;
    }
    std::puts("math_test ok");
    return 0;
}
