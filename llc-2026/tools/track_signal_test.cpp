// With LLC_TRACK=1, learning must follow dithered profits at a fixed spot and
// must not follow profits that only changed because S moved.
#include "../template/api.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static double ncdf(double x) { return 0.5 * std::erfc(-x * M_SQRT1_2); }

static double bs(double S, double K, double T, double sig) {
    const double r = 0.04, st = sig * std::sqrt(T);
    const double d1 = (std::log(S / K) + (r + 0.5 * sig * sig) * T) / st;
    return S * ncdf(d1) - K * std::exp(-r * T) * ncdf(d1 - st);
}

static double scoreAgainst(double price, double ref) { return 100.0 - std::fabs(price - ref); }

int main() {
#if !LLC_TRACK
    std::puts("track_signal_test skipped (LLC_TRACK=0)");
    return 0;
#endif
    const double S0 = 100, K = 100, T = 0.5, sig0 = 0.20, sigTrue = 0.28;
    const double refFixed = bs(S0, K, T, sigTrue);

    // Same-S dither: profits against a higher true vol should walk the quote up.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, static_cast<int>(K), T});
        s->registerOption(Option{2, 20, 50, 0.3});
        s->process({'U', S0, 10}, {});
        auto first = s->process({'V', sig0, 1}, {});
        if (first.size() != 1) {
            std::fprintf(stderr, "FAIL: expected first quote\n");
            return 1;
        }
        double last = first[0].price;
        std::vector<Score> prev{{1, scoreAgainst(last, refFixed)}};
        for (int i = 0; i < 80; ++i) {
            auto vals = s->process({'U', 80.0 + (i % 3), 20}, prev);
            double q = last;
            for (const auto& v : vals) {
                if (v.optionId == 1) q = v.price;
            }
            prev = {{1, scoreAgainst(q, refFixed)}};
            last = q;
        }
        const double target = refFixed;
        const double start = bs(S0, K, T, sig0);
        if (!(std::fabs(last - target) < std::fabs(start - target) * 0.6)) {
            std::fprintf(stderr, "FAIL: same-S tracker did not approach higher vol (%g -> %g, target %g)\n",
                         start, last, target);
            return 1;
        }
        delete s;
    }

    // S-moving quotes: a profit series driven only by spot must not walk vol away
    // from the official V. After a fresh V, the next quote at the original S
    // should still be the official Black-Scholes price, not a drifted one.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, static_cast<int>(K), T});
        s->process({'U', S0, 10}, {});
        s->process({'V', sig0, 1}, {});
        double S = S0;
        std::vector<Score> prev{{1, 1.0}};
        for (int i = 0; i < 40; ++i) {
            S = S0 * (1.0 + 0.01 * ((i % 2) ? 1 : -1));
            const double ref = bs(S, K, T, sig0);
            auto vals = s->process({'U', S, 10}, prev);
            double q = ref;
            for (const auto& v : vals)
                if (v.optionId == 1) q = v.price;
            prev = {{1, scoreAgainst(q, ref)}};
        }
        auto back = s->process({'U', S0, 10}, prev);
        double q0 = 0;
        for (const auto& v : back)
            if (v.optionId == 1) q0 = v.price;
        const double official = bs(S0, K, T, sig0);
        if (std::fabs(q0 - official) > 1e-3) {
            std::fprintf(stderr, "FAIL: S-driven profits moved sigHat (%g vs official %g)\n", q0, official);
            return 1;
        }
        delete s;
    }

    std::puts("track_signal_test ok");
    return 0;
}
