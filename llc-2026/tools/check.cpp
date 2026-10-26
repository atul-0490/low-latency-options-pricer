// Accuracy check of the solution's prices against a reference Black-Scholes using std::erfc.
#include "../template/api.hpp"

#include <cmath>
#include <cstdio>
#include <random>

static double ref(double S, double K, double T, double sig) {
    const double r = 0.04, st = sig * std::sqrt(T);
    const double d1 = (std::log(S / K) + (r + 0.5 * sig * sig) * T) / st;
    auto N = [](double x) { return 0.5 * std::erfc(-x * M_SQRT1_2); };
    return S * N(d1) - K * std::exp(-r * T) * N(d1 - st);
}

int main() {
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 100, 70, 0.05});
        std::vector<Score> none;
        auto a = s->process({'U', 74, 100}, none);
        auto b = s->process({'V', 0.52, 1}, none);
        auto c = s->process({'U', 75, 100}, {{1, 25}});
        std::printf("sample: %zu  %.6f  %.6f\n", a.size(), b.empty() ? -1 : b[0].price, c.empty() ? -1 : c[0].price);
    }
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> u(0, 1);
    double worstAbs = 0, worstRel = 0;
    for (int trial = 0; trial < 200000; ++trial) {
        ISolution* s = createSolution();
        const int K = 1 + static_cast<int>(u(rng) * 500);
        const double T = std::pow(10, -3 + 3.5 * u(rng));
        const double S = K * std::exp((u(rng) - 0.5) * 2);
        const double sig = 0.01 + 2 * u(rng);
        s->registerOption(Option{9, 3, K, T});
        s->process({'U', S, 3}, {});
        auto v = s->process({'V', sig, 9}, {});
        const double r = ref(S, K, T, sig);
        const double e = std::fabs(v[0].price - r);
        worstAbs = std::max(worstAbs, e / S);
        if (r > 1e-3) worstRel = std::max(worstRel, e / r);
        delete s;
    }
    std::printf("max |err|/S = %.3g   max |err|/price (price>1e-3) = %.3g\n", worstAbs, worstRel);
}
