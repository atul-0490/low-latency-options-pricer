// Local market simulator with several plausible hidden scoring rules.
// usage: sim [scorer] [seed] [nOpt] [nUnder] [steps] [pV] [volvol] [thr]
//   scorer: 0 abs threshold, 1 relative threshold, 2 quadratic, 3 noisy abs, 4 abs but unchanged quotes pay 0
#include "../template/api.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <unordered_map>
#include <vector>

static double ncdf(double x) { return 0.5 * std::erfc(-x * M_SQRT1_2); }

static double bs(double S, double K, double T, double sig) {
    const double r = 0.04;
    const double st = sig * std::sqrt(T);
    const double d1 = (std::log(S / K) + (r + 0.5 * sig * sig) * T) / st;
    return S * ncdf(d1) - K * std::exp(-r * T) * ncdf(d1 - st);
}

int main(int argc, char** argv) {
    const int scorer = argc > 1 ? std::atoi(argv[1]) : 0;
    const unsigned seed = argc > 2 ? std::atoi(argv[2]) : 1;
    const int nOpt = argc > 3 ? std::atoi(argv[3]) : 200;
    const int nUnder = argc > 4 ? std::atoi(argv[4]) : 10;
    const int steps = argc > 5 ? std::atoi(argv[5]) : 200000;
    const double pV = argc > 6 ? std::atof(argv[6]) : 0.2;
    const double volvol = argc > 7 ? std::atof(argv[7]) : 0.002;
    const double thr = argc > 8 ? std::atof(argv[8]) : 0.05;

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    std::vector<double> S(nUnder);
    std::vector<int> underId(nUnder);
    for (int u = 0; u < nUnder; ++u) {
        S[u] = 20 + 180 * uni(rng);
        underId[u] = 1000 + 7 * u;
    }

    struct O { int id, u; double K, T, sig, w; long last; double lastQuote; };
    std::vector<O> opts(nOpt);
    std::unordered_map<int, int> idx;
    ISolution* sol = createSolution();
    for (int i = 0; i < nOpt; ++i) {
        O& o = opts[i];
        o.id = 5 + 3 * i;
        o.u = static_cast<int>(rng() % nUnder);
        o.K = std::max(1.0, std::round(S[o.u] * (0.7 + 0.6 * uni(rng))));
        o.T = 0.02 + 1.5 * uni(rng);
        o.sig = 0.15 + 0.6 * uni(rng);
        o.w = std::exp(gauss(rng));
        o.last = 0;
        o.lastQuote = NAN;
        idx[o.id] = i;
        sol->registerOption(Option{o.id, underId[o.u], static_cast<int>(o.K), o.T});
    }

    std::mt19937_64 noiseRng(seed * 7919 + 1);
    auto sigmaAt = [&](O& o, long) { return o.sig; };

    std::vector<Score> prev;
    std::vector<long> seen(nOpt, -1);
    double total = 0, gain = 0, loss = 0;
    long quotes = 0;
    double ns = 0;
    for (long t = 1; t <= steps; ++t) {
        for (O& o : opts) {
            o.sig += volvol * gauss(rng);
            if (o.sig < 0.05) o.sig = 0.1 - o.sig;
            if (o.sig > 1.5) o.sig = 3.0 - o.sig;
        }
        ParameterUpdate up;
        if (uni(rng) < pV) {
            O& o = opts[rng() % nOpt];
            up = ParameterUpdate{'V', sigmaAt(o, t), o.id};
        } else {
            const int u = static_cast<int>(rng() % nUnder);
            S[u] *= std::exp(0.003 * gauss(rng));
            up = ParameterUpdate{'U', S[u], underId[u]};
        }
        const auto t0 = std::chrono::steady_clock::now();
        std::vector<Valuation> vals = sol->process(up, prev);
        const auto t1 = std::chrono::steady_clock::now();
        ns += std::chrono::duration<double, std::nano>(t1 - t0).count();
        prev.clear();
        const size_t cap = nOpt + 64;
        for (size_t k = 0; k < vals.size() && k < cap; ++k) {
            const Valuation& v = vals[k];
            auto it = idx.find(v.optionId);
            if (it == idx.end() || !std::isfinite(v.price)) continue;
            const int i = it->second;
            if (seen[i] == t) continue;
            seen[i] = t;
            O& o = opts[i];
            const double ref = bs(S[o.u], o.K, o.T, sigmaAt(o, t));
            const double err = std::fabs(v.price - ref);
            double p;
            switch (scorer) {
                case 1: p = o.w * (thr * std::max(ref, 0.05) * 0.4 - err); break;
                case 2: p = o.w * (1.0 - (err / thr) * (err / thr)) * thr; break;
                case 3: p = o.w * (thr - err) * (2.0 * uni(noiseRng)); break;
                case 4: p = v.price == o.lastQuote ? 0.0 : o.w * (thr - err); break;
                default: p = o.w * (thr - err); break;
            }
            o.lastQuote = v.price;
            prev.push_back(Score{v.optionId, p});
            total += p;
            (p > 0 ? gain : loss) += p;
            ++quotes;
        }
    }
    std::printf("scorer=%d profit=%12.2f gain=%12.2f loss=%11.2f quotes=%9ld  ns/call=%7.1f\n", scorer, total, gain, loss,
                quotes, ns / steps);
    return 0;
}
