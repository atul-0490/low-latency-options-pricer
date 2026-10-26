// Local checker for solution.cpp.
//
//   g++ -std=c++20 -O3 -I template solution.cpp template/test_main.cpp -o check && ./check
//
// Every returned valuation is checked against the contest rules (known id, finite,
// non-negative, one per option per call, at most n+64 per call) and against an
// independent long-double Black–Scholes price computed from the S and sigma that the
// grader has published so far. The real scoring function is hidden; the profit used
// to feed previousScores here is a stand-in: weight * (tolerance - |price - true ref|).
// Exit code is 0 only if every check passes.
#include "api.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

int gFailures = 0;

void fail(const std::string& test, const std::string& msg) {
    if (++gFailures <= 25) std::printf("  FAIL [%s] %s\n", test.c_str(), msg.c_str());
}

long double normCdfRef(long double x) { return 0.5L * std::erfc(-x / std::sqrt(2.0L)); }

// Black–Scholes call with r = 0.04, evaluated in long double with erfc.
double bsRef(double S, int K, double T, double sig) {
    const long double s = S, k = K, t = T, v = sig;
    const long double disc = k * std::exp(-0.04L * t);
    if (!(t > 0) || !(v > 0)) return static_cast<double>(std::max(s - disc, 0.0L));
    const long double sst = v * std::sqrt(t);
    const long double d1 = (std::log(s / k) + (0.04L + 0.5L * v * v) * t) / sst;
    const long double d2 = d1 - sst;
    return static_cast<double>(s * normCdfRef(d1) - disc * normCdfRef(d2));
}

// Allowed pricing error given exact inputs: far below any plausible scoring threshold.
double exactTol(double S) { return 1e-9 * std::max(1.0, S); }

double standInProfit(double err, double ref, double weight) {
    const double tau = 0.02 + 0.002 * ref;
    return weight * (tau - err);
}

bool validS(double S) { return S > 0.0 && std::isfinite(S); }
bool validSig(double v) { return v > 0.0 && std::isfinite(v); }

struct Stats {
    long calls = 0;
    long vals = 0;
    long exactChecked = 0;
    long oneSided = 0;
    double exactMaxAbs = 0.0;
    double exactMaxRel = 0.0;  // |err| / S
    double marketAbsSum = 0.0;
    long marketCount = 0;
    double profit = 0.0;
    long losing = 0;
    std::vector<double> ns;
};

// Mirrors what the grader has published, plus the hidden "true" market state.
class Harness {
public:
    Harness(std::string name, bool timingOnly = false) : name_(std::move(name)), timingOnly_(timingOnly) {
        sol_ = createSolution();
    }
    ~Harness() { delete sol_; }

    void addOption(int id, int underlyingId, int strike, double tte, double weight = 1.0) {
        sol_->registerOption(Option{id, underlyingId, strike, tte});
        if (!underIdx_.count(underlyingId)) {
            underIdx_[underlyingId] = static_cast<int>(sKnown_.size());
            sKnown_.push_back(0.0);
            hasS_.push_back(false);
            sTrue_.push_back(0.0);
        }
        optIdx_[id] = static_cast<int>(opts_.size());
        opts_.push_back(O{id, underIdx_[underlyingId], strike, tte, 0.0, false, 0.0, weight});
    }

    // Hidden true vol (defaults to the last published one when never set).
    void setTrueSig(int optionId, double v) { opts_[optIdx_.at(optionId)].vTrue = v; }
    double trueSig(int optionId) const { return opts_[optIdx_.at(optionId)].vTrue; }

    std::vector<Valuation> step(char type, double value, int instrumentId) {
        if (type == 'U') {
            auto it = underIdx_.find(instrumentId);
            if (it != underIdx_.end()) {
                const int u = it->second;
                hasS_[u] = validS(value);
                if (hasS_[u]) sKnown_[u] = sTrue_[u] = value;
            }
        } else {
            auto it = optIdx_.find(instrumentId);
            if (it != optIdx_.end()) {
                O& o = opts_[it->second];
                o.hasV = validSig(value);
                if (o.hasV) o.vKnown = o.vTrue = value;
            }
        }

        const auto t0 = std::chrono::steady_clock::now();
        std::vector<Valuation> out = sol_->process(ParameterUpdate{type, value, instrumentId}, prev_);
        const auto t1 = std::chrono::steady_clock::now();
        st_.ns.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
        ++st_.calls;
        prev_.clear();
        check(out);
        return out;
    }

    const Stats& stats() const { return st_; }
    const std::string& name() const { return name_; }

private:
    struct O {
        int id, u, K;
        double T;
        double vKnown;
        bool hasV;
        double vTrue;
        double weight;
    };

    void check(const std::vector<Valuation>& out) {
        if (out.size() > opts_.size() + 64) fail(name_, "returned more than n+64 valuations");
        seen_.clear();
        for (const Valuation& v : out) {
            auto it = optIdx_.find(v.optionId);
            if (it == optIdx_.end()) {
                fail(name_, "unknown optionId " + std::to_string(v.optionId));
                continue;
            }
            if (!std::isfinite(v.price) || v.price < 0.0) {
                fail(name_, "non-finite or negative price for option " + std::to_string(v.optionId));
                continue;
            }
            if (!seen_.insert(v.optionId).second) {
                fail(name_, "duplicate valuation for option " + std::to_string(v.optionId) + " in one call");
                continue;
            }
            ++st_.vals;
            const O& o = opts_[it->second];
            if (!hasS_[o.u]) {
                fail(name_, "option " + std::to_string(o.id) + " quoted with no valid S published");
                continue;
            }
            if (timingOnly_) {
                prev_.push_back(Score{v.optionId, 1.0});
                continue;
            }
            const double S = sKnown_[o.u];
            if (o.hasV) {
                const double ref = bsRef(S, o.K, o.T, o.vKnown);
                const double err = std::fabs(v.price - ref);
                ++st_.exactChecked;
                st_.exactMaxAbs = std::max(st_.exactMaxAbs, err);
                st_.exactMaxRel = std::max(st_.exactMaxRel, err / S);
                if (err > exactTol(S)) {
                    char buf[256];
                    std::snprintf(buf, sizeof buf, "option %d S=%.10g K=%d T=%.6g sig=%.6g: got %.15g ref %.15g err %.3g",
                                  o.id, S, o.K, o.T, o.vKnown, v.price, ref, err);
                    fail(name_, buf);
                }
            } else {
                ++st_.oneSided;
            }
            const double trueRef = bsRef(sTrue_[o.u], o.K, o.T, o.vTrue > 0 ? o.vTrue : o.vKnown);
            const double merr = std::fabs(v.price - trueRef);
            st_.marketAbsSum += merr;
            ++st_.marketCount;
            const double p = standInProfit(merr, trueRef, o.weight);
            st_.profit += p;
            if (p < 0) ++st_.losing;
            prev_.push_back(Score{v.optionId, p});
        }
    }

    std::string name_;
    bool timingOnly_;
    ISolution* sol_;
    std::vector<O> opts_;
    std::unordered_map<int, int> optIdx_;
    std::unordered_map<int, int> underIdx_;
    std::vector<double> sKnown_, sTrue_;
    std::vector<bool> hasS_;
    std::vector<Score> prev_;
    std::unordered_set<int> seen_;
    Stats st_;
};

bool hasId(const std::vector<Valuation>& v, int id, double* price = nullptr) {
    for (const Valuation& x : v) {
        if (x.optionId == id) {
            if (price) *price = x.price;
            return true;
        }
    }
    return false;
}

void report(const Harness& h) {
    const Stats& s = h.stats();
    std::vector<double> ns = s.ns;
    std::sort(ns.begin(), ns.end());
    const auto pct = [&](double p) { return ns.empty() ? 0.0 : ns[std::min(ns.size() - 1, static_cast<size_t>(p * (ns.size() - 1)))]; };
    double total = 0;
    for (double x : ns) total += x;
    std::printf("  calls=%ld vals=%ld exact-checked=%ld one-sided=%ld\n", s.calls, s.vals, s.exactChecked, s.oneSided);
    if (s.exactChecked)
        std::printf("  pricing error vs exact inputs: max abs %.3g, max abs/S %.3g\n", s.exactMaxAbs, s.exactMaxRel);
    if (s.marketCount)
        std::printf("  vs true market: mean |err| %.4g, stand-in profit %.4g, losing quotes %ld\n",
                    s.marketAbsSum / s.marketCount, s.profit, s.losing);
    std::printf("  process(): total %.3f ms, median %.0f ns, p99 %.0f ns, max %.0f ns\n", total / 1e6, pct(0.5),
                pct(0.99), ns.empty() ? 0.0 : ns.back());
}

// The example from problem.md: prices 5.80 and 6.53 after the V and second U.
void testSample() {
    std::printf("[sample]\n");
    Harness h("sample");
    h.addOption(1, 100, 70, 0.05);
    h.step('U', 74, 100);
    double p = 0;
    if (!hasId(h.step('V', 0.52, 1), 1, &p)) fail("sample", "no valuation after V");
    else std::printf("  after V: %.6f (ref %.6f)\n", p, bsRef(74, 70, 0.05, 0.52));
    if (!hasId(h.step('U', 75, 100), 1, &p)) fail("sample", "no valuation after second U");
    else std::printf("  after U: %.6f (ref %.6f)\n", p, bsRef(75, 70, 0.05, 0.52));
    report(h);
}

// Wide grid of S, moneyness, T and sigma, including deep ITM/OTM and tiny T.
void testAccuracyGrid() {
    std::printf("[accuracy grid]\n");
    Harness h("grid");
    const double spots[] = {0.75, 7.5, 42.0, 100.0, 777.0, 5000.0};
    const double money[] = {0.3, 0.6, 0.85, 0.95, 1.0, 1.05, 1.2, 1.6, 2.5, 4.0};
    const double ttes[] = {0.0005, 0.004, 0.03, 0.25, 1.0, 3.0};
    const double sigs[] = {0.01, 0.06, 0.2, 0.45, 1.0, 2.5};
    std::vector<std::pair<int, double>> vUpdates;
    int id = 1;
    for (int u = 0; u < 6; ++u) {
        std::unordered_set<int> strikes;
        for (double m : money) {
            const int K = std::max(1, static_cast<int>(std::lround(spots[u] * m)));
            if (!strikes.insert(K).second) continue;
            for (double T : ttes) {
                for (double v : sigs) {
                    h.addOption(id, 9000 + u, K, T);
                    vUpdates.push_back({id, v});
                    ++id;
                }
            }
        }
    }
    for (int u = 0; u < 6; ++u) h.step('U', spots[u], 9000 + u);
    for (const auto& [oid, v] : vUpdates) h.step('V', v, oid);
    for (double f : {1.013, 0.97, 1.21, 0.8}) {
        for (int u = 0; u < 6; ++u) h.step('U', spots[u] * f, 9000 + u);
    }
    std::mt19937 rng(7);
    for (int k = 0; k < 400; ++k) {
        const auto& [oid, v] = vUpdates[rng() % vUpdates.size()];
        h.step('V', v * (0.9 + 0.2 * std::uniform_real_distribution<double>(0, 1)(rng)), oid);
    }
    if (h.stats().exactChecked == 0) fail("grid", "no valuations were checked");
    report(h);
}

// Bad and unknown inputs must not crash, emit NaN, or quote without S; valid inputs recover.
void testBadInputs() {
    std::printf("[bad inputs]\n");
    Harness h("bad");
    h.addOption(1, 10, 100, 0.5);
    h.addOption(2, 10, 120, 0.5);
    h.step('U', 100, 10);
    h.step('V', 0.3, 1);
    h.step('V', 0.25, 2);
    const double nan = std::nan(""), inf = INFINITY;
    for (double s : {nan, -5.0, 0.0, inf}) {
        if (!h.step('U', s, 10).empty()) fail("bad", "quoted after invalid S");
        h.step('U', 101, 10);
    }
    for (double v : {nan, -0.2, 0.0, inf}) h.step('V', v, 1);
    h.step('U', 102, 999);  // unknown underlying
    h.step('V', 0.3, 999);  // unknown option
    h.step('V', 0.31, 1);
    if (!hasId(h.step('U', 103, 10), 1)) fail("bad", "option 1 not quoted again after valid S and sigma");
    report(h);
}

// Hidden vol drifts every step and is only published on V; S is published on U.
void testMarket(unsigned seed) {
    std::printf("[market seed=%u]\n", seed);
    Harness h("market");
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0, 1);
    std::normal_distribution<double> gauss(0, 1);
    const int nUnder = 6, nOpt = 60, steps = 40000;
    std::vector<double> S(nUnder);
    for (int u = 0; u < nUnder; ++u) S[u] = 30 + 150 * uni(rng);
    std::vector<int> ids;
    for (int i = 0; i < nOpt; ++i) {
        const int u = i % nUnder;
        const int K = std::max(1, static_cast<int>(std::lround(S[u] * (0.7 + 0.6 * uni(rng)))));
        h.addOption(100 + i, 50 + u, K, 0.02 + uni(rng), 0.5 + 2.0 * uni(rng));
        h.setTrueSig(100 + i, 0.15 + 0.4 * uni(rng));
        ids.push_back(100 + i);
    }
    for (int u = 0; u < nUnder; ++u) h.step('U', S[u], 50 + u);
    for (int t = 0; t < steps; ++t) {
        for (int oid : ids) h.setTrueSig(oid, std::clamp(h.trueSig(oid) + 0.0005 * gauss(rng), 0.05, 1.5));
        if (uni(rng) < 0.15) {
            const int oid = ids[rng() % ids.size()];
            h.step('V', h.trueSig(oid), oid);
        } else {
            const int u = static_cast<int>(rng() % nUnder);
            S[u] = std::max(1.0, S[u] * std::exp(0.002 * gauss(rng)));
            h.step('U', S[u], 50 + u);
        }
    }
    report(h);
}

// One million calls with every quote rewarded: the worst case for the 1 s process() budget.
void testBudget() {
    std::printf("[budget: 1e6 calls]\n");
    Harness h("budget", true);
    std::mt19937_64 rng(3);
    std::uniform_real_distribution<double> uni(0, 1);
    const int nOpt = 64, nUnder = 8;
    std::vector<double> S(nUnder, 100.0);
    for (int i = 0; i < nOpt; ++i) h.addOption(i + 1, 700 + i % nUnder, 80 + i, 0.1 + 0.01 * i);
    for (int u = 0; u < nUnder; ++u) h.step('U', S[u], 700 + u);
    for (int i = 0; i < nOpt; ++i) h.step('V', 0.2 + 0.003 * i, i + 1);
    for (int t = 0; t < 1000000; ++t) {
        if (uni(rng) < 0.1) {
            h.step('V', 0.1 + 0.5 * uni(rng), 1 + static_cast<int>(rng() % nOpt));
        } else {
            const int u = static_cast<int>(rng() % nUnder);
            S[u] *= std::exp(0.001 * (uni(rng) - 0.5));
            h.step('U', S[u], 700 + u);
        }
    }
    double total = 0;
    for (double x : h.stats().ns) total += x;
    if (total > 1e9) fail("budget", "process() time exceeds 1 s");
    report(h);
}

}  // namespace

int main() {
    testSample();
    testAccuracyGrid();
    testBadInputs();
    testMarket(1);
    testMarket(2);
    testBudget();
    if (gFailures) {
        std::printf("\nFAILED: %d check(s)\n", gFailures);
        return 1;
    }
    std::printf("\nALL CHECKS PASSED\n");
    return 0;
}
