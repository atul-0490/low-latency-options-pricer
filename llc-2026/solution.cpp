#include "api.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <malloc.h>

// Tuning knobs. Each can be overridden with -D for local experiments.
#ifndef LLC_TRACK
#define LLC_TRACK 0  // follow volatility drift between updates using the profit feedback
#endif
#ifndef LLC_DRIFT0
#define LLC_DRIFT0 1e-4  // assumed volatility drift per event until updates give an estimate
#endif
#ifndef LLC_FLOOR
#define LLC_FLOOR 1.0  // smallest tracker step, in units of the drift expected between two quotes
#endif
#ifndef LLC_STEP_MAX
#define LLC_STEP_MAX 0.05
#endif
#ifndef LLC_STEP_UP
#define LLC_STEP_UP 1.1  // step growth while the profit gradient keeps its sign
#endif
#ifndef LLC_STEP_DOWN
#define LLC_STEP_DOWN 0.8  // step shrink when the profit gradient flips
#endif
#ifndef LLC_DITHER
#define LLC_DITHER 1.0  // probe offset around the volatility estimate, as a fraction of the step
#endif
#ifndef LLC_MAX_LOSSES
#define LLC_MAX_LOSSES 3  // consecutive losing quotes before an option waits for a new volatility
#endif
#ifndef LLC_CARRY
#define LLC_CARRY 1  // re-quote unaffected options on every call while they are profitable
#endif
#ifndef LLC_CARRY_SAMPLES
#define LLC_CARRY_SAMPLES 64  // carry quotes to observe before judging whether they pay
#endif
#ifndef LLC_NAIVE
#define LLC_NAIVE 0  // baseline: quote every priceable option whenever it changes, ignore feedback
#endif
#ifndef LLC_ONE_SIDED
#define LLC_ONE_SIDED 1  // quote with only S when the missing vol barely moves the price
#endif
#ifndef LLC_DEFAULT_SIG
#define LLC_DEFAULT_SIG 0.2  // prior vol when this option has never seen a V
#endif
#ifndef LLC_ONE_SIG_ERR
#define LLC_ONE_SIG_ERR 0.2  // assumed |Δσ| used to decide whether a one-sided quote is safe
#endif
#ifndef LLC_ONE_ABS
#define LLC_ONE_ABS 0.03  // max expected |dC| from the missing vol
#endif
#ifndef LLC_ONE_REL
#define LLC_ONE_REL 0.02  // same cap as a fraction of the current price
#endif
#ifndef LLC_ONE_SAMPLES
#define LLC_ONE_SAMPLES 32  // one-sided quotes to observe before judging whether they pay
#endif
namespace {

constexpr double kRate = 0.04;
constexpr double kMinSigma = 1e-4;

// Normal CDF and pdf: table of N(x0) and pdf(x0) on a 1/128 grid, plus Taylor
// expansions around the nearest node. |x - x0| <= 1/256 keeps the error near 1e-16.
constexpr double kCdfLo = -9.0;
constexpr double kCdfHi = 9.0;
constexpr double kCdfScale = 128.0;
constexpr double kCdfStep = 1.0 / kCdfScale;
constexpr int kCdfSize = static_cast<int>((kCdfHi - kCdfLo) * kCdfScale) + 1;

struct alignas(16) CdfNode {
    double cdf;
    double pdf;
};
CdfNode gCdf[kCdfSize];

void initCdfTable() {
    for (int k = 0; k < kCdfSize; ++k) {
        const double x = kCdfLo + k * kCdfStep;
        const double tail = 0.5 * std::erfc(std::fabs(x) * M_SQRT1_2);
        gCdf[k].cdf = x < 0 ? tail : 1.0 - tail;
        gCdf[k].pdf = 0.39894228040143267794 * std::exp(-0.5 * x * x);
    }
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

// Maps arbitrary int ids to dense indices: a flat table when the id range is compact,
// open addressing otherwise.
class IdMap {
public:
    void build(const std::vector<int>& keys) {
        direct_ = false;
        table_.clear();
        slots_.clear();
        if (keys.empty()) {
            direct_ = true;
            base_ = 0;
            return;
        }
        const auto [mn, mx] = std::minmax_element(keys.begin(), keys.end());
        const int64_t span = static_cast<int64_t>(*mx) - *mn + 1;
        if (span <= std::max<int64_t>(1 << 20, 8 * static_cast<int64_t>(keys.size()))) {
            direct_ = true;
            base_ = *mn;
            table_.assign(static_cast<size_t>(span), -1);
            for (size_t i = 0; i < keys.size(); ++i) {
                int32_t& slot = table_[static_cast<size_t>(static_cast<int64_t>(keys[i]) - base_)];
                if (slot < 0) slot = static_cast<int32_t>(i);
            }
            return;
        }
        size_t cap = 16;
        shift_ = 60;
        while (cap < keys.size() * 4) {
            cap <<= 1;
            --shift_;
        }
        mask_ = cap - 1;
        slots_.assign(cap, Slot{0, -1});
        for (size_t i = 0; i < keys.size(); ++i) {
            size_t h = hash(keys[i]);
            while (slots_[h].value >= 0 && slots_[h].key != keys[i]) h = (h + 1) & mask_;
            if (slots_[h].value < 0) slots_[h] = Slot{keys[i], static_cast<int32_t>(i)};
        }
    }

    inline int find(int key) const {
        if (direct_) {
            const uint64_t off = static_cast<uint64_t>(static_cast<int64_t>(key) - base_);
            return off < table_.size() ? table_[off] : -1;
        }
        size_t h = hash(key);
        while (true) {
            const Slot& s = slots_[h];
            if (s.value < 0) return -1;
            if (s.key == key) return s.value;
            h = (h + 1) & mask_;
        }
    }

private:
    struct Slot {
        int32_t key;
        int32_t value;
    };
    inline size_t hash(int key) const {
        return static_cast<size_t>((static_cast<uint64_t>(static_cast<uint32_t>(key)) * 0x9E3779B97F4A7C15ull) >> shift_);
    }

    bool direct_ = true;
    int64_t base_ = 0;
    std::vector<int32_t> table_;
    std::vector<Slot> slots_;
    size_t mask_ = 0;
    int shift_ = 60;
};

enum : uint8_t {
    kNoVol = 0,   // no volatility seen yet
    kWaitS = 1,   // volatility known, waiting for the first underlying price
    kActive = 2,  // currently quoted
    kStopped = 3, // quotes went stale; waiting for a new volatility
};

struct alignas(64) Opt {
    // Exact price and vega at sig0 and the current underlying price.
    double sig0;
    double c0;
    double vega;
    double price;   // last quoted price
    double sigQ;    // volatility behind the last quoted price
    double sigHat;  // current volatility estimate
    double step;
    double pPrev;
    double sigQPrev;
    double lnK;
    double kDisc;  // K * exp(-rT)
    double sqrtT;
    double T;
    double lastVSig;
    int64_t lastVTime;
    int64_t lastQuoteTime;
    int32_t pos;  // slot in the active quote array, -1 if not quoted
    int32_t under;
    int32_t id;
    uint32_t vCount;
    uint8_t state;
    int8_t side;
    int8_t lastG;
    uint8_t losses;
    uint8_t havePrev;
    uint8_t scored;  // a quote of the current volatility cycle has been scored
    uint8_t badFresh;
    uint8_t oneSided;  // quoted from S alone with a prior vol
    uint8_t skipOne;   // one-sided quote lost; wait for a real V
    uint32_t quoteGen;      // underlying generation at the moment this quote was returned
    uint32_t prevQuoteGen;  // generation of the previous scored quote
};

struct Under {
    double S;
    double lnS;
    double sigBorrow;  // last valid vol seen on any option of this underlying
    int32_t beg;
    int32_t end;
    int32_t nActive;
    int32_t nWait;
    uint32_t gen;  // bumped on every change to S, so quotes can be compared only at the same spot
    bool hasS;
    bool hasSigBorrow;
};

// Prices the option exactly at volatility sig and stores its vega.
inline double expandAt(Opt& o, double S, double lnS, double sig) {
    o.sig0 = sig;
    if (o.sqrtT == 0.0 || !(sig > 0.0)) {
        o.c0 = std::max(S - o.kDisc, 0.0);
        o.vega = 0.0;
        return o.c0;
    }
    const double sst = sig * o.sqrtT;
    const double d1 = (lnS - o.lnK + (kRate + 0.5 * sig * sig) * o.T) / sst;
    const double d2 = d1 - sst;
    double pdf1;
    const double n1 = normCdfPdf(d1, pdf1);
    const double c = S * n1 - o.kDisc * normCdf(d2);
    if (!std::isfinite(c)) {
        o.c0 = c;
        o.vega = 0.0;
        return c;
    }
    o.c0 = c > 0.0 ? c : 0.0;
    o.vega = S * pdf1 * o.sqrtT;
    return o.c0;
}

class Solution : public ISolution {
public:
    Solution() { regs_.reserve(1024); }

    void registerOption(const Option& option) override { regs_.push_back(option); }

    std::vector<Valuation> process(const ParameterUpdate& update, const std::vector<Score>& previousScores) override {
        if (__builtin_expect(!ready_, 0)) finalize();
        ++now_;

        affectedU_ = -1;
        affectedV_ = -1;
        if (update.type == 'U') affectedU_ = underMap_.find(update.instrumentId);
        else if (update.type == 'V') affectedV_ = optMap_.find(update.instrumentId);

        if (!previousScores.empty()) handleScores(previousScores);

        if (affectedU_ >= 0) onUnderlying(affectedU_, update.value);
        else if (affectedV_ >= 0) onVolatility(affectedV_, update.value);
        prevU_ = affectedU_;
        prevV_ = affectedV_;

        if (carry_) return emitActive();
        return emitAffected();
    }

private:
    void finalize() {
        ready_ = true;
        const size_t n = regs_.size();

        std::vector<int> underIds;
        underIds.reserve(n);
        for (const Option& r : regs_) underIds.push_back(r.underlyingId);
        std::sort(underIds.begin(), underIds.end());
        underIds.erase(std::unique(underIds.begin(), underIds.end()), underIds.end());
        underMap_.build(underIds);

        under_.assign(underIds.size(), Under{0.0, 0.0, 0.0, 0, 0, 0, 0, 0, false, false});
        std::vector<int32_t> underOf(n);
        for (size_t k = 0; k < n; ++k) {
            underOf[k] = underMap_.find(regs_[k].underlyingId);
            ++under_[underOf[k]].end;
        }
        int32_t acc = 0;
        for (Under& u : under_) {
            const int32_t c = u.end;
            u.beg = acc;
            u.end = acc;
            acc += c;
        }

        opt_.assign(n, Opt{});
        std::vector<int> ids(n);
        for (size_t k = 0; k < n; ++k) {
            const Option& r = regs_[k];
            const int32_t i = under_[underOf[k]].end++;
            ids[i] = r.id;
            Opt& o = opt_[i];
            const double K = static_cast<double>(r.strike);
            const double T = r.tte > 0.0 && std::isfinite(r.tte) ? r.tte : 0.0;
            o.lnK = K > 0 ? std::log(K) : -1e300;
            o.kDisc = K * std::exp(-kRate * T);
            o.sqrtT = std::sqrt(T);
            o.T = T;
            o.pos = -1;
            o.under = underOf[k];
            o.id = r.id;
            o.state = kNoVol;
        }
        optMap_.build(ids);

        act_.resize(n + 1);
        actIdx_.resize(n + 1);
        lastIdx_.reserve(n + 1);
        pendingStop_.reserve(n + 1);
        seenScore_.reserve(n + 1);
        hitScore_.assign(n, 0);
        regs_.clear();
        regs_.shrink_to_fit();
    }

    inline void activate(int32_t i) {
        Opt& o = opt_[i];
        o.state = kActive;
        o.pos = nAct_;
        act_[nAct_] = Valuation{o.id, o.price};
        actIdx_[nAct_] = i;
        ++nAct_;
        ++under_[o.under].nActive;
    }

    inline void deactivate(int32_t i, uint8_t newState) {
        Opt& o = opt_[i];
        const int32_t k = o.pos;
        const int32_t last = --nAct_;
        if (k != last) {
            act_[k] = act_[last];
            const int32_t j = actIdx_[last];
            actIdx_[k] = j;
            opt_[j].pos = k;
        }
        o.pos = -1;
        o.state = newState;
        --under_[o.under].nActive;
    }

    // Learns from the profit of the option's previous quote and picks its next quote.
    // `carried` means that quote was sent on a tick that did not update this option's
    // S or sigma, so a non-positive score is a stale quote that should not be repeated.
    inline void onScore(int32_t i, double profit, bool carried) {
        Opt& o = opt_[i];
        if (o.state != kActive || !std::isfinite(profit)) return;
        if (LLC_NAIVE) return;

        if (carried && profit <= 0.0) {
            if (o.oneSided) o.skipOne = 1;
            pendingStop_.push_back(i);
            return;
        }

        if (!o.scored) {
            o.scored = 1;
            if (profit < 0.0) {
                if (o.oneSided) o.skipOne = 1;
                if (o.badFresh < 255) ++o.badFresh;
                pendingStop_.push_back(i);
                return;
            }
            o.badFresh = 0;
        }

        if (profit < 0.0) {
            if (++o.losses >= LLC_MAX_LOSSES || !LLC_TRACK) {
                pendingStop_.push_back(i);
                return;
            }
        } else if (profit > 0.0) {
            o.losses = 0;
        }
        if (!LLC_TRACK || o.vega == 0.0) return;

        const int64_t gap = now_ - o.lastQuoteTime;
        o.lastQuoteTime = now_;
        const double floor = gap == 1 ? stepFloor_ : stepFloor_ * std::sqrt(static_cast<double>(gap));
        if (o.step < floor) o.step = floor;

        // Profit is |price - ref| (plus an unpublished scale). price depends on S and
        // sigma; ref also moves with the true spot and the hidden true vol. A profit
        // delta is therefore a volatility signal only when the two quotes used the
        // same observed S. Same-S pairs occur on carry/dither ticks, not after a U.
        const bool sameSpot = o.havePrev && o.quoteGen == o.prevQuoteGen;
        if (sameSpot && o.sigQ != o.sigQPrev) {
            const double slope = (profit - o.pPrev) * (o.sigQ - o.sigQPrev);
            const int8_t g = slope > 0.0 ? 1 : (slope < 0.0 ? -1 : 0);
            if (g != 0) {
                if (g == o.lastG) {
                    o.step = std::min(o.step * LLC_STEP_UP, LLC_STEP_MAX);
                } else if (o.lastG != 0) {
                    o.step = std::max(o.step * LLC_STEP_DOWN, floor);
                }
                o.sigHat = std::max(o.sigHat + g * o.step, kMinSigma);
                o.lastG = g;
            }
        } else if (!sameSpot) {
            o.lastG = 0;
        }
        o.havePrev = 1;
        o.pPrev = profit;
        o.sigQPrev = o.sigQ;
        o.prevQuoteGen = o.quoteGen;

        // A dither is only a volatility probe if the next returned price is still
        // at this S. This tick's underlying update would mix spot into the quote.
        if (o.under == affectedU_) {
            o.sigQ = o.sigHat;
            return;
        }

        o.side = static_cast<int8_t>(-o.side);
        o.sigQ = std::max(o.sigHat + o.side * LLC_DITHER * o.step, kMinSigma);
        const Under& u = under_[o.under];
        const double price = expandAt(o, u.S, u.lnS, o.sigQ);
        if (!std::isfinite(price)) {
            pendingStop_.push_back(i);
            return;
        }
        o.price = price;
        act_[o.pos].price = price;
    }

    // previousScores lists only the valuations the grader actually scored, in the
    // order we returned them. Ignored entries (NaN / inf / unknown id / extras)
    // are omitted, so score[k] is not assumed to belong to lastIdx_[k].
    void handleScores(const std::vector<Score>& scores) {
        const bool carryTracking = carry_ && carryCount_ < LLC_CARRY_SAMPLES;
        pendingStop_.clear();
        seenScore_.clear();
        size_t scan = 0;
        for (const Score& sc : scores) {
            int32_t i = -1;
            while (scan < lastIdx_.size()) {
                const int32_t cand = lastIdx_[scan++];
                if (cand >= 0 && static_cast<size_t>(cand) < opt_.size() && opt_[cand].id == sc.optionId) {
                    i = cand;
                    break;
                }
            }
            if (i < 0) {
                i = optMap_.find(sc.optionId);
                if (i < 0) continue;
            }
            if (static_cast<size_t>(i) < hitScore_.size() && hitScore_[i]) continue;
            if (static_cast<size_t>(i) < hitScore_.size()) {
                hitScore_[i] = 1;
                seenScore_.push_back(i);
            }
            const bool carried = opt_[i].under != prevU_ && i != prevV_;
            if (carryTracking && carried && std::isfinite(sc.profit)) {
                carrySum_ += sc.profit;
                ++carryCount_;
            }
            if (oneSided_ && opt_[i].oneSided && std::isfinite(sc.profit)) {
                oneSum_ += sc.profit;
                if (++oneCount_ >= LLC_ONE_SAMPLES && oneSum_ <= 0.0) oneSided_ = false;
            }
            onScore(i, sc.profit, carried);
        }
        for (const int32_t i : seenScore_) hitScore_[i] = 0;
        lastIdx_.clear();
        for (const int32_t i : pendingStop_) {
            if (opt_[i].state == kActive) deactivate(i, kStopped);
        }
        if (carry_ && carryCount_ >= LLC_CARRY_SAMPLES && carrySum_ <= 0.0) carry_ = false;
    }

    void onUnderlying(int u, double S) {
        Under& U = under_[u];
        affectedU_ = u;
        if (!(S > 0.0) || !std::isfinite(S)) {
            if (U.hasS) ++U.gen;
            U.hasS = false;
            U.nWait = 0;
            for (int32_t i = U.beg; i < U.end; ++i) {
                Opt& o = opt_[i];
                const bool sided = o.oneSided;
                if (o.pos >= 0) deactivate(i, sided ? kNoVol : kWaitS);
                if (sided) {
                    o.oneSided = 0;
                    o.state = kNoVol;
                } else if (o.state == kWaitS) {
                    ++U.nWait;
                }
            }
            return;
        }
        if (!U.hasS || U.S != S) ++U.gen;
        const double lnS = std::log(S);
        U.S = S;
        U.lnS = lnS;
        U.hasS = true;
        if (U.nActive == 0 && U.nWait == 0 && !oneSided_) return;
        Valuation* act = act_.data();
        const bool waiting = U.nWait > 0;
        U.nWait = 0;
        for (int32_t i = U.beg; i < U.end; ++i) {
            Opt& o = opt_[i];
            if (o.pos >= 0) {
                const double p = expandAt(o, S, lnS, o.sigQ);
                o.price = p;
                if (!std::isfinite(p) || (o.oneSided && !volInsensitive(o, oneSigErr(U)))) {
                    deactivate(i, o.oneSided ? kNoVol : kStopped);
                    o.oneSided = 0;
                } else {
                    act[o.pos].price = p;
                }
            } else if (waiting && o.state == kWaitS) {
                startCycle(i);
            } else if (oneSided_ && o.state == kNoVol) {
                startOneSided(i);
            }
        }
    }

    void onVolatility(int i, double sigma) {
        Opt& o = opt_[i];
        affectedV_ = i;
        if (!(sigma > 0.0) || !std::isfinite(sigma)) {
            if (o.pos >= 0) deactivate(i, kNoVol);
            else if (o.state == kWaitS) --under_[o.under].nWait;
            o.state = kNoVol;
            o.oneSided = 0;
            o.sigHat = 0.0;
            o.sigQ = 0.0;
            return;
        }
        const double sig = sigma;
        if (o.vCount > 0 && now_ > o.lastVTime) {
            const double d = sig - o.lastVSig;
            driftSq_ += d * d;
            driftTime_ += static_cast<double>(now_ - o.lastVTime);
            if (++driftCount_ >= 8) stepFloor_ = LLC_FLOOR * std::sqrt(driftSq_ / driftTime_);
        }
        o.lastVSig = sig;
        o.lastVTime = now_;
        ++o.vCount;
        o.sigHat = sig;
        o.sigQ = sig;
        o.skipOne = 0;
        Under& U = under_[o.under];
        U.sigBorrow = sig;
        U.hasSigBorrow = true;
        if (!U.hasS) {
            if (o.pos >= 0) deactivate(i, kWaitS);
            if (o.state != kWaitS) {
                o.state = kWaitS;
                ++U.nWait;
            }
            return;
        }
        if (o.pos >= 0) deactivate(i, kStopped);
        startCycle(i);
    }

    void startCycle(int32_t i) {
        Opt& o = opt_[i];
        const Under& U = under_[o.under];
        o.step = stepFloor_;
        o.lastQuoteTime = now_;
        o.side = 1;
        o.lastG = 0;
        o.losses = 0;
        o.havePrev = 0;
        o.scored = 0;
        o.prevQuoteGen = 0;
        o.quoteGen = 0;
        o.sigQ = o.sigHat;
        o.oneSided = 0;
        o.skipOne = 0;
        o.price = expandAt(o, U.S, U.lnS, o.sigQ);
        if (!std::isfinite(o.price)) {
            o.state = kStopped;
            return;
        }
        activate(i);
    }

    inline double oneSigErr(const Under& U) const {
        return U.hasSigBorrow ? 0.5 * LLC_ONE_SIG_ERR : LLC_ONE_SIG_ERR;
    }

    inline bool volInsensitive(const Opt& o, double dsig) const {
        const double err = std::fabs(o.vega) * dsig;
        const double cap = std::max(LLC_ONE_ABS, LLC_ONE_REL * std::max(o.price, 0.0));
        return err <= cap;
    }

    inline double sigmaPrior(const Under& U) const {
        if (U.hasSigBorrow && U.sigBorrow > 0.0) return U.sigBorrow;
        return LLC_DEFAULT_SIG;
    }

    // S is known, σ is not. Quote only when a reasonable vol band barely moves the price
    // (deep ITM, tiny T). A missing S is never filled in: Black–Scholes has no price then.
    void startOneSided(int32_t i) {
        Opt& o = opt_[i];
        if (o.skipOne) return;
        const Under& U = under_[o.under];
        const double sig = sigmaPrior(U);
        o.step = stepFloor_;
        o.lastQuoteTime = now_;
        o.side = 1;
        o.lastG = 0;
        o.losses = 0;
        o.havePrev = 0;
        o.scored = 0;
        o.prevQuoteGen = 0;
        o.quoteGen = 0;
        o.sigHat = sig;
        o.sigQ = sig;
        o.oneSided = 1;
        o.price = expandAt(o, U.S, U.lnS, sig);
        if (!std::isfinite(o.price) || !volInsensitive(o, oneSigErr(U))) {
            o.oneSided = 0;
            o.state = kNoVol;
            return;
        }
        activate(i);
    }

    void stampQuoteGens() {
#if LLC_TRACK
        for (const int32_t i : lastIdx_) {
            opt_[i].quoteGen = under_[opt_[i].under].gen;
        }
#endif
    }

    std::vector<Valuation> emitFromLast() {
        stampQuoteGens();
        if (lastIdx_.empty()) return {};
        std::vector<Valuation> out(lastIdx_.size());
        for (size_t k = 0; k < lastIdx_.size(); ++k) {
            const Opt& o = opt_[lastIdx_[k]];
            out[k] = Valuation{o.id, o.price};
        }
        return out;
    }

    std::vector<Valuation> emitActive() {
        lastIdx_.assign(actIdx_.data(), actIdx_.data() + nAct_);
        stampQuoteGens();
        if (nAct_ == 0) return {};
        return std::vector<Valuation>(act_.data(), act_.data() + nAct_);
    }

    std::vector<Valuation> emitAffected() {
        lastIdx_.clear();
        if (affectedU_ >= 0) {
            const Under& U = under_[affectedU_];
            if (U.nActive > 0) {
                for (int32_t i = U.beg; i < U.end; ++i) {
                    if (opt_[i].pos >= 0) lastIdx_.push_back(i);
                }
            }
        } else if (affectedV_ >= 0 && opt_[affectedV_].pos >= 0) {
            lastIdx_.push_back(affectedV_);
        }
        return emitFromLast();
    }

    std::vector<Option> regs_;
    bool ready_ = false;
    int64_t now_ = 0;

    double driftSq_ = 0.0;
    double driftTime_ = 0.0;
    int64_t driftCount_ = 0;
    double stepFloor_ = LLC_FLOOR * LLC_DRIFT0;

    IdMap optMap_;
    IdMap underMap_;
    std::vector<Opt> opt_;
    std::vector<Under> under_;

    std::vector<Valuation> act_;
    std::vector<int32_t> actIdx_;
    int32_t nAct_ = 0;

    std::vector<int32_t> lastIdx_;  // option indices of the last returned valuations, in return order

    std::vector<int32_t> pendingStop_;
    std::vector<int32_t> seenScore_;   // options that received a score on this call
    std::vector<uint8_t> hitScore_;    // set for those options, cleared before return

    int32_t affectedU_ = -1;
    int32_t affectedV_ = -1;
    int32_t prevU_ = -1;
    int32_t prevV_ = -1;

    bool carry_ = LLC_CARRY != 0 && !LLC_NAIVE;
    double carrySum_ = 0.0;
    int64_t carryCount_ = 0;

    bool oneSided_ = LLC_ONE_SIDED != 0 && !LLC_NAIVE;
    double oneSum_ = 0.0;
    int64_t oneCount_ = 0;
};

void prepareHeap() {
    static bool done = false;
    if (done) return;
    done = true;
    mallopt(M_MMAP_THRESHOLD, 512 << 20);
    mallopt(M_TRIM_THRESHOLD, 1 << 30);
    mallopt(M_TOP_PAD, 64 << 20);
    void* warm = std::malloc(256 << 20);
    if (warm) {
        std::memset(warm, 0, 256 << 20);
        std::free(warm);
    }
}

}  // namespace

ISolution* createSolution() {
    prepareHeap();
    initCdfTable();
    return new Solution();
}
