// State-transition checks for fresh vs carried scores and abstention.
#include "../template/api.hpp"

#include <cstdio>
#include <cstdlib>
#include <vector>

static void fail(const char* msg) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
}

static bool hasId(const std::vector<Valuation>& vals, int id) {
    for (const auto& v : vals)
        if (v.optionId == id) return true;
    return false;
}

int main() {
    // Fresh losing quote stops this cycle; a later V is allowed to try again
    // (skip-next only after LLC_BAD_FRESH_LIMIT consecutive fresh losses).
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->process({'U', 100, 10}, {});
        auto q = s->process({'V', 0.2, 1}, {});
        if (!hasId(q, 1)) fail("fresh V should quote");
        auto afterLoss = s->process({'U', 101, 10}, {{1, -1.0}});
        if (hasId(afterLoss, 1)) fail("losing fresh quote must stop this cycle");
        auto again = s->process({'V', 0.21, 1}, {});
        if (!hasId(again, 1)) fail("one bad fresh must not skip the next V");
        delete s;
    }

    // Three consecutive losing fresh quotes skip exactly one following V.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->process({'U', 100, 10}, {});
        for (int k = 0; k < 3; ++k) {
            auto q = s->process({'V', 0.2 + 0.01 * k, 1}, {});
            if (!hasId(q, 1)) fail("should quote on a fresh V before the skip threshold");
            auto stopped = s->process({'U', 100.0 + k, 10}, {{1, -1.0}});
            if (hasId(stopped, 1)) fail("losing fresh quote must stop this cycle");
        }
        auto skipped = s->process({'V', 0.3, 1}, {});
        if (hasId(skipped, 1)) fail("third consecutive bad fresh should skip one V");
        auto resumed = s->process({'V', 0.31, 1}, {});
        if (!hasId(resumed, 1)) fail("skip is only one cycle");
        delete s;
    }

    // A positive score is not a license to keep quoting after vol has aged.
    // Many U ticks with no new V should eventually go silent (abstention).
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->process({'U', 100, 10}, {});
        s->process({'V', 0.2, 1}, {});
        int lastSeen = 0;
        std::vector<Score> prev{{1, 1.0}};
        for (int i = 1; i <= 20000; ++i) {
            auto vals = s->process({'U', 100.0 + 0.001 * i, 10}, prev);
            prev.clear();
            if (hasId(vals, 1)) {
                lastSeen = i;
                prev.push_back({1, 1.0});
            }
        }
        if (lastSeen == 20000) fail("positive profits must not prevent abstention once vol is stale");
        if (lastSeen == 0) fail("should quote for some time after a fresh V");
        delete s;
    }

    // Carry off: an unrelated underlying update must not re-emit the other option.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->registerOption(Option{2, 20, 50, 0.5});
        s->process({'U', 100, 10}, {});
        s->process({'U', 50, 20}, {});
        s->process({'V', 0.2, 1}, {});
        s->process({'V', 0.2, 2}, {});
        auto only1 = s->process({'U', 101, 10}, {{1, 1.0}, {2, 1.0}});
        if (hasId(only1, 2)) fail("CARRY=0 must not quote option 2 on under 10");
        if (!hasId(only1, 1)) fail("option 1 should still quote on its own U");
        delete s;
    }

    std::puts("policy_test ok");
    return 0;
}
