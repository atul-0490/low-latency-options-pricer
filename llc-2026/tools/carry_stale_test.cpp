// Carry must not keep emitting an unchanged quote after that quote stops paying.
#include "../template/api.hpp"

#include <cstdio>
#include <cstdlib>
#include <vector>

static void fail(const char* msg) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
}

static bool hasId(const std::vector<Valuation>& vals, int id) {
    for (const auto& v : vals) {
        if (v.optionId == id) return true;
    }
    return false;
}

int main() {
    // Option 1 on under 10, option 2 on under 20. After both are live, ticks on
    // under 10 re-quote option 2 only as a carry. A zero/negative carry score
    // must retire option 2; later ticks on 10 must not keep emitting it.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->registerOption(Option{2, 20, 50, 0.5});
        s->process({'U', 100, 10}, {});
        s->process({'U', 50, 20}, {});
        s->process({'V', 0.2, 1}, {});
        auto live = s->process({'V', 0.2, 2}, {});
        if (!hasId(live, 2)) fail("option 2 should quote after its V");

        int seen2 = 0;
        std::vector<Score> prev;
        for (const auto& v : live) prev.push_back(Score{v.optionId, v.optionId == 2 ? 0.0 : 1.0});
        for (int i = 0; i < 40; ++i) {
            auto vals = s->process({'U', 100.0 + i, 10}, prev);
            if (hasId(vals, 2)) ++seen2;
            prev.clear();
            for (const auto& v : vals) prev.push_back(Score{v.optionId, v.optionId == 2 ? -1.0 : 1.0});
        }
        if (seen2 > 16) {
            std::fprintf(stderr, "FAIL: stale option 2 quoted %d times after a zero carry score\n", seen2);
            return 1;
        }
        delete s;
    }

    // Losing carry probes must turn global carry off: an unrelated third
    // underlying should not keep dragging option 1 along after the window goes
    // non-positive.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->registerOption(Option{2, 20, 50, 0.5});
        s->registerOption(Option{3, 30, 80, 0.5});
        s->process({'U', 100, 10}, {});
        s->process({'U', 50, 20}, {});
        s->process({'V', 0.2, 1}, {});
        s->process({'V', 0.2, 2}, {});
        std::vector<Score> prev{{1, 1.0}, {2, 1.0}};
        int lateCarry = 0;
        for (int i = 0; i < 80; ++i) {
            auto vals = s->process({'U', 80.0, 30}, prev);
            prev.clear();
            for (const auto& v : vals) {
                if (v.optionId != 3) {
                    if (i >= 40) ++lateCarry;
                    prev.push_back(Score{v.optionId, -1.0});
                }
            }
        }
        if (lateCarry > 0) {
            std::fprintf(stderr, "FAIL: carry still quoting stale options late (%d)\n", lateCarry);
            return 1;
        }
        delete s;
    }

    std::puts("carry_stale_test ok");
    return 0;
}
