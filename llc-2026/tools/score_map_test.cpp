// Checks that previousScores attach to the option they name, even when the
// grader omits an ignored valuation and the live active set later reshuffles.
#include "../template/api.hpp"

#include <cmath>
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
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 100, 70, 0.05});
        auto a = s->process({'U', 74, 100}, {});
        auto b = s->process({'V', 0.52, 1}, {});
        auto c = s->process({'U', 75, 100}, {{1, 25}});
        if (!a.empty()) fail("sample first U should be silent");
        if (b.size() != 1 || b[0].optionId != 1 || std::fabs(b[0].price - 5.804690) > 1e-5) fail("sample V price");
        if (c.size() != 1 || c[0].optionId != 1 || std::fabs(c[0].price - 6.534012) > 1e-3) fail("sample U price");
        delete s;
    }

    // Two options, same underlying. After both have S and sigma they are both quoted.
    // If the grader ignores the first valuation, previousScores is only the second option.
    // A positional map into the live active array would punish option 1; the snapshot
    // must attach the loss to option 2.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->registerOption(Option{2, 10, 110, 0.5});
        s->process({'U', 100, 10}, {});
        auto v1 = s->process({'V', 0.2, 1}, {});
        auto v2 = s->process({'V', 0.2, 2}, {});
        if (v1.size() != 1 || v1[0].optionId != 1) fail("V1 should quote option 1");
        if (v2.empty() || !hasId(v2, 2)) fail("V2 should quote option 2");

        // Pretend the previous return was [1, 2] but 1 was ignored. Only option 2 is scored, and it lost.
        auto after = s->process({'U', 101, 10}, {{2, -1.0}});
        if (hasId(after, 2)) fail("losing option 2 must be stopped");
        if (!hasId(after, 1)) fail("unscored option 1 must keep quoting");
        delete s;
    }

    // Same setup, both scored in return order: 1 loses, 2 wins.
    {
        ISolution* s = createSolution();
        s->registerOption(Option{1, 10, 100, 0.5});
        s->registerOption(Option{2, 10, 110, 0.5});
        s->process({'U', 100, 10}, {});
        s->process({'V', 0.2, 1}, {});
        auto quoted = s->process({'V', 0.2, 2}, {});
        if (quoted.size() < 2) fail("carry should re-quote both after second V");

        std::vector<Score> scores;
        for (const auto& v : quoted) scores.push_back(Score{v.optionId, v.optionId == 1 ? -1.0 : 1.0});
        auto after = s->process({'U', 101, 10}, scores);
        if (hasId(after, 1)) fail("losing option 1 must be stopped");
        if (!hasId(after, 2)) fail("winning option 2 must keep quoting");
        delete s;
    }

    std::puts("score_map_test ok");
    return 0;
}
