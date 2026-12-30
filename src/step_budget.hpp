#pragma once

#include "profile.hpp"
#include <algorithm>
#include <iomanip>
#include <map>
#include <sstream>
#include <string_view>

namespace mirch {

// Keep the last few accepted intervals only when close to exhaustion.
// Rejected retries are counted separately. No extra device evaluations.
class StepBudget {
    using Profile = TransientProfile;
    static constexpr int window = 64;
    struct Entry { Profile::Test test; int row; };
    Entry recent[window];
    int count = 0;
    double smallest = infinity, largest = 0;

public:
    static bool near_limit(const Circuit& c, const Stats& stats) {
        return stats.steps >= c.opt.maxsteps - window;
    }
    void accept(double h, Profile::Test test, int row = -1) {
        smallest = std::min(smallest,h);
        largest = std::max(largest,h);
        recent[count++] = {test, test == Profile::State ? row : -1};
    }
    string explain(const Circuit& c, const Stats& stats, double t, std::string_view method) const {
        std::ostringstream out;
        out << std::setprecision(17) << method << " reached the step limit at " << t
            << " s of " << c.opt.stop << " s. " << stats.steps << " accepted, "
            << stats.rejected << " rejected.";
        if (count) {
            std::map<std::pair<Profile::Test,int>,int> counts;
            for (int i=0; i<count; ++i) ++counts[{recent[i].test,recent[i].row}];
            auto [key,n] = *std::max_element(counts.begin(),counts.end(),
                [](const auto& a, const auto& b) { return a.second < b.second; });
            auto [test,row] = key;
            out << " Last " << count << " accepted intervals span " << smallest << " to "
                << largest << " s.";
            if (test != Profile::Zero) {
                out << " The " << Profile::names[test] << " test";
                if (row >= 0) out << " at " << c.names[row];
                out << " had the largest scaled error on " << n << " of " << count << ".";
            }
        }
        out << " Check source edges and maxstep before increasing tran.maxsteps.";
        return out.str();
    }
};
} // namespace mirch
