#pragma once

#include "circuit.hpp"
#include "result.hpp"

namespace mirch {

class Meter {
    const Circuit& circuit;
    Vec last, compensation;
    std::unique_ptr<class CapacitorCurrents> capacitors;
    struct ChargeWindow { long double previous = 0, start = 0; };
    vector<ChargeWindow> charge;
    // A junction can have a linear voltage ramp and an exponential
    // current even when there is no error in either accepted state.
    struct Junction {
        double is, scale;
        int copies;
        double left = 0, right = 0;
        double at(double u) const;
        double contact(double level) const;
        double mean(double a, double b) const;
    };
    vector<Junction> junctions;
    struct Arrival {
        int count = 0;
        bool pending = false;
        bool unresolved = false;
        double stage_mean = 0;
        // Direct contact drop recovered as signed R times the solved current.
        int contact = -1;
        double ohms = 0;
    };
    vector<Arrival> arrivals;
    // Only a settling request needs to retain the current valid suffix.
    struct Settlement {
        enum State { Start, Outside, Entering, Inside, Ambiguous, Gap } state = Start;
        double last_roundoff = 0;
        int side = 0;
        void segment(const Options&, const Query&, Result&, double begin, double t,
                     double prev, double y, double roundoff, bool jump, const Junction*);
    };
    vector<Settlement> settlements;
    // An untraced point sample only needs the two values bracketing
    // its time. Share the endpoints across every strobe on a signal.
    struct Strobes {
        vector<size_t> queries;
        size_t next = 0;
        double previous = 0;
    };
    vector<Strobes> strobes;
    vector<size_t> continuous;
    Results results;
    double time = -1;
    void segment(double t, const Vec&, bool jump, const Vec* mean_currents = nullptr);
public:
    explicit Meter(const Circuit&, struct Stats* = nullptr, const vector<int>& trace = {});
    ~Meter();
    // Optional stage means replace trapezoids for complete branch-current integrals.
    void sample(double t, const Vec& x, const Vec* mean_currents = nullptr);
    void jump(double t, const Vec& right);
    void unresolved(double end, const Vec& exempted, const Vec& mean = {});
    // Only trace-selected signals are guaranteed to have point samples.
    const Vec& signals() const { return last; }
    Results finish() const;
};

} // namespace mirch
