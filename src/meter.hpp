#pragma once

#include "circuit.hpp"
#include "result.hpp"

#include <optional>

namespace mirch {

// Voltage probes bound to a lifted resistance read its solved current.
struct ContactDrop { size_t query; const Device* device; double sign; };
vector<ContactDrop> contact_drops(const Circuit&);

class Meter {
    const Circuit& circuit;
    const class MosSamples* mos = nullptr;
    Vec last, compensation;
    // Only the new reductions need these accumulators. In particular a
    // finite RMS may have squares far outside the binary64 range.
    vector<long double> squares;
    Vec peaks;
    vector<class HarmonicMeter> spectra;
    vector<const Source*> spectrum_drives;
    double spectrum_corner = infinity;
    vector<struct PowerCurve> powers;
    std::unique_ptr<class CapacitorCurrents> capacitors;
    struct ChargeWindow { long double previous = 0, start = 0; };
    vector<ChargeWindow> charge;
    struct SeriesCharge {
        size_t query;
        int node;
        long double scale;
        double start = infinity, end = infinity;
    };
    vector<SeriesCharge> series;
    void prepare_series();
    struct FluxWindow {
        size_t query;
        int winding;
        struct Term {
            int branch;
            double coefficient;
            double start = infinity, end = infinity;
        };
        vector<Term> terms;
        long double current_scale = 0, voltage_area = 0;
        double previous_voltage = 0;
    };
    vector<FluxWindow> flux;
    void prepare_flux();
    // A junction can have a linear voltage ramp and an exponential
    // current even when there is no error in either accepted state.
    struct Junction {
        double is, scale;
        int copies;
        double left = 0, right = 0;
        double at(double u) const;
        double contact(double level) const;
        double mean(double a, double b) const;
        long double mean_square(double a, double b) const;
        double derivative(double u, double dt) const;
    };
    vector<Junction> junctions;
    struct Arrival {
        int count = 0;
        bool pending = false;
        bool rising = false;
        double fraction = 0; // retain before conversion to an absolute time
        bool unresolved = false;
        double stage_mean = 0;
        // Direct contact drop recovered as signed R times the solved current.
        const Device* contact = nullptr;
        std::optional<double> drop;
        double sign = 0;
    };
    vector<Arrival> arrivals;
    // Only a settling request needs to retain the current valid suffix.
    struct Settlement {
        enum State { Start, Outside, Entering, Inside, Ambiguous, Gap } state = Start;
        double last_roundoff = 0;
        int side = 0;
        void segment(const Options&, const Query&, Result&, double begin, double t,
                     double prev, double y, double roundoff, bool jump, const Junction*, const PowerCurve*);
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
    bool sparse = false;
    void segment(double t, const Vec&, bool jump, const Vec* mean_currents = nullptr);
public:
    explicit Meter(const Circuit&, struct Stats* = nullptr, const vector<int>& trace = {});
    ~Meter();
    // Lifted voltage probes read the resistor current, not two node voltages.
    bool lifted(size_t query) const { return arrivals[query].contact != nullptr; }
    // BDF supplies the two-word difference before each accepted sample.
    CapacitorCurrents* capacitor_probes() { return capacitors.get(); }
    void contact_drop(size_t query, double value) { arrivals[query].drop=value; }
    void observe(const MosSamples& samples) { mos = &samples; }
    // Optional stage means replace trapezoids for complete branch-current integrals.
    // When the meter is the sole consumer, intermediate samples of
    // a step with no scheduled point cannot change any point result.
    // Keep each endpoint, including the left side of every jump.
    void sole_consumer() { sparse = continuous.empty(); }
    bool needs_interior(double end) const {
        if (!sparse) return true;
        for (const auto& g : strobes)
            if (g.next < g.queries.size() && circuit.queries[g.queries[g.next]].at <= end)
                return true;
        return false;
    }
    // The two stage weights integrate a complete step of a solved branch.
    // A partial window still needs interpolation or an unresolved-jump refusal.
    static bool stage_segment(const Query& q, double begin, double end) {
        return q.current && !q.power && q.device_current < 0 && q.from <= begin && end <= q.to;
    }
    void sample(double t, const Vec& x, const Vec* mean_currents = nullptr);
    void jump(double t, const Vec& right);
    void unresolved(double end, const Vec& exempted, const Vec& mean = {});
    // Only trace-selected signals are guaranteed to have point samples.
    const Vec& signals() const { return last; }
    Results finish() const;
};

} // namespace mirch
