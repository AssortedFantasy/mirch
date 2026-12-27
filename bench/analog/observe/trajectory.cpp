// Experimental recorder. One solver pass, two interpolants, same observers.
#include "analysis.hpp"
#include "error.hpp"
#include "cli.hpp"
#include "logic/events.hpp"

#include <iomanip>
#include <iostream>

using namespace mirch;
using namespace mirch::directed;
using std::cout;

namespace {
constexpr double gamma_stage = 1-0.7071067811865475244;
struct Summary {
    Arrivals rise, fall;
    double peak = -infinity, when = 0;
    void push(const Span& s, const Query& q) {
        portions(s,q.from,q.to,q.level,[&](const Portion& p) {
            if (p.event) (p.event->rise ? rise : fall).add(*p.event);
            if (p.first > peak) { peak = p.first; when = p.start; }
            if (p.last > peak) { peak = p.last; when = p.end; }
        });
    }
    void print() const {
        auto edges = [](const Arrivals& list) {
            cout << "{\"count\":" << list.count;
            if (list.first) {
                const auto& a = *list.first;
                cout << ",\"first\":" << a.time << ",\"slope\":" << a.slope
                     << ",\"step\":[" << a.start << ',' << a.end
                     << "],\"interpolant_root\":[" << a.lower << ',' << a.upper << ']';
            }
            cout << '}';
        };
        cout << "{\"peak\":" << peak << ",\"time\":" << when << ",\"rise\":";
        edges(rise);
        cout << ",\"fall\":";
        edges(fall);
        cout << '}';
    }
};

struct Probe {
    const Query& q;
    bool stored;
    Summary chord, extension;
    double initial = 0, bend = 0;
    Probe(const Query& query, bool storage) : q(query), stored(storage) {}
    void increment(const Vec& d2, const Vec& d1) {
        // Stage 1 sees f(t+gamma*h,x1). Its state is not a sample of
        // the solution there. Match its slope and both endpoint values.
        bend = (gamma_stage*read(d2,q)-read(d1,q))/(gamma_stage*(1-2*gamma_stage));
    }
    void sample(double start, double end, const Vec& x) {
        double y = read(x,q);
        if (end) {
            double d = y-initial;
            chord.push({start,end,initial,y,d,d},q);
            if (stored) extension.push({start,end,initial,y,d-bend,d+bend},q);
        }
        initial = y;
    }
};

void array(const Vec& v) {
    cout << '[';
    for (int j=0; j<int(v.size()); ++j) cout << (j ? "," : "") << v[j];
    cout << ']';
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw Error("E_USAGE","Expected one transient deck path.");
    auto c = parse(argv[1]);
    if (c.opt.analysis != Analysis::Tran || !c.cascades.empty())
        throw Error("E_DECK","Use a flat transient deck without compact cascades.");
    vector<bool> stored(c.size());
    bool linear_charge = true;
    for (const auto& d : c.devices) {
        if (d.kind == Kind::T) throw Error("E_LINE","Delay histories are unsupported.");
        if (d.kind == Kind::C && std::min(d.pin[0],d.pin[1]) < 0) {
            int p = std::max(d.pin[0],d.pin[1]);
            if (p >= 0) stored[p] = true;
        }
        if (d.kind == Kind::L) stored[d.branch] = true;
        if (d.kind == Kind::NPN || d.kind == Kind::PNP ||
            ((d.kind == Kind::NMOS || d.kind == Kind::PMOS) && d.model.level != 1))
            linear_charge = false;
    }
    vector<Probe> probes;
    auto storage = [&](int i) { return i < 0 || stored[i]; };
    for (auto& q : c.queries) if (q.metric == Metric::Rise || q.metric == Metric::Fall)
        probes.emplace_back(q,linear_charge && storage(q.index) && storage(q.negative));
    if (probes.empty()) throw Error("E_PROBE","Request at least one rise or fall threshold.");

    cout << std::setprecision(17);
    inspect(c,cout,nullptr);
    cout << "{\"gamma\":" << gamma_stage << ",\"names\":[";
    for (int i=0; i<c.nodes; ++i) cout << (i ? "," : "") << json(c.names[i]);
    cout << "],\"pins\":{";
    bool comma = false;
    for (const auto& p : probes) {
        cout << (comma ? "," : "") << json(p.q.name) << ":[" << p.q.index << ',' << p.q.negative << ']';
        comma = true;
    }
    cout << "}}\n";

    Stats stats;
    double start = 0;
    transient_stages(c,[&](double end, const Vec& x) {
        if (!end) cout << "{\"t\":0";
        cout << ",\"x\":";
        array(x);
        cout << "}\n";
        for (auto& p : probes) p.sample(start,end,x);
        start = end;
    },stats,[&](double end, const Vec& d2, const Vec& d1) {
        cout << "{\"t\":" << end << ",\"first\":";
        array(d1);
        cout << ",\"last\":";
        array(d2);
        for (auto& p : probes) p.increment(d2,d1);
    });
    cout << "{\"steps\":" << stats.steps << ",\"probes\":{";
    comma = false;
    for (const auto& p : probes) {
        cout << (comma ? "," : "") << json(p.q.name) << ":{\"chord\":";
        p.chord.print();
        if (p.stored) {
            cout << ",\"extension\":";
            p.extension.print();
        }
        cout << '}';
        comma = true;
    }
    cout << "}}\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
