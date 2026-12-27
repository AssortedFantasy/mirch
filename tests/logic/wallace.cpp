// Retrospective threshold queries without specifying an ordinal, storing
// every raw internal waveform, or consulting a reference simulator for ranks.
#include "logic/capture.hpp"
#include "logic/apertures.hpp"
#include "logic/events.hpp"

#include <cassert>
#include <iomanip>
#include <iostream>

using namespace mirch;
using namespace mirch::directed;

int main(int argc, char** argv) {
    assert(argc == 2);
    auto c = parse(argv[1]);
    vector<int> nodes;
    for (int i = 0; i < 16; ++i) {
        auto node = std::find(c.names.begin(),c.names.end(),"p"+std::to_string(i));
        assert(node != c.names.end());
        nodes.push_back(int(node-c.names.begin()));
    }
    Stats stats;
    Results results;
    vector<Waveform> traces;
    if (!capture(c,nodes,traces,results,stats)) {
        std::cerr << "Solver declined this deck\n";
        return 1;
    }

    // Only now ask which events preceded the terminal low.
    Window mid(52340e-12,55580e-12,.9,false);
    Window low(52340e-12,55580e-12,.36,false);
    Window sample(52790e-12,52790e-12,1.44,true);
    Window glitch(52775e-12,52806e-12,1.44,false);
    vector<Arrival> events;
    for (const auto& s : traces[14]) {
        mid.push(s,[&](Arrival e){ events.push_back(e); });
        low.push(s);
        sample.push(s);
        glitch.push(s);
    }
    auto suffix = low.suffix(2e-9);
    assert(suffix.status == Evidence::Entered);
    assert(mid.rises.count == 3 && mid.falls.count == 4);

    // Independent RK4 results from bench/logic, in ps.
    double expected[] = {52568.325654,52629.149581,52686.278786,52775.561815,
                         52805.673814,52955.916957,53013.571828};
    std::cout << std::fixed << std::setprecision(6);
    for (size_t k = 0; k < events.size(); ++k) {
        auto& e = events[k];
        assert(e.rise == bool(k%2));
        assert(std::abs(e.time*1e12-expected[k]) < .2);
        std::cout << (e.rise ? "Rise" : "Fall") << " through 0.90 V at "
                  << e.time*1e12 << " ps within solver span ["
                  << e.start*1e12 << ", " << e.end*1e12 << "] ps\n";
    }
    auto reading = sample.aperture(.005), peak = glitch.aperture(.005);
    assert(reading.status == Validity::EndpointInvalid);
    assert(peak.status == Validity::Valid);
    assert(std::abs(reading.worst.value-1.32755) < .005);
    assert(std::abs(peak.worst.value-1.34873) < .005);
    std::cout << "At 52790 ps, " << reading.worst.value << " V is above midpoint"
              << " but below VIH. Peak " << peak.worst.value << " V at "
              << peak.worst.time*1e12 << " ps\n";
    assert(std::abs(suffix.entry->time*1e12-53022.616763) < .2);
    std::cout << "At or below 0.36 V from " << suffix.entry->time*1e12
              << " ps through window end, lasting " << suffix.duration*1e12 << " ps\n";

    auto show = [](const string& label, const Apertures& a) {
        assert(a.covered);
        std::cout << label << " capture times relative to launch midpoint\n";
        for (auto& t : a.times)
            std::cout << (t.begin.included ? '[' : '(') << t.begin.time*1e12-52390 << ", "
                      << t.end.time*1e12-52390 << (t.end.included ? ']' : ')')
                      << " ps limited by " << t.begin.source << " and " << t.end.source << '\n';
    };
    auto bus = [&](const string& corner, double allowance) {
        Apertures all;
        for (int i = 0; i < 16; ++i) {
            bool high = ((255*191) >> i) & 1;
            Requirement req{corner+" p"+std::to_string(i),high ? 1.44 : .36,
                            high,20e-12,20e-12,allowance};
            auto a = legal_samples(traces[i],52340e-12,55580e-12,req);
            if (i == 14 && corner == "nominal" && !allowance) {
                assert(a.times.size() == 4);
                assert(!a.times[2].contains(52790e-12) && a.times[2].contains(52850e-12));
                show("p14",a);
            }
            all = i ? intersect(all,a) : a;
        }
        return all;
    };
    auto nominal = bus("nominal",0);
    show("Nominal bus",nominal);
    assert(nominal.times.size() == 1);
    assert(nominal.times[0].begin.source == "nominal p14");
    assert(std::abs(nominal.times[0].begin.time*1e12-52390-652.62) < .2);
    auto guarded = bus("nominal",.005);
    for (auto& d : c.devices) if (d.kind == Kind::PMOS) d.model.kp *= .95;
    if (!capture(c,nodes,traces,results,stats)) return 1;
    auto weak = bus("weak-p",0);
    assert(weak.times.size() == 1 && weak.times[0].begin.source == "weak-p p14");
    assert(std::abs(weak.times[0].begin.time*1e12-52390-669.752) < .2);
    show("Bus with PMOS KP reduced by 5%",weak);
    show("Both corners at 5 mV allowance",intersect(guarded,bus("weak-p",.005)));
}
