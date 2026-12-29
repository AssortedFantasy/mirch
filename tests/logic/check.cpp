#include "race.hpp"
#include "logic/capture.hpp"
#include "logic/apertures.hpp"
#include "logic/events.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

using namespace mirch;

void event_checks() {
    using namespace mirch::directed;
    // One accepted cubic has a complete pulse between identical endpoints.
    Span pulse{0,1,0,0,4,-4};
    Span hidden{0,1e-9,.449,.449,.020,-.020};
    assert(hidden.at(0) < .4538 && hidden.at(1e-9/3) < .4538 && hidden.at(1e-9) < .4538);
    assert(hidden.at(hidden.next_turn(0)) > .4538);
    Window high(0,1,.75,true), low(0,1,.75,false), clipped(.25,.75,.75,true);
    vector<Arrival> log;
    high.push(pulse,[&](Arrival e){ log.push_back(e); });
    assert(log.size() == 2 && log[0].time == .25 && log[1].time == .75);
    assert(high.rises.last->rise && !high.falls.last->rise);
    assert(high.suffix(.01).status == Evidence::InvalidAtEnd);
    low.push(pulse);
    assert(low.aperture().status == Validity::Violation);
    assert(low.aperture().margin == -.25 && low.aperture().worst.time == .5);
    assert(high.aperture().status == Validity::EndpointInvalid);
    assert(low.suffix(.26).status == Evidence::TooShort);
    assert(low.suffix(.20).status == Evidence::Entered);
    clipped.push(pulse);
    assert(clipped.rises.count == 1 && clipped.falls.count == 1);
    assert(clipped.suffix(.5).status == Evidence::Entered);
    Window touch(0,1,1,true);
    touch.push(pulse);
    assert(touch.rises.count == 1 && touch.rises.last->slope == 0);
    assert(touch.suffix(0).status == Evidence::InvalidAtEnd);
    Window plateau(1,3,1,true), mid(1.2,2,1,true), missing(0,4,1,true);
    for (auto& span : Waveform{{0,1,0,1,1,1},{1,2,1,1,0,0},{2,3,1,0,-1,-1}}) {
        plateau.push(span);
        mid.push(span);
        missing.push(span);
    }
    assert(plateau.rises.count == 1 && plateau.falls.count == 0);
    assert(mid.aperture().status == Validity::Boundary);
    assert(mid.suffix(.2).status == Evidence::AlreadyValid);
    assert(mid.suffix(1).status == Evidence::MissingCoverage);
    assert(missing.suffix(0).status == Evidence::MissingCoverage);
    // A moving 80% threshold, sampled on an independent grid.
    Window aperture(.4,.6,0,true);
    combine(Waveform{pulse},1,Waveform{{0,.5,1,.8,-.2,-.2},{.5,1,.8,1,.2,.2}},
            -.8,[&](const auto& s){ aperture.push(s); });
    assert(aperture.aperture().status == Validity::Valid);
    assert(std::abs(aperture.aperture().margin-.288) < 1e-14);
    assert(aperture.aperture(.3).status == Validity::Boundary);

    auto early = legal_samples({pulse},0,1,{"early",.75,false,.05,.05});
    assert(early.covered && early.times.size() == 2);
    assert(early.times[0].contains(.05) && !early.times[0].contains(.2));
    assert(!early.times[1].contains(.8) && early.times[1].contains(.95));
    auto late = legal_samples({pulse},0,1,{"late",.75,false,.1,.025});
    auto both = intersect(early,late);
    assert(both.times.size() == 2 && both.times[0].begin.time == .1);
    assert(both.times[0].end.source == "early");
    assert(both.times[1].begin.event && !both.times[1].begin.event->rise);
    auto high_only = legal_samples({pulse},0,1,{"high",.75,true,0,0});
    assert(intersect(early,high_only).times.empty());
    auto tangent = legal_samples({pulse},0,1,{"touch",1,false,0,0});
    assert(tangent.times.size() == 2 && !tangent.times[0].contains(.5));
    auto truncated = legal_samples({pulse},0,2,{"short",.75,false,0,0});
    assert(!intersect(early,truncated).covered);
}

// A session may save work but must preserve the cold trajectory, query
// status and resource-limit behavior. Reuse survives new observations.
void session_checks(Circuit c) {
    auto compare = [](const Circuit& c) {
        Results cold, warm;
        Stats a, b;
        bool ok = logic(c,cold,a,{});
        assert(logic_reuse(c,warm,b) == ok);
        assert(warm.size() == cold.size());
        for (size_t i = 0; i < warm.size(); ++i) {
            assert(warm[i].value == cold[i].value && warm[i].status == cold[i].status);
            assert(warm[i].unit == cold[i].unit);
        }
        return b.steps;
    };
    assert(compare(c) > 0 && compare(c) == 0);
    Query sample;
    sample.index = c.queries[0].index;
    sample.at = 1174e-12;
    c.queries.push_back(sample);
    Query charge;
    charge.current = true;
    charge.metric = Metric::Integral;
    charge.index = c.devices.front().branch;
    charge.from = 1035.12e-12;
    charge.to = 1191.56e-12;
    c.queries.push_back(charge);
    assert(compare(c) == 0);
    Circuit edit = c;
    for (auto& d : edit.devices) if (d.kind == Kind::C && d.pin[0] == sample.index)
        d.value = std::nextafter(d.value,infinity);
    auto changed = compare(edit);
    assert(changed > 0 && compare(edit) == 0);
    edit.queries.back().to = 1500e-12;
    std::reverse(edit.queries.begin(),edit.queries.end());
    assert(compare(edit) == 0);
    for (auto& d : edit.devices) if (d.kind == Kind::V && d.source.wave == Wave::PWL)
        d.source.args[2] += 1e-12;
    assert(compare(edit) > changed);
    edit.opt.rtol *= .001;
    assert(compare(edit) > 0);
    assert(compare(edit) == 0);
    edit.opt.maxsteps = 1;
    Results rows;
    Stats stats;
    assert(!logic_reuse(edit,rows,stats));
    assert(rows.empty() && stats.steps == 0);
    assert(compare(c) > 0);
    for (auto& d : c.devices) if (d.kind == Kind::NMOS) d.model.gamma = .2;
    assert(compare(c) > 0);
    std::reverse(c.devices.begin(),c.devices.end());
    compare(c);
}

void demand_checks(Circuit c) {
    c.opt.given = true;
    // First observe only the second of two physically equivalent paths.
    // Reversing demand order should require no new trajectory.
    Circuit twins = c;
    for (auto& d : twins.devices) {
        if (d.kind == Kind::V && d.source.wave == Wave::PWL)
            d.source = c.devices[1].source;
        if (d.kind == Kind::C) d.value = 1e-14;
    }
    twins.queries = {c.queries[1]};
    Stats first_stats, next_stats;
    Results first_rows, next_rows;
    assert(logic_reuse(twins,first_rows,first_stats,true));
    twins.queries.push_back(c.queries[0]);
    assert(logic_reuse(twins,next_rows,next_stats,true));
    assert(next_stats.steps == 0 && next_rows[0].value == next_rows[1].value);

    Results full, part;
    Stats a, b;
    assert(logic_auto(c,full,a));
    c.queries.resize(1);
    assert(logic_auto(c,part,b));
    assert(part[0].value == full[0].value && b.steps < a.steps);
    assert(logic_reuse(c,part,b,true));
    assert(part[0].value == full[0].value);
    Query q;
    q.current = true;
    q.metric = Metric::Integral;
    q.to = c.opt.stop;
    q.index = c.devices.front().branch;
    c.queries.push_back(q);
    assert(logic_reuse(c,part,b,true));
    assert(b.steps > 0 && part[0].value == full[0].value);
    assert(logic_auto(c,full,a));
    assert(part[1].value == full[1].value);
    // An ideal source driving only insulated gates has exactly zero charge.
    c.queries[1].index = c.devices[1].branch;
    c.queries.erase(c.queries.begin());
    assert(logic_auto(c,part,b));
    assert(b.steps == 0 && part[0].value == 0);
    // Nothing downstream is observed, but disconnected malformed devices
    // and inconsistent initial states must still invalidate the fast path.
    auto invalid = c;
    invalid.devices.back().ic = 1;
    invalid.devices.push_back(c.devices.back());
    assert(!logic_auto(invalid,part,b));
    invalid = c;
    for (auto& d : invalid.devices) if (d.kind == Kind::PMOS) d.w = infinity;
    assert(!logic_auto(invalid,part,b));
    invalid = c;
    int feedback = invalid.devices.back().pin[0];
    for (auto& d : invalid.devices) if (d.kind == Kind::NMOS) d.pin[1] = feedback;
    assert(!logic_auto(invalid,part,b));
}

int main() {
    event_checks();
    auto c = parse("tests/logic/race.cir");
    session_checks(c);
    demand_checks(c);
    Stats stats;
    Results rows;
    vector<directed::Waveform> selected;
    int node = c.queries[0].index;
    assert(directed::capture(c,{node},selected,rows,stats));
    directed::Window window(0,c.opt.stop,.9,true);
    for (auto& s : selected.front()) window.push(s);
    assert(window.rises.count == 1 && window.rises.last->time == rows[0].value);
    assert(!directed::capture(c,{node,node},selected,rows,stats));
    assert(selected.size() == 1 && !selected.front().empty());
    assert(logic_auto(c,rows,stats));
    assert(stats.method == "logic-radau");
    assert(logic(c,rows,stats,{{0,1}}));
    double gap = rows[1].value-rows[0].value;
    assert(std::abs(gap-0.9994e-15) < .06e-15);
    auto reject = [&](const Circuit& edit) {
        assert(!logic_auto(edit,rows,stats));
        assert(rows[1].value-rows[0].value == gap);
    };
    auto find = [](Circuit& d, Kind k) -> Device& {
        return *std::find_if(d.devices.begin(),d.devices.end(),
                             [=](auto& e){ return e.kind == k; });
    };
    Circuit edit = c;
    edit.queries.front().level = 0;
    reject(edit);
    edit = c;
    find(edit,Kind::PMOS).pin[3] = -1;
    reject(edit);
    edit = c;
    find(edit,Kind::NMOS).model.cgs = 1e-15;
    reject(edit);
    edit = c;
    find(edit,Kind::NMOS).model.vto = 1.6;
    reject(edit);
    edit = c;
    edit.opt.given = true;
    find(edit,Kind::C).ic = 1.81;
    reject(edit);
    edit = c;
    auto& mos = find(edit,Kind::NMOS);
    mos.pin[1] = mos.pin[0];
    reject(edit);
    edit = c;
    find(edit,Kind::NMOS).kind = Kind::D;
    reject(edit);
    assert(!logic(edit,rows,stats,{}));
}
