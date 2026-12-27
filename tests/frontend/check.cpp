#include "error.hpp"
#include "frontend.hpp"
#include "session.hpp"

#include <cassert>

using namespace mirch;
namespace {
template<class F> void fails(const string& code, F f) {
    try { f(); assert(false); }
    catch (const Error& e) { assert(e.code == code); }
}
}

int main() {
    Session session;
    InputSpec spec;
    spec.argument("examples/filter.mi");
    spec.argument("dut.r=2kOhm");
    spec.experiment = "bandwidth";
    spec.asks = {"Extra = mag(tone.v(dut.output))"};
    BoundCase checked(spec,&session);
    checked.prepare_models();
    checked.require_primitive("test");
    const auto& c = checked.circuit();
    assert(checked.typed() && checked.design());
    assert(checked.node("dut.ref") == -1);
    assert(checked.node("dut.output") == checked.node("out"));
    assert(c.queries.at(checked.observation("Extra")).index == checked.node("out"));
    assert(c.devices.at(checked.device("dut.feed")).value == 2000);
    assert(checked.quantity("1MHz",mi::frequency_dim,"frequency") == 1e6);
    fails("E_UNIT", [&] { checked.quantity("1V",mi::frequency_dim,"frequency"); });
    fails("E_PROBE", [&] { checked.observation("extra"); });
    fails("E_DEVICE", [&] { checked.device("dut.Feed"); });
    fails("E_NODE", [&] { checked.node("Out"); });

    InputSpec replay;
    replay.path = "-";
    replay.experiment = "charge";
    BoundCase other(replay,&session);
    assert(other.typed() && other.circuit().devices.at(other.device("dut.feed")).value == 1000);
    fails("E_PROBE", [&] { other.require_primitive("test"); });
    fails("E_PROBE", [&] { other.observation("Extra"); });
    replay.legacy = true;
    fails("E_OPTION", [&] { BoundCase bad(replay,&session); });
    assert(session.typed_snapshot()); // rejected frozen request preserves source
    spec.legacy = true;
    fails("E_OPTION", [&] { BoundCase bad(spec,&session); });
    assert(!session.typed_snapshot()); // rejected named replacement clears it

    InputSpec deck;
    deck.path = "bench/noise/divider.cir";
    deck.asks = {"Extra v(out,in) mag"};
    BoundCase native(deck,&session);
    assert(!native.typed() && !native.design());
    assert(native.node("0") == -1);
    assert(native.circuit().devices.at(native.device("r2")).pin[0] == native.node("OUT"));
    assert(native.circuit().queries.at(native.observation("extra")).negative == native.node("IN"));
    assert(native.quantity("1Meg",mi::frequency_dim,"frequency") == 1e6);
    auto standalone = BoundCase(deck);
    auto moved = std::move(standalone);
    assert(moved.circuit().queries.size() == 2);
}
