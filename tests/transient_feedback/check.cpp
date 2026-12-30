#include "transient_feedback.hpp"
#include "feedback_graph.hpp"
#include "bipolar.hpp"
#include "driven_capacitor.hpp"

#include <cassert>
#include <cmath>

using namespace mirch;
using sdirk::Feedback;

namespace {

Device element(Kind kind, int p, int n, int u = -1, int v = -1) {
    Device d;
    d.kind = kind;
    if (kind == Kind::G || kind == Kind::E || kind == Kind::F || kind == Kind::H) d.value = 1;
    d.pin = {p,n,u,v};
    return d;
}

void reachability() {
    // Independent transitive closure on every directed four-node graph.
    for (int mask=0; mask<(1<<12); ++mask) {
        vector<vector<int>> edges(4);
        bool path[4][4]{};
        int bit=0;
        for (int i=0; i<4; ++i) for (int j=0; j<4; ++j) {
            if (i==j) path[i][j]=true;
            else if (mask & (1<<bit++)) {
                edges[i].push_back(j);
                path[i][j]=true;
            }
        }
        auto label=feedback_components(edges);
        for (int k=0; k<4; ++k)
            for (int i=0; i<4; ++i) for (int j=0; j<4; ++j)
                path[i][j] |= path[i][k] && path[k][j];
        for (int i=0; i<4; ++i) for (int j=0; j<4; ++j)
            assert((label[i]==label[j]) == (path[i][j] && path[j][i]));
    }
}

void controllers() {
    Circuit c;
    c.names = {"sense","out","i(Vsense)"};
    c.nodes = 2;
    auto source = element(Kind::V,0,-1);
    source.branch = 2;
    // The resistor closes a path through the sensed branch current, even
    // though the voltage source clamps the apparent control voltage.
    auto follower = element(Kind::F,1,-1);
    follower.control = 2;
    c.devices = {source, follower};
    assert(!Feedback(c,true,false).active());
    c.devices.push_back(element(Kind::R,0,1));
    assert(Feedback(c,true,false).controllers() == vector<bool>({false,false,true}));

    for (Kind kind : {Kind::F,Kind::H}) {
        auto disabled = c;
        disabled.devices[1].kind = kind;
        disabled.devices[1].value = 0;
        assert(!Feedback(disabled,true,false).active());
    }

    // Replacing the current control by that same fixed voltage opens the loop.
    c.devices[1] = element(Kind::G,1,-1,0);
    assert(!Feedback(c,true,false).active());
    c.devices[1] = element(Kind::G,1,-1,1,0);
    Feedback guard(c,true,false);
    assert(guard.controllers() == vector<bool>({true,true,false}));
    for (Kind kind : {Kind::G,Kind::E}) {
        auto disabled = c;
        disabled.devices[1].kind = kind;
        disabled.devices[1].value = 0;
        assert(!Feedback(disabled,true,false).active());
    }
    Vec zero(3), first{.125,.125,0}, last{1,1,0};
    assert(guard.check({0,1,zero,first,last,zero,false},0) == 0);
    last[1] += .001;
    assert(guard.check({0,1,zero,first,last,zero,false},0) > 1);

    // A floating voltage offset can close a feedback path in either
    // direction. Numbering the control first must not hide the loop.
    auto offset = element(Kind::V,0,1);
    offset.branch = 2;
    for (int i : {0,1}) {
        c.devices = {element(Kind::G,1-i,-1,i)};
        assert(!Feedback(c,true,false).active());
        c.devices.push_back(offset);
        assert(Feedback(c,true,false).active());
    }
}

void signed_resistance() {
    Circuit c;
    c.names = {"in", "inv", "out", "i(V1)", "i(E1)"};
    c.nodes = 3;
    auto source = element(Kind::V,0,-1);
    source.branch = 3;
    source.source.wave = Wave::Sin;
    source.source.args = {0,1,1e4};
    auto cap = element(Kind::C,0,1);
    cap.value = 1e-9;
    auto resistor = element(Kind::R,1,2);
    resistor.value = 1e4;
    auto amp = element(Kind::E,2,-1,-1,1);
    amp.branch = 4;
    amp.value = 1e5;
    c.devices = {source,cap,resistor,amp};
    Stats stats;
    // Looking back from C, Rth = R/(1+A). Inverting the feedback
    // changes its sign. At A=-1 the static problem is singular.
    assert(DrivenCapacitor{}.stable(c,stats));
    for (double gain : {-1e5,-1.}) {
        c.devices.back().value = gain;
        assert(!DrivenCapacitor{}.stable(c,stats));
    }
    c.devices.back() = amp;
    c.devices.push_back(cap);
    assert(!DrivenCapacitor{}.stable(c,stats));
}

void local_drive() {
    Circuit c;
    c.names = {"gate","in","i(Vin)"};
    c.nodes = 2;
    auto source = element(Kind::V,1,-1);
    source.branch = 2;
    source.source.wave = Wave::PWL;
    c.devices = {element(Kind::NMOS,0,0),source};
    Vec zero(3), first{1e-10,0,0}, last{1e-9,0,0}, forcing{0,0,1};
    Feedback::Trial trial{0,1,zero,first,last,forcing,true};
    // A remote ramp must not obscure a quiet regenerative seed.
    assert(Feedback(c,true,false).check(trial,0) > 1);
    c.devices.push_back(element(Kind::R,1,0));
    assert(Feedback(c,true,false).check(trial,0) < 1);
}

// For y' = 2t, two unit steps have endpoint increments 1 and 3.
// The implicit first stage evaluates 2t at t+g and advances by g.
// The two defects a-g*b agree, so the second step can use curvature.
void history() {
    Circuit c;
    c.names = {"gate","i(L)"};
    c.nodes = 1;
    auto inductor = element(Kind::L,0,-1);
    inductor.branch = 1;
    c.devices = {element(Kind::NMOS,0,0),inductor};
    const double g = 1 - std::sqrt(.5);
    Vec zero(2), a{2*g*g,0}, b{1,0}, next{2*g*(1+g),0}, end{3,0};
    Feedback::Trial trial{1,2,b,next,end,zero,true};
    Feedback guard(c,true,false);
    assert(guard.check(trial,0) > 1);
    guard.commit(a,b,1,false);
    double smooth = guard.check(trial,0);
    assert(smooth < 1e-9);
    assert(guard.check(trial,.75) == .75); // preserve an earlier test's limit
    Vec bad{-1,0};
    assert(guard.check({1,2,b,bad,end,zero,true},0) > 1);
    assert(guard.check(trial,0) == smooth); // a rejected trial must not advance history
    Feedback corner(c,true,false);
    corner.commit(a,b,1,true);
    assert(corner.check(trial,0) > 1);

    // At lambda*h=1/g² the endpoint of y'=lambda*y repeats despite
    // growth. The identical defects alone would bless this alias.
    Feedback alias(c,true,false);
    Vec pole{1/(g-1),0};
    alias.commit(pole,zero,1,false);
    assert(alias.check({1,2,b,pole,zero,zero,true},0) > 1);

    // Sense the winding voltage with a controlled source. As for
    // the transistor, smooth curvature is eligible but the growing
    // mode above the stage pole must never use the alias.
    Circuit coupled = c;
    coupled.devices[0] = element(Kind::G,0,-1,0);
    Feedback winding(coupled,true,false);
    assert(winding.check(trial,0) > 1);
    winding.commit(a,b,1,false);
    assert(winding.check(trial,0) < 1e-9);
    winding.commit(pole,zero,1,false);
    assert(winding.check({1,2,b,pole,zero,zero,true},0) > 1);

    // The same smooth voltage cannot relax a sampled current integral
    // when stage quadrature disagrees with the endpoint trapezoid.
    Query& q = c.queries.emplace_back();
    q.index = 1;
    q.metric = Metric::Integral;
    q.current = true;
    q.from = 1;
    q.to = 2;
    next[1] = 1e-6;
    Feedback sampled(c,false,true), stage(c,false,false);
    sampled.commit(a,b,1,false);
    stage.commit(a,b,1,false);
    assert(sampled.check(trial,0) > 1);
    assert(stage.check(trial,0) == smooth);
    assert(sampled.check({2,3,b,next,end,zero,true},0) == smooth);
}

void bipolar_motion() {
    Circuit c;
    c.names = {"base","collector","emitter","substrate"};
    c.nodes = 4;
    for (Kind kind : {Kind::NPN,Kind::PNP}) {
        auto d = element(kind,1,0,2,3);
        auto model = std::make_shared<Bipolar>();
        model->cje = 2e-12;
        model->cjc = 1e-12;
        d.model.bipolar = model;
        c.devices = {d};
        Vec zero(4), first{0,1e-10,0,0}, last{0,1e-9,0,0};
        Feedback::Trial trial{1,2,zero,first,last,zero,true};
        auto check = [&](Vec previous, bool corner = false) {
            Feedback guard(c,false,false);
            Vec stage = previous;
            for (double& x : stage) x *= sdirk::gamma;
            guard.commit(stage,previous,1,corner);
            return guard.check(trial,0);
        };
        // Vbc is already moving. Only Vbe motion from this same
        // transistor can enter the coupled base-charge scale.
        Vec moving{0,1e-9,1e-6,0};
        assert(check(moving) < 1);
        assert(check({0,0,1e-6,0}) > 1);
        assert(check({0,1e-9,0,1e-6}) > 1);
        assert(check({1e-6,1.001e-6,1e-6,0}) > 1);
        assert(check(moving,true) > 1);
        first[1] *= -1;
        assert(check(moving) > 1);
        first[1] *= -1;
        model->cje = 0;
        assert(check(moving) > 1);
    }
}

void compact_roundoff() {
    Circuit c;
    c.names = {"gate", "source", "body"};
    c.nodes = 3;
    c.opt.rtol = 2e-6;
    c.opt.atol = 2e-9;
    auto d = element(Kind::NMOS,0,0,1,2);
    d.model.level = 107;
    c.devices = {d};
    Feedback guard(c,false,false);
    Vec zero(3), bias{0,0,1}, first{1e-14,0,0}, last{-1e-14,0,0};
    // An active gate sees charge roundoff from the body bias. Keep
    // quiet starts, common translations and resolvable reversals strict.
    Feedback::Trial trial{1,2,bias,first,last,zero,true};
    assert(guard.check(trial,0) > 1);
    guard.commit(zero,Vec{1e-12,0,0},1,true);
    assert(guard.check(trial,0) < 1);
    Vec common(3,.1);
    assert(guard.check({1,2,common,first,last,zero,true},0) > 1);
    first[0] = 1e-10;
    last[0] = -1e-10;
    assert(guard.check(trial,0) > 1);
}

} // namespace

int main() {
    reachability();
    controllers();
    signed_resistance();
    local_drive();
    history();
    bipolar_motion();
    compact_roundoff();
}
