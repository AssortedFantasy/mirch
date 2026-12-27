#include "transient_feedback.hpp"

#include <cassert>
#include <cmath>

using namespace mirch;
using sdirk::Feedback;

namespace {

Device element(Kind kind, int p, int n, int u = -1, int v = -1) {
    Device d;
    d.kind = kind;
    d.pin = {p,n,u,v};
    return d;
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

    // Replacing the current control by that same fixed voltage opens the loop.
    c.devices[1] = element(Kind::G,1,-1,0);
    assert(!Feedback(c,true,false).active());
    c.devices[1] = element(Kind::G,1,-1,1,0);
    Feedback guard(c,true,false);
    assert(guard.controllers() == vector<bool>({true,true,false}));
    Vec zero(3), first{.125,.125,0}, last{1,1,0};
    assert(guard.check({0,1,zero,first,last,zero,false},0) == 0);
    last[1] += .001;
    assert(guard.check({0,1,zero,first,last,zero,false},0) > 1);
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

} // namespace

int main() {
    controllers();
    local_drive();
    history();
}
