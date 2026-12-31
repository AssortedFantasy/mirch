#include "stamp.hpp"
#include "dc.hpp"
#include "system.hpp"
#include "bipolar.hpp"
#include "bipolar_input.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

using namespace mirch;

namespace {
Circuit intrinsic(Kind kind, double area, int substrate, double temp) {
    Circuit c;
    c.names = {"collector","base","emitter","substrate"};
    c.nodes = 4;
    c.opt.temp_c = temp;
    Device& d = c.devices.emplace_back();
    d.pin = {0,1,2,3};
    d.name = "Q1";
    d.kind = kind;
    d.value = area;
    auto m = std::make_shared<Bipolar>();
    m->is = 1e-15;
    m->bf = 145; m->br = 6;
    m->nf = 1.02; m->nr = 1.04;
    m->vaf = 80; m->var = 20;
    m->ikf = .015; m->ikr = .004;
    m->nkf = 0.63;
    m->ise = 3e-14; m->isc = 5e-13;
    m->tf = 200e-12; m->tr = 4e-9;
    m->xtf = 1.5; m->vtf = 5; m->itf = 4e-3;
    m->cje = 3e-12; m->cjc = 1e-12;
    m->cjs = 2e-12; m->mjs = 0.37;
    m->iss = 5e-15; m->ns = 1.2; m->subs = substrate;
    m->tnom = 25; m->xtb = 1.7;
    d.model.bipolar = m;
    input::expand_bipolar(c);
    return c;
}

void close(const char* label, double got, double want, double eps) {
    if (!(std::abs(got-want) <= eps)) {
        std::cerr.precision(17);
        std::cerr << label << " observed " << got << ", expected " << want
                  << " within " << eps << "\nReplay out/check-bipolar\n";
        std::abort();
    }
}

double partial(const Entries& jac, int row, int col) {
    double sum = 0;
    for (auto e : jac) if (e.row == row && e.col == col) sum += e.value;
    return sum;
}

void transit_knee() {
    // At Vbe=0 the diffusion charge is continuous but has distinct
    // one-sided slopes. Compare each to the corresponding charge step.
    for (auto kind : {Kind::NPN,Kind::PNP}) {
        auto c = intrinsic(kind,1,1,27);
        auto model = std::make_shared<Bipolar>();
        model->is = 1e-14;
        model->tf = 1e-6;
        model->vaf = 50;
        model->xtf = 5;
        model->vtf = 10;
        c.devices.front().model.bipolar = model;
        input::expand_bipolar(c);
        double sign = kind == Kind::NPN ? 1 : -1;
        double vt = c.devices.front().model.bipolar->vt;
        double left = 1e-20/vt;
        double right = left*1.1*(1+5*std::exp(-5./14.4));
        constexpr double h = 1e-9;
        for (double v : {-h,0.,h}) {
            System s;
            stamp(c,{sign*5,sign*v,0,0},0,s);
            double slope = v > 0 ? right : left;
            close("one-sided diffusion slope",partial(s.dq,1,1),slope,5e-8*slope);
            close("one-sided diffusion charge",s.q[1],sign*v*slope,3e-8*h*slope);
        }
    }
}

void temperature_range() {
    // Both the common IS multiplier and beta underflow before scaling.
    // NE=NC=1 makes ISE*BF and ISC*BR follow the transport law exactly.
    auto c = intrinsic(Kind::NPN,1,1,27);
    c.opt.temp_c = -258;
    auto model = std::make_shared<Bipolar>();
    model->is = model->iss = model->bf = model->br = 1e200;
    model->ise = model->isc = model->ne = model->nc = 1;
    model->xtb = 250;
    c.devices.front().model.bipolar = model;
    input::expand_bipolar(c);
    const auto& m = *c.devices.front().model.bipolar;
    close("cold substrate",m.iss,m.is,0);
    close("cold emitter leakage",m.ise*m.bf,m.is,1e-12*m.is);
    close("cold collector leakage",m.isc*m.br,m.is,1e-12*m.is);
}

void check(const Circuit& c, const Vec& x) {
    System s;
    stamp(c,x,0,s);
    // At ordinary bias the refined and scalar paths must agree even
    // with recombination, high injection and the substrate enabled.
    DCNodes wide;
    wide.v.assign(x.begin(),x.end());
    Vec currents;
    System refined;
    stamp_refined(c,x,wide,refined,currents);
    for (int i=0; i<c.nodes; ++i)
        close("refined terminal current",refined.f[i],s.f[i],1e-14*currents[i]);
    for (auto y : {&s.f,&s.q}) {
        double norm = 0, sum = 0;
        for (double z : *y) {
            norm += std::abs(z);
            sum += z;
        }
        close("terminal conservation",sum,0,1e-14*norm);
    }
    for (int k=0; k<4; ++k) {
        for (auto jac : {&s.df,&s.dq}) {
            double sum = 0, norm = 0;
            for (auto e : *jac) if (e.col == k) {
                sum += e.value;
                norm += std::abs(e.value);
            }
            close("Jacobian conservation",sum,0,1e-14*norm);
        }
        // Each differential charge term must have an exact return.
        // Also require invariance under a common voltage shift.
        for (bool column : {false,true}) {
            Vec plus, minus;
            for (auto e : s.dq) if ((column ? e.col : e.row)==k && e.value)
                (e.value>0 ? plus : minus).push_back(std::abs(e.value));
            std::sort(plus.begin(),plus.end());
            std::sort(minus.begin(),minus.end());
            assert(plus==minus);
        }
        constexpr double h = 1e-6;
        Vec y = x;
        System plus, minus;
        y[k] += h;
        stamp(c,y,0,plus);
        y[k] = x[k]-h;
        stamp(c,y,0,minus);
        for (int row=0; row<4; ++row) {
            auto secant = [&](const Entries& jac, const Vec& p, const Vec& m) {
                double slope = partial(jac,row,k);
                double rounding = 2e-15*(std::abs(p[row])+std::abs(m[row]))/h;
                close("central derivative",(p[row]-m[row])/(2*h),slope,
                      1e-7*std::abs(slope)+rounding);
            };
            secant(s.df,plus.f,minus.f);
            secant(s.dq,plus.q,minus.q);
        }
    }
}

} // namespace

int main() {
    temperature_range();
    transit_knee();
    // Cutoff, active, high injection, saturation and reverse active.
    for (auto [vbe,vbc] : {std::pair{-0.12,-0.4}, {0.63,-2.7}, {0.83,-2.0},
                           {0.77,0.68}, {-0.26,0.68}, {0.15,0.1}}) {
        for (int subs : {-1,1}) for (double temp : {-40.,27.,125.}) {
            auto npn = intrinsic(Kind::NPN,1,subs,temp);
            auto pnp = intrinsic(Kind::PNP,2,subs,temp);
            Vec x{-vbc,0,-vbe,(subs > 0 ? -vbc : 0)+subs*0.21};
            check(npn,x);
            System a, b;
            stamp(npn,x,0,a);
            for (auto& v : x) v = -v;
            check(pnp,x);
            stamp(pnp,x,0,b);
            for (int i=0; i<4; ++i) {
                close("polarity and area, current", b.f[i], -2*a.f[i], 0);
                close("polarity and area, charge", b.q[i], -2*a.q[i], 0);
            }
        }
    }
}
