#pragma once

#include "basis.hpp"
#include "../behavior_events.hpp"
#include "../device_plan.hpp"
#include <algorithm>
#include <complex>
#include <cmath>
#include <optional>
#include <set>
#include <tuple>

namespace mirch::rf {
// For constant threshold, cutoff and saturation exchange at the zeros
// of Vgs-Vto and Vgd-Vto. Without modulation the signed current is the
// difference of two clipped squares, smooth through a D/S exchange.
// Only the |Vds| factor needs the third surface. Share common boundaries.
using Surface = std::tuple<int,int,double>;
inline bool body_switch(const Device& d) {
    return (d.kind == Kind::NMOS || d.kind == Kind::PMOS) &&
           d.model.level == 1 && d.model.gamma != 0 && d.pin[0] != d.pin[2];
}
// A behavioral knot with a control a*V(p,n)+b and a constant
// threshold has the same trigonometric root problem as MOS cutoff.
// Recognize that form from the parsed graph, including instance values.
// Other controls keep the ordinary sampled projection.
inline void behavior_surfaces(const Device& d, std::set<Surface>& surfaces) {
    if (!d.physics || !d.physics->guarded) return;
    const auto& data = *d.physics;
    auto law = data.model->build.target<BehaviorLaw>();
    if (!law) return;
    struct Affine {
        int p = -1, n = -1;
        double gain = 0, bias = 0;
        Affine scaled(double a) const { return {p,n,a*gain,a*bias}; }
    };
    vector<std::optional<Affine>> terms;
    terms.reserve(law->graph.size());
    for (const auto& node : law->graph.nodes()) {
        auto form = [&]() -> std::optional<Affine> {
            if (node.op == IrOp::Const) return Affine{-1,-1,0,node.value};
            if (node.op == IrOp::Param) return Affine{-1,-1,0,data.params[node.index]};
            if (node.op == IrOp::Sub) {
                auto& a = law->graph.node(node.a);
                auto& b = law->graph.node(node.b);
                if (a.op == IrOp::Var && b.op == IrOp::Var)
                    return Affine{data.resolved_pins[a.index],data.resolved_pins[b.index],1,0};
            }
            if (node.a < 0 || !terms[node.a]) return {};
            auto x = *terms[node.a];
            if (node.op == IrOp::Neg) return x.scaled(-1);
            if (node.b < 0 || !terms[node.b]) return {};
            auto y = *terms[node.b];
            if (node.op == IrOp::Mul) {
                if (!x.gain) return y.scaled(x.bias);
                if (!y.gain) return x.scaled(y.bias);
            }
            if (node.op == IrOp::Div && !y.gain && y.bias) return x.scaled(1/y.bias);
            if (node.op == IrOp::Add || node.op == IrOp::Sub) {
                if (node.op == IrOp::Sub) y = y.scaled(-1);
                if (y.gain) std::swap(x,y);
                if (!y.gain) { x.bias += y.bias; return x; }
            }
            return {};
        };
        terms.push_back(form());
    }
    for (const auto& g : law->boundaries) {
        if (g.surface == BehaviorLaw::Surface::Bin || g.surface == BehaviorLaw::Surface::Phase ||
            !terms[g.positive] || !terms[g.negative]) continue;
        auto x = *terms[g.positive], y = *terms[g.negative];
        if (y.gain) std::swap(x,y);
        if (x.p == x.n || !x.gain || y.gain || !std::isfinite(x.gain)) continue;
        double threshold = (y.bias-x.bias)/x.gain;
        if (std::isfinite(threshold)) surfaces.emplace(x.p,x.n,threshold);
    }
}

inline vector<Surface> switching_surfaces(const Circuit& c) {
    std::set<Surface> unique;
    for (const auto& d : c.devices) {
        behavior_surfaces(d,unique);
#ifdef MIRCH_BSIM4
        // BSIM4 changes orientation on the intrinsic channel, behind
        // the drain and source contacts. Leave tunneling on its own grid.
        if (c.opt.harmonics2 && d.bsim && !d.bsim_gate_current) {
            auto pins = bsim_intrinsic_pins(d);
            if (pins[0] != pins[2]) unique.emplace(pins[0],pins[2],0.);
        }
#endif
        if ((d.kind != Kind::NMOS && d.kind != Kind::PMOS) ||
            d.model.level != 1 || d.pin[0] == d.pin[2]) continue;
        auto [drain,gate,source,body] = d.pin;
        if (d.model.gamma != 0) {
            if (!c.opt.harmonics2) continue;
            unique.emplace(drain,source,0.);
            double sign = d.kind == Kind::NMOS ? 1 : -1;
            for (int active : {source,drain}) if (active != body) {
                unique.emplace(active,body,0.);
                unique.emplace(active,body,-sign*2*d.model.phi);
            }
            continue;
        }
        unique.emplace(gate,source,d.model.vto);
        unique.emplace(gate,drain,d.model.vto);
        if (d.model.lambda != 0) unique.emplace(drain,source,0.);
    }
    return {unique.begin(),unique.end()};
}

// For a single-axis drive, the signed voltage separating two regions
// is itself a real trigonometric polynomial of known degree. Isolate zeros
// independently of the quadrature nodes, even when both grids would sample
// the same region. Each pair of endpoints bounds the secant error by
// max |v''| * width^2 / 8 and the slope error by max |v''| * width / 2.
class Boundaries {
    Spectrum wave;
    double curvature = 0, sixth = 0, roundoff = 0;
    int budget = 1 << 18;

    struct Point { double f, d2, d4; };
    Point evaluate(double t) {
        if (--budget < 0)
            throw Error("E_HB_ALIAS", "Too many unresolved switching boundaries.");
        Complex z = std::polar(1.,t), sum{}, d2{}, d4{};
        for (int h = int(wave.size())-1; h > 0; --h) {
            sum = (sum+wave[h])*z;
            Complex v = wave[h]*double(h*h);
            d2 = (d2-v)*z;
            d4 = (d4+v*double(h*h))*z;
        }
        return {wave[0].real()+2*sum.real(),2*d2.real(),2*d4.real()};
    }

    void split(double a, double b, Point left, Point right) {
        double fa = left.f, fb = right.f;
        // Apply the same interpolation bound to the curvature itself.
        // A global bound alone can spend millions of splits on a flat
        // contact such as (1-cos(t))^2. Stop at voltage roundoff.
        double w2 = (b-a)*(b-a);
        double d4 = std::max(std::abs(left.d4),std::abs(right.d4)) + sixth*w2/8;
        double d2 = std::max(std::abs(left.d2),std::abs(right.d2)) + d4*w2/8;
        double bend = std::min(d2,curvature)*w2;
        if (std::min(fa,fb) > bend/8 || std::max(fa,fb) < -bend/8) return;
        if (std::max(std::abs(fa),std::abs(fb)) + bend/8 <= roundoff) {
            cuts.push_back((a+b)/2);
            return;
        }
        if (std::abs(fb-fa) > bend/2) {
            if (fa == 0) cuts.push_back(a);
            else if (fb == 0) cuts.push_back(b);
            else if (std::signbit(fa) != std::signbit(fb)) {
                // Monotone on this arc, so there is exactly one crossing.
                while (b-a > 8*std::numeric_limits<double>::epsilon()) {
                    double mid = (a+b)/2;
                    if (std::signbit(evaluate(mid).f) == std::signbit(fa)) a = mid;
                    else b = mid;
                }
                cuts.push_back((a+b)/2);
            }
            return;
        }
        if (b-a <= 8*std::numeric_limits<double>::epsilon()) {
            cuts.push_back(a);
            return;
        }
        double mid = (a+b)/2;
        Point point = evaluate(mid);
        split(a,mid,left,point);
        split(mid,b,point,right);
    }
public:
    Vec cuts{0,turn};

    template<class Coefficient>
    void add(int count, Coefficient get, int p, int n, double threshold) {
        if (p == n) return;
        trace(count,[&](int h){ return get(p,h) - get(n,h) - (h ? 0 : threshold); });
    }

    template<class Coefficient>
    void trace(int count, Coefficient coefficient) {
        wave.resize(count);
        wave[0] = coefficient(0);
        double swing = 0;
        curvature = sixth = 0;
        int order = 0;
        for (int h = 1; h < count; ++h) {
            wave[h] = coefficient(h);
            if (wave[h] == 0.) continue;
            order = h;
            swing += 2*std::abs(wave[h]);
            curvature += 2*std::abs(wave[h])*h*h;
            sixth += 2*std::abs(wave[h])*h*h*h*h*h*h;
        }
        if (!std::isfinite(sixth) || !std::isfinite(wave[0].real()))
            throw Error("E_HB_RANGE", "Nonfinite switching boundary.");
        if (std::abs(wave[0].real()) >= swing) return;
        wave.resize(order+1);
        roundoff = 8*std::numeric_limits<double>::epsilon()*swing;
        Point start = evaluate(0);
        split(0,turn,start,start);
    }
};

// With body effect, cutoff and saturation occur when u = sign*(Vg-Vpin-Vto)
// equals the threshold shift of the active source. The clipped and tangent
// pieces are linear. On the square-root piece, squaring gives a polynomial
// of twice the order. Discard roots outside the physical branch. D/S
// and body-law transitions already have their own cuts.
template<class Coefficient>
void body_cuts(Boundaries& boundaries, const Device& d, int h, Coefficient get) {
    auto [drain,gate,source,body] = d.pin;
    double sign = d.kind == Kind::NMOS ? 1 : -1;
    double gamma = d.model.gamma, root = std::sqrt(d.model.phi);
    enum Piece { Clip, Tangent, Root };
    for (int pin : {source,drain}) {
        auto u = [&](int k) {
            return sign*(get(gate,k)-get(pin,k)-(k ? 0 : d.model.vto));
        };
        auto trace = [&](int count, auto coefficient, Piece piece, int active) {
            auto& cuts = boundaries.cuts;
            size_t first = cuts.size();
            boundaries.trace(count,coefficient);
            auto outside = [&](double phase) {
                Complex z = std::polar(1.,phase);
                auto drop = [&](int a, int b) {
                    Complex v{};
                    for (int k = h; k > 0; --k) v = (v+(get(a,k)-get(b,k)))*z;
                    return sign*((get(a,0)-get(b,0)).real()+2*v.real());
                };
                double s = drop(source,body), r = drop(drain,body);
                double vsb = std::min(s,r);
                if (piece == Clip) return vsb > -2*d.model.phi;
                if ((active == source ? s : r) > vsb) return true;
                if (piece == Tangent) return vsb > 0 || vsb < -2*d.model.phi;
                return vsb < 0 || drop(gate,pin)-sign*d.model.vto < -gamma*root;
            };
            cuts.erase(std::remove_if(cuts.begin()+first,cuts.end(),outside),cuts.end());
        };
        trace(h+1,[&](int k) { return u(k)+(k ? 0 : gamma*root); },Clip,-1);
        // Expand (u + gamma*root)^2 - gamma^2*(phi + Vsb) so the
        // constant terms cancel before rounding at small overdrive.
        Spectrum square(2*h+1);
        for (int k = 0; k <= 2*h; ++k)
            for (int j = k-h; j <= h; ++j)
                square[k] += u(j)*u(k-j);
        for (int active : {source,drain}) {
            auto vsb = [&](int k) { return sign*(get(active,k)-get(body,k)); };
            trace(h+1,[&](int k) { return u(k)-gamma*vsb(k)/(2*root); },Tangent,active);
            trace(2*h+1,[&](int k) {
                return k > h ? square[k] : square[k]+gamma*(2*root*u(k)-gamma*vsb(k));
            },Root,active);
        }
    }
}

// The device stamps are unchanged. On each constant-threshold MOS arc
// the channel current is cubic at most in the terminal voltages, and
// slopes are quadratic. Including the Fourier test function, neither
// integrand exceeds order 4*harmonics. For body effect, diodes and
// compact models this only sets a starting density. Always test again
// on finer panels before accepting the projection.
struct Panels {
    struct Node { Complex z; double weight; };
    vector<Node> rule;
    int order, bins;

    Panels(const Options& opt, const Basis& b, const Grid& g, const Vec& x,
           const vector<Surface>& surfaces, const Vec& extra, bool prescribed)
           : order(opt.harmonics), bins(g.a.n) {
        if (g.b.n != 1) return;
        Boundaries boundaries;
        auto get = [&](int i, int h) { return i < 0 ? Complex{} : b.get(x,h,i); };
        for (auto [p,n,threshold] : surfaces) boundaries.add(b.count(),get,p,n,threshold);
        boundaries.cuts.insert(boundaries.cuts.end(),extra.begin(),extra.end());
        if (boundaries.cuts.size() == 2) return;
        build(boundaries.cuts,opt.samples,!extra.empty(),prescribed);
    }

    // A 20-point Gauss panel spans up to 3.7 cycles of the highest
    // mode (4h). Each half then needs at most 14 points. For a unit
    // sinusoid over r cycles, the mean error of an n-point rule is
    // bounded by (n!)^4 * (2 pi r)^(2n) / ((2n+1) * ((2n)!)^3).
    // Each of the five (n,r) choices below keeps this under 6e-17.
    static int strip_count(int h) { return (40*h+36)/37; }

    static int strip_width(int h, int size, const vector<Surface>& surfaces, const Circuit& c) {
        // Each cut adds at most one panel. Each order-h surface has at
        // most 2h roots. A body-dependent device adds, for each end, one
        // clip and two tangent equations plus two order-2h squares.
        long long count = surfaces.size();
        for (const auto& d : c.devices) if (body_switch(d)) count += 2*(1+2+2*2);
        int refinement = size/round_grid(std::max(16,4*h+1));
        return int(std::min(1LL<<20,20LL*(strip_count(h)+2*h*count)*refinement));
    }

    // At fixed second phase each surface is a one-dimensional
    // trigonometric polynomial again. Its coefficients are the
    // columns already synthesized by the second-axis inverse FFT.
    template<class Coefficient>
    Panels(int h, int size, const vector<Surface>& surfaces, Coefficient get, const Circuit& c)
        : order(h), bins(size) {
        Boundaries boundaries;
        for (auto [p,n,threshold] : surfaces) boundaries.add(h+1,get,p,n,threshold);
        for (const auto& d : c.devices) if (body_switch(d)) body_cuts(boundaries,d,h,get);
        build(boundaries.cuts,0,true,false,true);
    }

    void build(Vec& cuts, int samples, bool adaptive, bool prescribed, bool strip = false) {
        std::sort(cuts.begin(),cuts.end());
        // Positive nodes and weights of the symmetric Gauss-Legendre rule.
        constexpr double roots[] = {.12523340851146892,.3678314989981802,.5873179542866175,
                                    .7699026741943047,.9041172563704749,.9815606342467192};
        constexpr double weights[] = {.2491470458134028,.2334925365383548,.2031674267230659,
                                      .1600783285433462,.1069393259953184,.04717533638651183};
        // An explicit samples request counts points, not panels. Preserve
        // the ratio between the base grid and each doubled-grid test.
        int initial = round_grid(std::max({16,4*order+1,samples}));
        int count = strip ? strip_count(order) : std::max(4*order+1,(initial+11)/12);
        // Slope cuts on a prescribed gate already locate narrow knees.
        // Try a six-point rule only on that first adaptive mesh. Keep
        // the full twelve points on each half-panel of the independent
        // refinement, on loaded gates and for explicit sample counts.
        constexpr double short_roots[] = {.23861918608319691,.6612093864662645,.932469514203152};
        constexpr double short_weights[] = {.46791393457269104,.3607615730481386,.17132449237917036};
        constexpr double long_roots[] = {.10805494870734367,.31911236892788974,.5152486363581541,
                                         .6872929048116855,.827201315069765,.9284348836635735,
                                         .9862838086968123};
        constexpr double long_weights[] = {.2152638534631578,.2051984637212956,.18553839747793782,
                                           .15720316715819355,.12151857068790319,.08015808715976021,
                                           .03511946033175186};
        constexpr double wide_roots[] = {.07652652113349733,.22778585114164508,.37370608871541955,
                                          .5108670019508271,.636053680726515,.7463319064601508,
                                          .8391169718222188,.9122344282513259,.9639719272779138,
                                          .9931285991850949};
        constexpr double wide_weights[] = {.15275338713072585,.14917298647260375,.14209610931838205,
                                            .13168863844917663,.11819453196151842,.10193011981724044,
                                            .08327674157670475,.06267204833410906,.04060142980038694,
                                            .017614007139152118};
        constexpr double eight_roots[] = {.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363};
        constexpr double eight_weights[] = {.362683783378362,.31370664587788727,.22238103445337448,.10122853629037626};
        bool brief = prescribed && adaptive && !samples && bins == initial;
        for (size_t i = 1; i < cuts.size(); ++i) {
            double width = cuts[i] - cuts[i-1];
            // Refine even the narrowest adaptive panel. Increasing
            // the global density alone could leave it unchanged.
            int panels = !adaptive ? int(std::ceil(count*(bins/initial)*(width/turn)))
                                   : int(std::ceil(count*(width/turn)))*(bins/initial);
            if (panels == 0) continue;
            // Use fewer points on short arcs and independent halves.
            double turns = 4*order*(width/turn)/panels;
            struct Rule { int pairs; const double* points; const double* scale; };
            Rule rule6{3,short_roots,short_weights}, rule12{6,roots,weights};
            Rule rule8{4,eight_roots,eight_weights};
            Rule rule14{7,long_roots,long_weights}, rule20{10,wide_roots,wide_weights};
            auto [pairs,points,scale] = !strip ? (brief ? rule6 : rule12) :
                turns <= .1 ? rule6 : turns <= .4 ? rule8 : turns <= 1.25 ? rule12 :
                turns <= 1.85 ? rule14 : rule20;
            if (rule.size() + 2LL*pairs*panels > 1<<20)
                throw Error("E_HB_SIZE", "Too many HB quadrature panels.");
            double r = width/(2*panels);
            for (int k = 0; k < panels; ++k) {
                double center = cuts[i-1]+(2*k+1)*r;
                for (int j = 0; j < pairs; ++j)
                    for (int side : {-1,1})
                        rule.push_back({std::polar(1.,center+side*r*points[j]), r/turn*scale[j]});
            }
        }
    }

    // A two-tone strip reserves scratch space ahead of its columns.
    // One-tone transforms need separate input and output buffers.
    void synthesize(Spectrum& y, const Strips& strips, int row = -1) const {
        Spectrum buffer(row < 0 ? rule.size() : 0);
        auto& samples = row < 0 ? buffer : y;
        for (size_t t = 0; t < rule.size(); ++t) {
            Complex v{};
            for (int h = order; h > 0; --h) v = (v+y[strips.index(h,row)])*rule[t].z;
            samples[t] = y[strips.index(0,row)].real() + 2*v.real();
        }
        if (row < 0) y.swap(buffer);
    }

    void project(Spectrum& y, const Strips& strips, int row = -1, bool slopes = true) const {
        if (y.empty()) return;
        // Jacobian convolution needs modes through the sum of two orders.
        int limit = slopes ? 2*order : order;
        Spectrum buffer(row < 0 ? bins : 0);
        auto& coeff = row < 0 ? buffer : y;
        for (size_t t = 0; t < rule.size(); ++t) {
            Complex term = y[t].real()*rule[t].weight;
            y[t] = 0;
            if (term == 0.) continue;
            Complex z = std::conj(rule[t].z);
            for (int h = 0; h <= limit; ++h) {
                coeff[strips.index(h,row)] += term;
                term *= z;
            }
        }
        for (int h = 1; h <= limit; ++h)
            coeff[strips.index(-h,row)] = std::conj(coeff[strips.index(h,row)]);
        if (row < 0) y.swap(buffer);
    }
};
} // namespace mirch::rf
