#pragma once

#include "basis.hpp"
#include <algorithm>
#include <complex>
#include <cmath>
#include <set>
#include <tuple>

namespace mirch::rf {
// For constant threshold, cutoff and saturation exchange at the zeros
// of Vgs-Vto and Vgd-Vto. Without modulation the signed current is the
// difference of two clipped squares, smooth through a D/S exchange.
// Only the |Vds| factor needs the third surface. Share common boundaries.
using Surface = std::tuple<int,int,double>;
inline vector<Surface> mos_surfaces(const Circuit& c) {
    std::set<Surface> unique;
    for (const auto& d : c.devices) {
        if ((d.kind != Kind::NMOS && d.kind != Kind::PMOS) ||
            d.model.level != 1 || d.model.gamma != 0 || d.pin[0] == d.pin[2]) continue;
        auto [drain,gate,source,body] = d.pin;
        unique.emplace(gate,source,d.model.vto);
        unique.emplace(gate,drain,d.model.vto);
        if (d.model.lambda != 0) unique.emplace(drain,source,0.);
    }
    return {unique.begin(),unique.end()};
}

// For a single-axis drive, the signed voltage separating two MOS regions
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
            throw Error("E_HB_ALIAS", "Too many unresolved MOS region boundaries.");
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
        wave.resize(count);
        wave[0] = get(p,0) - get(n,0) - threshold;
        double swing = 0;
        curvature = sixth = 0;
        int order = 0;
        for (int h = 1; h < count; ++h) {
            wave[h] = get(p,h) - get(n,h);
            if (wave[h] == 0.) continue;
            order = h;
            swing += 2*std::abs(wave[h]);
            curvature += 2*std::abs(wave[h])*h*h;
            sixth += 2*std::abs(wave[h])*h*h*h*h*h*h;
        }
        if (!std::isfinite(sixth) || !std::isfinite(wave[0].real()))
            throw Error("E_HB_RANGE", "Nonfinite MOS region boundary.");
        if (std::abs(wave[0].real()) >= swing) return;
        wave.resize(order+1);
        roundoff = 8*std::numeric_limits<double>::epsilon()*swing;
        Point start = evaluate(0);
        split(0,turn,start,start);
    }
};

// The device stamps are unchanged. On each constant-threshold MOS arc
// the channel current is cubic at most in the terminal voltages, and
// slopes are quadratic. Including the Fourier test function, neither
// integrand exceeds order 4*harmonics. Limit the advance of that highest
// mode to one turn per Gauss panel and check again with finer panels.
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

    // At fixed second phase each surface is a one-dimensional
    // trigonometric polynomial again. Its coefficients are the
    // columns already synthesized by the second-axis inverse FFT.
    template<class Coefficient>
    Panels(int h, int size, const vector<Surface>& surfaces, Coefficient get)
        : order(h), bins(size) {
        Boundaries boundaries;
        for (auto [p,n,threshold] : surfaces) boundaries.add(h+1,get,p,n,threshold);
        build(boundaries.cuts,0,true,false);
    }

    void build(Vec& cuts, int samples, bool adaptive, bool prescribed) {
        std::sort(cuts.begin(),cuts.end());
        // Positive nodes and weights of the symmetric Gauss-Legendre rule.
        constexpr double roots[] = {.12523340851146892,.3678314989981802,.5873179542866175,
                                    .7699026741943047,.9041172563704749,.9815606342467192};
        constexpr double weights[] = {.2491470458134028,.2334925365383548,.2031674267230659,
                                      .1600783285433462,.1069393259953184,.04717533638651183};
        // An explicit samples request counts points, not panels. Preserve
        // the ratio between the base grid and each doubled-grid test.
        int initial = round_grid(std::max({16,4*order+1,samples}));
        int count = std::max(4*order+1,(initial+11)/12);
        // Slope cuts on a prescribed gate already locate narrow knees.
        // Try a six-point rule only on that first adaptive mesh. Keep
        // the full twelve points on each half-panel of the independent
        // refinement, on loaded gates and for explicit sample counts.
        constexpr double short_roots[] = {.23861918608319691,.6612093864662645,.932469514203152};
        constexpr double short_weights[] = {.46791393457269104,.3607615730481386,.17132449237917036};
        bool brief = prescribed && adaptive && !samples && bins == initial;
        int pairs = brief ? 3 : 6;
        const double* points = brief ? short_roots : roots;
        const double* scale = brief ? short_weights : weights;
        for (size_t i = 1; i < cuts.size(); ++i) {
            double width = cuts[i] - cuts[i-1];
            // Refine even the narrowest adaptive panel. Increasing
            // the global density alone could leave it unchanged.
            int panels = !adaptive ? int(std::ceil(count*(bins/initial)*(width/turn)))
                                   : int(std::ceil(count*(width/turn)))*(bins/initial);
            if (panels == 0) continue;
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
