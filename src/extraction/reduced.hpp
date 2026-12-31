#pragma once
#include "extraction/samples.hpp"
#include "analysis.hpp"
#include "linear.hpp"
#include "extraction/jacobi.hpp"
#include "extraction/residual.hpp"
#include <algorithm>
#include <cmath>

namespace mirch::extraction {
namespace reduction {

using Matrix = vector<Row>;
inline Real dot(const Row& x, const Row& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.L);
}

struct Edge { int i,j; Real value; };
inline void apply(const vector<Edge>& edges, const Row& x, Row& out) {
    out.assign(x.size(),0);
    for (auto [i,j,g] : edges) {
        Real flow = g*(x[i] - (j<0 ? 0 : x[j]));
        out[i] += flow;
        if (j>=0) out[j] -= flow;
    }
}

struct Projection {
    Real offset=0, gain=0;
    vector<std::pair<int,Real>> taps;
    Real operator()(const Row& v) const {
        Real value=0;
        for (auto [p,w] : taps) value+=v[p]*w;
        return value;
    }
};

// Eliminate only ideal grounded DC voltage sources. Every free node
// needs positive ground capacitance for a cheap residual bound. Coupling
// capacitors can be arbitrarily large and need no geometric pattern.
struct Network {
    int n=0;
    vector<int> index, rail, sign;
    Row fixed, b, ground, rows;
    vector<Edge> g,c;
    Entries stamps;
    Real previous=-1;
    Linear linear;
    Real upper=0, lower=0;
    Row dc;
    Real steady_residual=0;

    bool init(const Circuit& circuit) {
        index.assign(circuit.nodes,-1);
        fixed.resize(circuit.nodes);
        rail.assign(circuit.size(),-1);
        sign.resize(circuit.size());
        for (auto& d : circuit.devices) {
            if (d.source.wave!=Wave::DC) return false;
            if (d.kind==Kind::V) {
                int a=d.pin[0], b=d.pin[1], p=std::max(a,b);
                if (p<0 || std::min(a,b)>=0 || index[p]!=-1) return false;
                index[p]=-2;
                sign[d.branch]=p==a ? 1:-1;
                fixed[p]=sign[d.branch]*d.value;
                rail[d.branch]=p;
            } else if (d.kind!=Kind::R && d.kind!=Kind::C && d.kind!=Kind::I)
                return false;
        }
        for (int& p : index) if (p==-1) p=n++;
        if (n<=64 || n>65536) return false;
        b.resize(n);
        rows.resize(n);
        ground.resize(n);
        Row diag(n);
        for (auto& d : circuit.devices) {
            if (d.kind==Kind::V) continue;
            int a=d.pin[0], z=d.pin[1];
            int i=slot(a), j=slot(z);
            if (d.kind==Kind::I) {
                if (i>=0) b[i]-=d.value;
                if (j>=0) b[j]+=d.value;
                continue;
            }
            if (!(d.value>0) || a==z) return false;
            if (i<0) { std::swap(i,j); std::swap(a,z); }
            if (d.kind==Kind::R) {
                if (i<0) continue;
                Real w=1.L/d.value;
                g.push_back({i,j,w});
                diag[i]+=w;
                if (j>=0) diag[j]+=w;
                else if (z>=0) b[i]+=w*fixed[z];
            } else {
                if (d.ic!=0 || i<0 || (j<0 && z>=0)) return false;
                Real w=d.value;
                c.push_back({i,j,w});
                if (j<0) {
                    ground[i]+=w;
                    rows[i]+=w;
                } else {
                    rows[i]+=2*w;
                    rows[j]+=2*w;
                }
            }
        }
        for (int i=0; i<n; ++i) {
            if (!(ground[i]>0 && diag[i]>0)) return false;
            upper=std::max(upper,2*diag[i]/ground[i]);
        }
        return true;
    }

    int slot(int p) const { return p<0 ? -1 : index[p]; }

    Projection probe(const Query& q, const Circuit& circuit) const {
        Projection p;
        auto tap = [&](int j, Real w) {
            if (j<0) return;
            int k=slot(j);
            if (k<0) p.offset+=w*fixed[j];
            else {
                p.taps.emplace_back(k,w);
                p.gain+=std::abs(w)/std::sqrt(ground[k]);
            }
        };
        if (q.current) {
            int node=rail[q.index];
            for (auto& d : circuit.devices) {
                int a=d.pin[0], b=d.pin[1];
                if (a!=node && b!=node) continue;
                if (d.kind==Kind::I) {
                    p.offset+=sign[q.index]*(int(b==node)-int(a==node))*d.value;
                } else if (d.kind==Kind::R) {
                    Real w=sign[q.index]/Real(d.value);
                    tap(node,-w);
                    tap(a==node ? b:a,w);
                }
            }
        } else {
            tap(q.index,1);
            tap(q.negative,-1);
        }
        return p;
    }

    Row solve(Real shift, const Row& rhs, Stats& stats) {
        auto append = [&](const vector<Edge>& edges, Real s) {
            for (auto [i,j,v] : edges) {
                double y=double(v*s);
                stamps.push_back({i,i,y});
                if (j>=0) {
                    stamps.push_back({j,j,y});
                    stamps.push_back({i,j,-y});
                    stamps.push_back({j,i,-y});
                }
            }
        };
        if (previous!=shift) {
            stamps.clear();
            append(g,1);
            append(c,shift);
            previous=shift;
        }
        Vec x(rhs.begin(),rhs.end());
        linear.solve(stamps,x,stats);
        return Row(x.begin(),x.end());
    }

    bool prepare(Stats& stats) {
        dc=solve(0,b,stats);
        // Bound ||G^-1 C||_inf by max(h), with G h >= |C| 1. A positive
        // supersolution also checks every component has a DC connection.
        Row h=solve(0,rows,stats), gh, check;
        apply(g,h,gh);
        Real factor=0;
        for (int i=0; i<n; ++i) {
            if (!(h[i]>0 && gh[i]>0)) return false;
            factor=std::max(factor,rows[i]/gh[i]);
        }
        lower=1/(factor * *std::max_element(h.begin(),h.end()));
        // Refine the constant component in extended precision.
        apply(g,dc,check);
        for (int i=0; i<n; ++i) check[i]=b[i]-check[i];
        Row correction=solve(0,check,stats);
        for (int i=0; i<n; ++i) dc[i]+=correction[i];
        apply(g,dc,check);
        Real norm=0;
        for (int i=0; i<n; ++i) {
            Real d=check[i]-b[i];
            norm+=d*d/ground[i];
        }
        steady_residual=std::sqrt(norm);
        return lower>0 && upper>=lower && std::isfinite(upper);
    }
};

struct Basis {
    Network& net;
    vector<Vec> v, gv;
    Row lambda, latest;
    Matrix modes;
    Real error=0, derivative=0;

    explicit Basis(Network& network) : net(network) {}

    bool add(Row x) {
        // Two passes in the capacitance metric. Congruence preserves
        // passivity. The full circuit residual checks the actual result
        // independently of solve accuracy or Krylov convergence.
        Row cx;
        Vec work(x.begin(),x.end());
        double before=0;
        for (int pass=0; pass<2; ++pass) {
            x.assign(work.begin(),work.end());
            apply(net.c,x,cx);
            if (!pass) before=dot(x,cx);
            Vec w(cx.begin(),cx.end());
            for (const auto& row : v) {
                double a=std::transform_reduce(w.begin(),w.end(),row.begin(),0.);
                for (int i=0; i<net.n; ++i) work[i]-=a*row[i];
            }
        }
        x.assign(work.begin(),work.end());
        apply(net.c,x,cx);
        Real sq=dot(x,cx);
        if (!(sq>1e-28L*before)) return false;
        Real scale=1/std::sqrt(sq);
        for (int i=0; i<net.n; ++i) x[i]=work[i]=work[i]*scale;
        apply(net.c,x,latest);
        apply(net.g,x,cx);
        gv.emplace_back(cx.begin(),cx.end());
        v.push_back(std::move(work));
        return true;
    }

    bool assess(Real stop) {
        const int k=v.size(), n=net.n;
        Matrix h(k,Row(k)), eigen(k,Row(k));
        for (int i=0; i<k; ++i)
            for (int j=0; j<=i; ++j)
                h[i][j]=h[j][i]=std::inner_product(v[i].begin(),v[i].end(),gv[j].begin(),0.L);
        if (!diagonalize(h,eigen)) return false;
        lambda.resize(k);
        modes.assign(k,Row(n));
        Row start=net.dc, tmp;
        Row dc0(v.front().begin(),v.front().end());
        apply(net.c,dc0,tmp);
        Real initial_scale=dot(net.dc,tmp);
        for (int j=0; j<k; ++j) {
            Real rate=lambda[j]=h[j][j];
            if (!(rate>0 && std::isfinite(rate))) return false;
            // The first vector spans dc. For the homogeneous decay the
            // initial condition is -dc. Reconstruct in physical variables.
            Real alpha=-eigen[j][0]*initial_scale;
            Vec reconstructed(n);
            for (int i=0; i<k; ++i) {
                double scale=alpha*eigen[j][i];
                for (int p=0; p<n; ++p) reconstructed[p]+=scale*v[i][p];
            }
            modes[j].assign(reconstructed.begin(),reconstructed.end());
            for (int p=0; p<n; ++p) start[p]+=modes[j][p];
        }
        apply(net.c,start,tmp);
        Real initial=std::sqrt(std::abs(dot(start,tmp)));
        Residual residual(lambda);
        Matrix defect(k,Row(n));
        for (int j=0; j<k; ++j) {
            apply(net.g,modes[j],defect[j]);
            apply(net.c,modes[j],tmp);
            for (int p=0; p<n; ++p) defect[j][p]-=lambda[j]*tmp[p];
        }
        Row coeff(k);
        for (int p=0; p<n; ++p) {
            for (int j=0; j<k; ++j) coeff[j]=defect[j][p];
            residual.add(coeff,lambda,net.ground[p]);
        }
        // C v' + G v = b is contractive in the C norm. Duhamel bounds
        // the state error by initial error plus the accumulated residual
        // in the dual norm. C >= diag(ground), so the diagonal estimate
        // also covers the original coupled network.
        error=initial+residual.integral()+net.steady_residual*std::min(stop,1/net.lower);
        derivative=net.upper*error+residual.peak()+net.steady_residual;
        return std::isfinite(error) && std::isfinite(derivative);
    }
};

inline bool reduce(const Circuit& circuit, Results& results, Stats& stats,Samples* samples) {
    Network net;
    if (!net.init(circuit)) return false;
    vector<Projection> probes;
    Real target=std::numeric_limits<Real>::infinity();
    for (const Query& q : circuit.queries) {
        if (q.current && (q.index<0 || net.rail[q.index]<0)) return false;
        auto& probe=probes.emplace_back(net.probe(q,circuit));
        if (probe.gain>0) {
            Real limit=std::min(1e-8L,Real(circuit.opt.atol));
            if (q.metric==Metric::Integral && q.to>q.from)
                limit=std::min(limit,1e-13L/(q.to-q.from));
            target=std::min(target,limit/probe.gain);
        }
    }
    if (!net.prepare(stats)) return false;
    Basis basis(net);
    if (!basis.add(net.dc)) return false;
    const Real low=std::min(net.upper,std::max(net.lower,1.L/circuit.opt.stop));
    const Real span=std::log(net.upper/low);
    const int cap=std::min(net.n,112);
    // Cover the relevant band with logarithmic shifts. Repeating each
    // shift lets one numeric factorization feed several basis columns.
    int goal=std::min(cap,std::max(16,int(std::ceil(6.5L*span))));
    bool done=false;
    for (;;) {
        int count=goal-int(basis.v.size());
        int groups=std::max(1,int(std::ceil(span/1.5L)));
        for (int i=0; i<count; ++i) {
            int group=i*groups/count;
            Real shift=low*std::exp((group+.5L)*span/groups);
            if (!basis.add(net.solve(shift,basis.latest,stats))) {
                done=true;
                break;
            }
        }
        if (!basis.assess(circuit.opt.stop)) return false;
        if (basis.error<=target) {
            Results answer(probes.size());
            for (size_t q=0; q<probes.size(); ++q) {
                Spectrum out;
                auto& p=probes[q];
                out.constant=p.offset+p(net.dc);
                for (size_t i=0; i<basis.modes.size(); ++i)
                    out.add(basis.lambda[i],p(basis.modes[i]));
                if (!out.finish(p.offset,basis.error*p.gain,basis.derivative*p.gain) ||
                    !out.measure(circuit.queries[q],answer[q])) return false;
                if (samples) samples->record(q,out,0,circuit.opt.stop);
            }
            stats.method="projected-rc";
            results=std::move(answer);
            return true;
        }
        if (done || goal==cap) return false;
        goal=std::min(cap,goal+12);
    }
}
} // namespace reduction
} // namespace mirch::extraction
