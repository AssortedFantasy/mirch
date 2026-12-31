#include "error.hpp"
#include "analysis.hpp"
#include "extraction/spectrum.hpp"
#include "extraction/rc_ties.hpp"
#include "extraction/reduced.hpp"
#include "extraction/rank_one.hpp"
#include "extraction/timeline.hpp"
#include "extraction/periodic.hpp"
#include <algorithm>
#include <cmath>

namespace mirch {
namespace extraction {
bool forest(const Circuit&, Results&, Stats&, bool requested, Samples*);
}
namespace {
using namespace extraction;
constexpr int none = -2;

struct Neighbors {
    int u = none, v = none;
    bool add(int j) {
        if (u == none) u = j;
        else if (v == none && u != j) v = j;
        else return false;
        return true;
    }
    int other(int j) const { return u == j ? v : u; }
    bool has(int j) const { return u == j || v == j; }
};

struct Node {
    Neighbors wire, lateral;
    int lane = none, depth = 0;
    bool shunt = false, rail = false;
    Real drive = 0;
};

// Permit at most one outlier, even if it is listed first.
struct Uniform {
    struct Group {
        Real value=0;
        int i=-1,j=-1,count=0;
    } common, extra;
    bool add(Real value,int i,int j) {
        auto& g=(!common.count || common.value==value) ? common:extra;
        if (g.count && g.value!=value) return false;
        g={value,i,j,g.count+1};
        return true;
    }
};
struct Lane { int source, first; };
struct Grid {
    vector<Node> nodes;
    vector<Lane> lanes;
    vector<int> ordered, branch, sign;
    Real resistance = 0, shunt = 0, coupling = 0;
    int n = 0, m = 0, changed = -1, neighbor = -1;
    Real delta=0, new_resistance=0;
    Row drive, tau;
    vector<const Device*> varying;

    bool match(const Circuit& c) {
        nodes.resize(c.nodes);
        branch.resize(c.size(),none);
        sign.resize(c.size());
        // Establish rails before tracing wires, so declaration order cannot
        // turn an ideal drive into part of the passive network.
        for (const auto& d : c.devices) {
            int a = d.pin[0], b = d.pin[1];
            if (a == b) return false;
            if (d.kind == Kind::V) {
                if (std::min(a,b) >= 0) return false;
                if (d.source.wave==Wave::Pulse || d.source.wave==Wave::PWL) varying.push_back(&d);
                else if (d.source.wave!=Wave::DC) return false;
                int p = std::max(a,b);
                auto& x = nodes[p];
                if (x.rail) return false;
                x.rail = true;
                branch[d.branch] = p;
                sign[d.branch] = a == p ? 1 : -1;
                x.drive = sign[d.branch]*d.source.at(0,d.value);
            } else if (d.kind != Kind::R && d.kind != Kind::C) return false;
        }
        Uniform wires, loads, links;
        auto fixed = [&](int p) { return p < 0 || nodes[p].rail; };
        for (const auto& d : c.devices) {
            int a = d.pin[0], b = d.pin[1];
            if (d.kind == Kind::V) continue;
            if (fixed(b)) std::swap(a,b);
            if (fixed(b) || !(d.value > 0)) return false;
            if (d.kind == Kind::R) {
                if (!wires.add(d.value,b,fixed(a) ? -1:a)) return false;
                if (fixed(a)) lanes.push_back({a,b});
                else if (!nodes[a].wire.add(b)) return false;
                if (!nodes[b].wire.add(a)) return false;
            } else {
                if (d.ic != 0) return false;
                if (a == -1) {
                    if (nodes[b].shunt || !loads.add(d.value,b,-1)) return false;
                    nodes[b].shunt = true;
                } else {
                    if (fixed(a) || !links.add(d.value,a,b)) return false;
                    if (!nodes[a].lateral.add(b) || !nodes[b].lateral.add(a)) return false;
                }
            }
        }
        auto uniform=[&](Uniform& group, Real& nominal) {
            auto& [base,outlier]=group;
            if (base.count<outlier.count) std::swap(base,outlier);
            nominal=base.value;
            if (outlier.count) {
                if (delta || outlier.count!=1) return false;
                changed=outlier.i;
                neighbor=outlier.j;
                delta=outlier.value-nominal;
            }
            return nominal>0;
        };
        if (!uniform(wires,resistance)) return false;
        if (delta) new_resistance=wires.extra.value;
        if (!uniform(loads,shunt)) return false;
        m = int(lanes.size());
        if (!m || m>4096) return false;
        // One lane has just the common transverse mode. No lateral
        // capacitance is needed. Keep nonuniform paths on the graph solver.
        if (m==1) {
            if (delta || links.common.count) return false;
        } else if (!uniform(links,coupling)) return false;
        int start[2]={none,none};
        for (int j=0; j<m; ++j) {
            auto [prev,p] = lanes[j];
            int depth = 0;
            while (p != none) {
                if (fixed(p)) return false;
                auto& x = nodes[p];
                if (x.lane != none || !x.wire.has(prev)) return false;
                if (!x.shunt) {
                    if (m==1 || delta) return false;
                    changed=p;
                    delta=-shunt;
                }
                if (depth<2 && x.lateral.v==none) start[depth]=p;
                x.lane = j;
                x.depth = ++depth;
                prev = std::exchange(p,x.wire.other(prev));
            }
            if (n && depth != n) return false;
            n = depth;
        }
        // One missing coupler can break the transverse path on the
        // first row. Infer lane order from either of the first two.
        vector<int> pos(m,none);
        auto order=[&](int depth) {
            std::fill(pos.begin(),pos.end(),none);
            ordered.clear();
            int prev=none,p=start[depth-1];
            while (p!=none) {
                auto& x=nodes[p];
                if (x.depth!=depth || pos[x.lane]!=none) return false;
                pos[x.lane]=int(ordered.size());
                ordered.push_back(x.lane);
                prev=std::exchange(p,x.lateral.other(prev));
            }
            return int(ordered.size())==m;
        };
        if (!order(1) && !order(2)) return false;
        for (auto& x : nodes) {
            if (x.rail) continue;
            if (x.lane == none) return false;
            x.lane = pos[x.lane];
        }
        Neighbors gap;
        for (int p=0; p<int(nodes.size()); ++p) {
            auto& x=nodes[p];
            if (x.rail) continue;
            bool left = false, right = false;
            for (int j : {x.lateral.u,x.lateral.v}) {
                if (j == none) continue;
                auto& neighbor = nodes[j];
                if (neighbor.depth != x.depth) return false;
                if (neighbor.lane == x.lane-1) left = true;
                else if (neighbor.lane == x.lane+1) right = true;
                else return false;
            }
            if (!left && x.lane>0 && !gap.add(p)) return false;
            if (!right && x.lane+1<m && !gap.add(p)) return false;
        }
        if (gap.u!=none) {
            if (delta || gap.v==none || nodes[gap.u].depth!=nodes[gap.v].depth ||
                std::abs(nodes[gap.u].lane-nodes[gap.v].lane)!=1) return false;
            changed=gap.u;
            neighbor=gap.v;
            delta=-coupling;
        }
        return true;
    }

    int source(int j) const { return lanes[ordered[j]].source; }
    Real input(int j) const { return source(j)<0 ? 0 : nodes[source(j)].drive; }
    Real cosine(int j, int k) const {
        // Reduce the phase as an integer. Exactly zero overlaps must
        // stay zero in the secular solve, including equal-tap differences.
        long long h=(2LL*j+1)*k % (4LL*m);
        if (h>2*m) h=4*m-h;
        if (h==m) return 0;
        if (h>m) return -std::cos(pi*(2*m-h)/(2.L*m));
        return std::cos(pi*h/(2.L*m));
    }

    Real sine(int depth,int p) const {
        const long long den=2LL*n+1;
        long long h=(2LL*p+1)*depth % (2*den);
        int sign=h>=den ? -1:1;
        h%=den;
        return h ? sign*std::sin(pi*std::min(h,den-h)/den):0;
    }

    void transform() {
        // Generalized eigenvectors = axial sine times lateral cosine.
        // Reflecting lateral ends give lambda = 4 sin²(k pi / 2m).
        drive.resize(m);
        tau.resize(m);
        for (int k=0; k<m; ++k) {
            Real sum=0;
            for (int j=0; j<m; ++j) {
                Real v = input(j) - (k ? input(m/2) : 0);
                if (v) sum += v*cosine(j,k);
            }
            drive[k] = sum*(k ? 2 : 1)/m;
            Real s = std::sin(pi*k/(2.L*m));
            tau[k] = resistance*(shunt+4*coupling*s*s);
        }
    }

    struct Shape {
        Real initial=0;
        Row aa,bb;
        int i=0,j=0;
    };

    bool project(const Query& q, Spectrum& out, Shape& shape) const {
        auto& [initial,aa,bb,i,j]=shape;
        aa.resize(m);
        bb.resize(m);
        int a = q.index, b = q.negative;
        // aa and bb project the two requested taps onto transverse modes.
        if (q.current) {
            if (a<0 || branch[a] < 0 || b != -1) return false;
            i = 1;
            for (int l=0; l<m; ++l) if (source(l) == branch[a]) {
                bool edited_first=new_resistance && neighbor<0 && changed==lanes[ordered[l]].first;
                Real gain=sign[a]/(edited_first ? new_resistance:resistance);
                initial -= gain*input(l);
                for (int k=0; k<m; ++k) aa[k] += gain*cosine(l,k);
            }
        } else {
            auto tap = [&](int p, Real gain, Row& project) {
                if (p<0) return 0;
                const auto& node = nodes[p];
                if (node.rail) {
                    initial += gain*node.drive;
                    out.constant += gain*node.drive;
                    return 0;
                }
                out.constant += gain*input(node.lane);
                for (int k=0; k<m; ++k) project[k] = gain*cosine(node.lane,k);
                return node.depth;
            };
            i = tap(a,1,aa);
            j = tap(b,-1,bb);
        }
        return true;
    }

    bool response(const Query& q, Spectrum& out) const {
        Shape shape;
        if (!project(q,out,shape)) return false;
        auto& [initial,aa,bb,i,j]=shape;
        for (int k=0; k<m; ++k) {
            aa[k] *= drive[k];
            bb[k] *= drive[k];
        }
        // The input is fixed at depth zero and the end at depth n is open.
        // Projecting the steady deficit onto the pth sine gives 2 cot(theta/2)/(2n+1).
        const Real den = 2.L*n+1;
        for (int p=0; p<n; ++p) {
            Real theta = pi*(2.L*p+1)/den;
            Real s = std::sin(theta/2), c = std::cos(theta/2);
            auto axial = [&](int depth) {
                if (!depth) return 0.L;
                Real basis = depth==n ? (p%2 ? -c : c)
                    : sine(depth,p);
                return -2*c*basis/(s*den);
            };
            Real ai = axial(i), bj = axial(j);
            for (int k=0; k<m; ++k)
                out.add(4*s*s/tau[k],ai*aa[k]+bj*bb[k]);
        }
        return out.finish(initial);
    }

    bool edited(const vector<const Query*>& queries, vector<Spectrum>& out) const {
        const int count=queries.size();
        if (count>32 || size_t(count)*n*m>16000000) return false;
        vector<Shape> shapes(count);
        for (int j=0; j<count; ++j)
            if (!project(*queries[j],out[j],shapes[j])) return false;
        RankOne edit(delta,count);
        Row voltage(count), factor(m), diff(m), errors(count), slopes(count);
        int lane=nodes[changed].lane;
        bool lateral=!new_resistance && neighbor>=0;
        for (int k=0; k<m; ++k) {
            factor[k]=std::sqrt(std::abs(delta)*resistance*(k ? 2:1)/(m*tau[k]));
            if (new_resistance) factor[k]/=resistance;
            Real across=lateral ? cosine(nodes[neighbor].lane,k):0;
            diff[k]=factor[k]*(cosine(lane,k)-across);
        }
        const Real den=2.L*n+1;
        Row a(count),b(count);
        for (int p=0; p<n; ++p) {
            Real theta=pi*(2.L*p+1)/den;
            Real s=std::sin(theta/2),c=std::cos(theta/2);
            auto axial=[&](int depth) {
                if (!depth) return 0.L;
                return 2*sine(depth,p)/std::sqrt(den);
            };
            Real at=axial(nodes[changed].depth);
            if (new_resistance && neighbor>=0) at-=axial(nodes[neighbor].depth);
            for (int j=0; j<count; ++j) {
                a[j]=axial(shapes[j].i);
                b[j]=axial(shapes[j].j);
            }
            for (int k=0; k<m; ++k) {
                Real rate=4*s*s/tau[k];
                // A series edit changes G=D+dg ww'. Transform the state
                // by D^(-1/2). Its new C is (I+dg zz')^-1 with z=D^(-1/2)w.
                // z'z=R for this tree edge, so C=I+(dR/R²)zz'. The DC
                // deficit stays fixed as every steady wire current is zero.
                Real scale=new_resistance ? std::sqrt(rate):1;
                Real u=c*drive[k]/(s*std::sqrt(den)*factor[k]*scale);
                for (int j=0; j<count; ++j) {
                    voltage[j]=scale*factor[k]*(a[j]*shapes[j].aa[k]+b[j]*shapes[j].bb[k]);
                    out[j].add(rate,-voltage[j]*u);
                }
                edit.add(rate,at*diff[k]/scale,u,voltage);
            }
        }
        if (!edit.correct(out,errors,slopes)) return false;
        for (int j=0; j<count; ++j)
            if (!(errors[j]<=1e-8L) ||
                !out[j].finish(shapes[j].initial,errors[j],slopes[j])) return false;
        return true;
    }
};

using Groups = std::map<std::pair<int,int>,vector<size_t>>;

bool segmented(const Circuit& c, Grid& g, const Groups& groups,
               const vector<const Query*>& queries, Results& results, Stats& stats,Samples* samples) {
    Timeline timeline(c,samples);
    auto response=[&](vector<Spectrum>& block) {
        g.transform();
        if (g.delta) return g.edited(queries,block);
        for (size_t p=0; p<queries.size(); ++p)
            if (!g.response(*queries[p],block[p])) return false;
        return true;
    };
    vector<Spectrum> state(groups.size());
    if (c.opt.given) {
        if (!response(state)) return false;
    } else {
        // A settled wire has its rail voltage everywhere. Initial
        // deficit and branch current are both zero.
        for (size_t j=0; j<queries.size(); ++j) {
            Grid::Shape shape;
            if (!g.project(*queries[j],state[j],shape)) return false;
        }
    }
    for (auto& node:g.nodes) if (node.rail) node.drive=0;
    auto long_run=[&]() {
        const auto& first=g.varying.front()->source;
        if (first.wave!=Wave::Pulse || !Periodic::supported(first.args,c.opt) ||
            c.opt.stop-first.args[2]<32*first.args[6]) return false;
        for (auto* d:g.varying) {
            const auto& a=d->source.args;
            if (d->source.wave!=Wave::Pulse || !Periodic::supported(a,c.opt) ||
                !std::equal(a.begin()+2,a.end(),first.args.begin()+2,first.args.end())) return false;
        }
        for (auto* d:g.varying) {
            int rail=g.branch[d->branch];
            g.nodes[rail].drive=g.sign[d->branch]*(Real(d->source.args[1])-d->source.args[0]);
        }
        vector<Spectrum> step(groups.size());
        if (!response(step)) return false;
        Results output(c.queries.size());
        size_t p=0;
        for (const auto& [_,indices]:groups) {
            Periodic pulse(state[p],step[p],first.args,c.opt);
            for (size_t i:indices) {
                if (!pulse.measure(c.queries[i],output[i])) return false;
                if (samples && samples->wants(i)) {
                    auto& y=samples->columns[samples->slot[i]];
                    for (size_t j=0; j<y.size(); ++j) y[j]=pulse.at(samples->time[j]);
                }
            }
            ++p;
        }
        results=std::move(output);
        stats.method=g.m==1 ? "ladder-periodic":"coupled-periodic";
        return true;
    };
    if (long_run()) return true;
    // Count the actual union of drive knots before solving for any of
    // them. A long train with different slews cannot use the periodic
    // path. Do not spend thousands of modal solves discovering that it
    // also exceeds the piece limit. Delayed or coincident knots count
    // only when they start a distinct interval inside the window.
    Vec knots{0};
    while (knots.back()<c.opt.stop) {
        if (knots.size()>4096) return false;
        double start=knots.back(), end=c.opt.stop;
        for (const auto* d:g.varying) end=std::min(end,d->source.next(start));
        if (!(end>start)) return false;
        knots.push_back(end);
    }
    // Repeated pulse edges and proportional input patterns share a
    // single basis. Every ramp still advances the full pole history.
    std::map<Row,vector<Spectrum>> cache;
    for (size_t k=1; k<knots.size(); ++k) {
        double start=knots[k-1], end=knots[k];
        DrivePattern pattern;
        for (const auto* d:g.varying) pattern.add(*d,start,g.sign[d->branch]);
        vector<Spectrum>* block=nullptr;
        Real scale=pattern.scale*(Real(end)-start);
        if (!std::isfinite(scale)) return false;
        if (scale) {
            auto key=pattern.direction();
            auto [it,fresh]=cache.try_emplace(key,groups.size());
            block=&it->second;
            if (fresh) {
                if (cache.size()>64 || cache.size()*groups.size()>1024) return false;
                for (size_t i=0; i<key.size(); ++i) {
                    int rail=g.branch[g.varying[i]->branch];
                    g.nodes[rail].drive=key[i];
                }
                if (!response(*block)) return false;
            }
        }
        size_t p=0;
        for (const auto& [_,indices]:groups) {
            state[p].advance(block ? &(*block)[p]:nullptr,scale,Real(end)-start);
            for (size_t i:indices)
                if (!timeline.record(i,state[p],start,end)) return false;
            ++p;
        }
    }
    if (!timeline.finish(results)) return false;
    stats.method=g.m==1 ? "ladder-pwl" : g.delta ? "coupled-edit-pwl":"coupled-pwl";
    return true;
}

bool grid(const Circuit& c, Results& results, Stats& stats,Samples* samples) {
    Grid g;
    if (!g.match(c)) return false;
    Groups probes;
    for (size_t j=0; j<c.queries.size(); ++j)
        probes[{c.queries[j].index,c.queries[j].negative}].push_back(j);
    if (g.m==1 && probes.size()*size_t(g.n)>16000000) return false;
    Results answer(c.queries.size());
    vector<Spectrum> out(probes.size());
    vector<const Query*> queries;
    for (const auto& [_,indices] : probes) queries.push_back(&c.queries[indices.front()]);
    if (!g.varying.empty()) return segmented(c,g,probes,queries,results,stats,samples);
    if (!c.opt.given) return false;
    g.transform();
    if (g.delta && !g.edited(queries,out)) return false;
    size_t p=0;
    for (const auto& [_,indices] : probes) {
        if (!g.delta && !g.response(*queries[p],out[p])) return false;
        for (size_t i : indices) {
            if (!out[p].measure(c.queries[i], answer[i])) return false;
            if (samples) samples->record(i,out[p],0,c.opt.stop);
        }
        ++p;
    }
    results = std::move(answer);
    stats.method = g.m==1 ? "ladder-grid" : g.delta ? "coupled-edit" : "coupled-grid";
    return true;
}
} // namespace

bool extracted(const Circuit& c, Results& results, Stats& stats, bool requested, extraction::Samples* samples) {
    if (c.opt.analysis != Analysis::Tran || c.queries.empty()) return false;
    if (std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) { return q.device_current>=0; }))
        return extraction::forest(c,results,stats,requested,samples);
    if (auto reduced=extraction::rc::contract(c)) {
        if (!extraction::forest(*reduced,results,stats,true,samples)) return false;
        stats.dispatch+=" Contracted "+std::to_string(c.nodes-reduced->nodes)+
                        " zero-volt branches for voltage measurements.";
        return true;
    }
    if (grid(c,results,stats,samples)) return true;
    if (std::any_of(c.queries.begin(),c.queries.end(),[](const Query& q) {
        return q.metric==Metric::Settled;
    })) requested=true;
    if (!c.opt.given) return extraction::forest(c,results,stats,requested,samples);
    try {
        return extraction::reduction::reduce(c, results, stats,samples);
    } catch (const Error&) {
        return false; // Let the full solver diagnose conditioning or topology.
    }
}
} // namespace mirch
