#include "feed_sweep.hpp"
#include "error.hpp"
#include "feed_internal.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace mirch {
namespace {
using feed_detail::Mos;

struct Column {
    size_t row;
    double bn, bp, inv;
};

// Structure-of-arrays within a tile. Keep each RK stage in registers and
// stream one parent stage to all sizing points. The portable target uses
// ordinary C++ arithmetic and the compiler's native vector width.
constexpr int lanes = 16;
struct alignas(64) Tile {
    double bn[lanes], bp[lanes], inv[lanes];
    double y[lanes], charge[lanes], low[lanes], high[lanes];
};
struct alignas(64) Frame {
    double y[lanes], slope[lanes];
};

#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && defined(__linux__)
__attribute__((target_clones("arch=x86-64-v4","avx2","default"),optimize("fp-contract=off")))
#endif
void step(Tile& a, Frame& frame, const FeedStep& drive, const Mos& n, const Mos& p,
          double rail, double h) {
    double vn[4], vp[4];
    for (int j=0; j<4; ++j) {
        vn[j]=std::max(0.,drive.y[j]-n.threshold);
        vp[j]=std::max(0.,rail-drive.y[j]-p.threshold);
    }
    // Inactive devices have overdrive zero, so the minimum drop is zero.
    // All trial drops must remain within the rails or the tile is retried.
    for (int i=0; i<lanes; ++i) {
        struct Eval { double dv, ip; };
        auto f = [&](int k, double v) {
            double mn=std::min(vn[k],v), mp=std::min(vp[k],rail-v);
            double up=a.bp[i]*mp*(vp[k]-0.5*mp)*(1+p.lambda*(rail-v));
            double down=a.bn[i]*mn*(vn[k]-0.5*mn)*(1+n.lambda*v);
            return Eval{(up-down)*a.inv[i],up};
        };
        double y=a.y[i];
        auto k1=f(0,y);
        double v2=y+h*0.5*k1.dv;
        auto k2=f(1,v2);
        double v3=y+h*0.5*k2.dv;
        auto k3=f(2,v3);
        double v4=y+h*k3.dv;
        auto k4=f(3,v4);
        frame.y[i]=y;
        frame.slope[i]=k1.dv;
        a.low[i]=std::min(v2,std::min(v3,v4));
        a.high[i]=std::max(v2,std::max(v3,v4));
        a.y[i]=y+(h/6)*(k1.dv+2*(k2.dv+k3.dv)+k4.dv);
        a.charge[i]-=(h/6)*(k1.ip+2*(k2.ip+k3.ip)+k4.ip);
    }
}

// Once the writer selects a column, all other gate waveforms and charges
// remain independent of its dimensions. Find one exact prefix per step bin.
struct Sweep {
    Circuit c;
    int output;
    std::span<const FeedSize> points;
    FeedTable& values;
    Stats& stats;
    Device *n = nullptr, *p = nullptr, *cap = nullptr;
    int supply = -1;
    bool scalar_only = false;
    double rail = 0;
    Mos nm{}, pm{};
    FeedCache scalar;
    vector<Frame> history;

    Sweep(const Circuit& base, int leaf, std::span<const FeedSize> sizes, FeedTable& out,
          Stats& counters) : c(base), output(leaf), points(sizes), values(out), stats(counters) {}

    bool identify() {
        for (auto& d : c.devices) {
            if (d.kind==Kind::C && (d.pin[0]==output || d.pin[1]==output)) {
                if (cap || std::min(d.pin[0],d.pin[1]) != -1) return false;
                cap=&d;
            }
            if (d.kind!=Kind::NMOS && d.kind!=Kind::PMOS) continue;
            if (d.pin[1]==output) return false;
            if (d.pin[0]!=output) continue;
            auto& assigned = d.kind==Kind::NMOS ? n : p;
            if (assigned || d.model.level!=1) return false;
            assigned=&d;
        }
        if (!n || !p || !cap) return false;
        for (auto& d : c.devices) {
            if (d.kind==Kind::V && d.pin[0]==p->pin[2]) {
                rail=d.value;
                supply=d.branch;
            }
        }
        nm = {0,n->model.vto,n->model.lambda};
        pm = {0,-p->model.vto,p->model.lambda};
        if (!(rail>0 && nm.threshold>0 && pm.threshold>0 && nm.threshold+pm.threshold<rail))
            return false;
        for (const auto& q : c.queries) {
            if (q.current || (q.index!=output && q.negative!=output)) continue;
            if (q.metric==Metric::Value) {
                if (q.negative>=0 || (q.at!=0 && q.at!=c.opt.stop)) scalar_only=true;
            } else if (q.metric==Metric::Rise || q.metric==Metric::Fall) {
                if (q.negative>=0 || std::min(q.level,rail-q.level) <= 0.05*rail) scalar_only=true;
            } else scalar_only=true;
        }
        return true;
    }

    void set(size_t r) {
        n->w = points[r].wn;
        p->w = points[r].wp;
        cap->value = points[r].cap;
    }

    bool individual(std::span<const Column> batch) {
        for (auto& b : batch) {
            set(b.row);
            Results res;
            Stats costs;
            if (!scalar.solve(c,res,costs)) return false;
            stats.steps+=costs.steps;
            stats.feed_computed+=costs.feed_computed;
            stats.feed_reused+=costs.feed_reused;
            stats.device_evals+=costs.device_evals;
            for (size_t j=0; j<res.size(); ++j) {
                auto& dest=values[b.row*res.size()+j];
                if (res[j].status=="ok") dest=res[j].value;
                else if (res[j].status=="no_crossing_in_window") dest.reset();
                else return false;
            }
        }
        return true;
    }

    bool block(const FeedTape& tape, const FeedGateTape& leaf, const Results& base,
               std::span<const Column> batch, double prefix) {
        const FeedWave& parent=leaf.parent<0 ? tape.input : tape.gates[leaf.parent].wave;
        const auto& grid=tape.grid;
        const int first=leaf.wave.first;
        const bool rising=leaf.wave.initial==0;
        const int count=int(batch.size());
        Tile a{};
        for (int i=0; i<lanes; ++i) {
            const auto& item=batch[i%count];
            a.bn[i]=item.bn;
            a.bp[i]=item.bp;
            a.inv[i]=item.inv;
            a.y[i]=leaf.wave.initial;
        }
        history.clear();
        int live=count;
        int last[lanes]{};
        double final[lanes], endpoint[lanes], charge[lanes], slope[lanes];
        double t=grid.time(first);
        if (t>=grid.stop) return false;
        const double exponent=std::log(rail/grid.margin)+1;
        for (int k=first; live; ++k) {
            if (k>=c.opt.maxsteps || history.size()>=4096) return false;
            double end=grid.time(k+1);
            if (!(end>t)) return false;
            auto& saved=history.emplace_back();
            step(a,saved,parent.at(k),nm,pm,rail,end-t);
            stats.device_evals+=8*lanes;
            stats.steps+=count;
            t=end;
            double u=parent.at(k+1).y[0];
            bool off=rising ? u<=nm.threshold : rail-u<=pm.threshold;
            double over=rising ? rail-u-pm.threshold : u-nm.threshold;
            for (int i=0; i<count; ++i) {
                if (last[i]) continue;
                const double y=a.y[i];
                if (!(a.low[i]>=0 && a.high[i]<=rail && y>=0 && y<=rail)) return false;
                if (rising ? y<saved.y[i] : y>saved.y[i]) return false;
                double distance=rising ? rail-y : y;
                bool done=off && distance<=grid.margin;
                bool bounded=false;
                if (!done && off && distance<=0.05*rail && over>0) {
                    double beta=rising ? a.bp[i] : a.bn[i];
                    bounded=(0.5*beta*over*over*a.inv[i]/rail)*(grid.stop-t)>exponent;
                }
                if (done || bounded || t==grid.stop) {
                    last[i]=k+1;
                    endpoint[i]=y;
                    final[i]=bounded ? rail-leaf.wave.initial : y;
                    charge[i]=a.charge[i]-(bounded && rising ? distance/a.inv[i] : 0);
                    Mos nn=nm, pp=pm;
                    nn.beta=a.bn[i];
                    pp.beta=a.bp[i];
                    slope[i]=(pp.current(rail-u,rail-y)-nn.current(u,y))*a.inv[i];
                    stats.device_evals+=2;
                    --live;
                }
            }
        }
        for (int i=0; i<count; ++i) {
            if (!std::isfinite(charge[i]) || !std::isfinite(slope[i])) return false;
            for (size_t j=0; j<base.size(); ++j) {
                const auto& q=c.queries[j];
                auto& out=values[batch[i].row*base.size()+j];
                if (q.current && q.index==supply) {
                    // Preserve topological summation order, including any
                    // sibling gates after the sized leaf in the forest.
                    double qsum=prefix+charge[i];
                    const auto* end=tape.gates.data()+tape.gates.size();
                    for (auto* g=&leaf+1; g!=end; ++g) qsum+=g->wave.charge;
                    if (!std::isfinite(qsum)) return false;
                    out=qsum;
                } else if (q.index!=output || q.current) {
                    if (base[j].status=="ok") out=base[j].value;
                } else if (q.metric==Metric::Value) {
                    out=q.at==0 ? leaf.wave.initial : final[i];
                } else if (q.count==1 && rising==(q.metric==Metric::Rise) &&
                         (rising ? final[i]>=q.level : final[i]<=q.level)) {
                    int lo=0, hi=last[i]-first;
                    while (hi-lo>1) {
                        int m=(lo+hi)/2;
                        double v=history[m].y[i];
                        if (rising ? v<q.level : v>q.level) lo=m;
                        else hi=m;
                    }
                    bool final_step=hi==last[i]-first;
                    double z=final_step ? endpoint[i] : history[hi].y[i];
                    double f=final_step ? slope[i] : history[hi].slope[i];
                    double hit=feed_detail::invert(history[lo].y[i],z,history[lo].slope[i],f,
                                                  grid.time(first+lo),grid.time(first+hi),q.level);
                    if (hit>=q.from && hit<=q.to) out=hit;
                }
            }
        }
        stats.feed_computed+=count;
        stats.feed_reused+=count*(tape.gates.size()-1);
        return true;
    }

    bool run() {
        if (!identify()) return false;
        // Applying the fixed prefix's limit preserves equality within a
        // bin. The scalar and vector paths must use the same schedule.
        std::map<double,vector<Column>> bins;
        for (size_t i=0; i<points.size(); ++i) {
            const auto& x=points[i];
            nm.beta=n->model.kp*(x.wn/n->l);
            pm.beta=p->model.kp*(x.wp/p->l);
            if (!(nm.beta>0 && pm.beta>0 && std::isfinite(nm.beta) && std::isfinite(pm.beta))) return false;
            double bound=std::max(nm.bound(rail),pm.bound(rail));
            double h=feed_detail::replay_cap(c.opt,x.cap/bound);
            if (!(h>0 && std::isfinite(h) && std::isfinite(1/x.cap))) return false;
            bins[h].push_back({i,nm.beta,pm.beta,1/x.cap});
        }
        stats.method="feed-table";
        for (auto& [key,rows] : bins) {
            if (scalar_only || rows.size()<lanes) {
                if (!individual(rows)) return false;
                continue;
            }
            set(rows.front().row);
            FeedTape tape;
            Stats costs;
            Results base;
            if (!feed_detail::Forest(c).replay(base,costs,&tape,nullptr,true)) {
                if (!individual(rows)) return false;
                continue;
            }
            // An empty table entry means a known missing event. The
            // optional value cannot represent uncertain timing.
            for (const auto& r : base)
                if (r.status!="ok" && r.status!="no_crossing_in_window") return false;
            stats.feed_computed+=costs.feed_computed;
            stats.steps+=costs.steps;
            stats.device_evals+=costs.device_evals;
            double prefix=0;
            const FeedGateTape* leaf=nullptr;
            for (const auto& g : tape.gates) {
                if (g.out==output) leaf=&g;
                else if (!leaf) prefix+=g.wave.charge;
            }
            if (!leaf) return false;
            for (size_t j=0; j<rows.size(); j+=lanes) {
                auto batch=std::span(rows).subspan(j,std::min<size_t>(lanes,rows.size()-j));
                if (!block(tape,*leaf,base,batch,prefix) && !individual(batch)) return false;
            }
        }
        return true;
    }
};
} // namespace

bool feed_sweep(const Circuit& c, int output, std::span<const FeedSize> points,
                FeedTable& table, Stats& stats) {
    if (c.opt.analysis!=Analysis::Tran || c.opt.given || output<0 || output>=c.nodes ||
        c.queries.empty() || points.empty()) return false;
    for (size_t i=0; i<points.size(); ++i) {
        auto [wn,wp,cap]=points[i];
        if (!(wn>0 && wp>0 && cap>0 && std::isfinite(wn) && std::isfinite(wp) && std::isfinite(cap)))
            throw Error("E_SIZE","Expected finite positive dimensions at row "+std::to_string(i+1));
    }
    if (points.size()>table.max_size()/c.queries.size()) return false;
    FeedTable tmp(points.size()*c.queries.size());
    Stats costs;
    if (!Sweep(c,output,points,tmp,costs).run()) return false;
    table=std::move(tmp);
    stats=costs;
    return true;
}
} // namespace mirch
