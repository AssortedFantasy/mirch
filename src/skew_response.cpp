#include "skew/response.hpp"

#include <algorithm>
#include <bit>
#include <functional>
#include <map>

namespace mirch::skew {
namespace {
using Sparse = vector<std::pair<int,Box>>;
[[noreturn]] void bad(const string& why) { throw Error("E_SKEW",why); }

Driver port(const Device& d,Delay window,double stop) {
    Driver out;
    out.name = d.name;
    static_cast<Delay&>(out)=window;
    if (d.source.wave == Wave::DC) return out;
    auto reachable=[&](double start) {
        // A later edge cannot spend any of the voltage gap, even if
        // its slope is unresolved on this machine.
        return start<stop && window.lo<stop && (Box(start)+window.lo).lo<stop;
    };
    // Reuse the source clock. Translate its entire resolved waveform,
    // never retime individual pulse edges or repeatedly add a period.
    Vec knots;
    if (d.source.wave==Wave::Pulse) {
        const auto& s=d.source;
        out.changing=s.args[0]!=s.args[1];
        if (!out.changing) return out;
        knots={0,s.args[0]};
        for (double t=0;reachable(t);) {
            if (knots.size()>=8192) bad(d.name+" has too many pulse edges. Shorten the skew window.");
            double end=s.next(t);
            if (!(end>t && std::isfinite(end))) bad("Unresolved pulse on "+d.name);
            knots.push_back(end);
            knots.push_back(s.at(end,d.value));
            t=end;
        }
    } else if (d.source.wave!=Wave::PWL) bad(d.name+" requires a DC, PWL or PULSE waveform.");
    const Vec& v = knots.empty() ? d.source.args : knots;
    if (knots.empty())
        for (size_t j=3;j<v.size();j+=2) if (v[j]!=v[1]) out.changing=true;
    Box previous;
    for (size_t j=0; j<v.size() && reachable(v[j]); j+=2) {
        Box next;
        if (j+2<v.size() && v[j+3]!=v[j+1]) {
            next=(Box(v[j+3])-v[j+1])/(Box(v[j+2])-v[j]);
            // Only the reachable prefix of this segment contributes
            // to the cost of a constant term in the RC residual.
            R last=(Box(stop)-window.lo).hi;
            Box end(v[j+3]);
            if (v[j+2]>last) end=Box(v[j+1])+next*(Box(last)-v[j]);
            out.excursion=std::max(out.excursion,(end-v[1]).mag());
        }
        Box change = next-previous;
        if (!change.zero()) out.edges.push_back({v[j],change});
        previous = next;
    }
    // Two reachable slope changes may be the first two corners of
    // a triangle. The divided difference requires a flat final piece.
    out.finite_ramp=out.edges.size()==2 && previous.zero();
    return out;
}

R norm(const Row& r) {
    R result = 0;
    for (auto x : r) result = up(result+x.mag());
    return result;
}

// If ||H*dt||_infinity <= 1/4, the omitted terms after k=18 have
// total norm <= 2*(1/4)^19/19! < 2^-90, also for the integral / dt.
constexpr R remainder = 0x1p-90L;
Matrix coefficients(Row v, const Matrix& a) {
    Matrix p;
    p.push_back(std::move(v));
    for (int k=1; k<=order; ++k) {
        Row r = multiply(p.back(),a);
        for (auto& x : r) x = x/k;
        p.push_back(std::move(r));
    }
    return p;
}
} // namespace

Network::Network(const Circuit& c, input::Map<Delay> shifts, bool extract) {
    if (c.opt.analysis!=Analysis::Tran || c.opt.given || c.prebias || !c.cascades.empty() ||
        c.queries.size()!=1 || c.queries[0].current || c.queries[0].power || c.queries[0].thermal ||
        (c.queries[0].metric!=Metric::Max && c.queries[0].metric!=Metric::Min))
        bad("Use a DC-initialized transient and one voltage max or min measurement. Select it with --observe NAME.");
    vector<const Device*> forced(c.nodes);
    vector<int> source(c.nodes,-1), free(c.nodes,-1);
    Row initial;
    vector<const Source*> wave;
    int inductors=0;
    bool buffers=false;
    vector<int> capacitances;
    for (auto& d : c.devices) {
        if (d.kind==Kind::L) { ++inductors; continue; }
        if (d.kind==Kind::C) capacitances.push_back(std::ilogb(d.value));
        if (d.kind==Kind::R || d.kind==Kind::C) continue;
        if (d.kind!=Kind::V && d.kind!=Kind::I && d.kind!=Kind::E)
            bad(d.name + " requires R, L, C, independent V/I, or VCVS E.");
        if (d.kind!=Kind::I) {
            int k = std::max(d.pin[0],d.pin[1]);
            if (k<0 || std::min(d.pin[0],d.pin[1])>=0 || forced[k])
                bad(d.name + " requires a unique grounded output.");
            forced[k]=&d;
            if (d.kind==Kind::E) { buffers=true; continue; }
            source[k]=int(drivers.size());
        }
        Delay window;
        auto it=shifts.find(d.name);
        if (it!=shifts.end()) {
            if (d.source.wave!=Wave::PWL && d.source.wave!=Wave::Pulse)
                bad("Delay needs a PWL or PULSE source, got "+d.name);
            window=it->second;
            shifts.erase(it);
        }
        initial.emplace_back(d.source.at(0,d.value));
        wave.push_back(&d.source);
        drivers.push_back(port(d,window,c.queries[0].to));
    }
    if (!shifts.empty()) bad("Unknown input "+shifts.begin()->first);
    int n=0, m=int(drivers.size());
    for (int k=0; k<c.nodes; ++k) if (!forced[k]) free[k]=n++;
    const bool dense_limit=n+inductors>96 || size_t(n+inductors)*(2*(n+inductors)+m)>2000000;
    if (extract) {
        if (inductors || buffers) bad("skew --extract requires passive RC with independent V/I sources.");
        passive=true;
        physical=n;
        rc_response(c,initial);
    } else {
        if (dense_limit) bad("Dense adjoint setup exceeds the dynamic node or port budget.");
        dense(c,forced,source,free,initial,n,inductors,capacitances);
    }
    const size_t width=passive ? tau.size() : h.size();

    // Equal interval data give every member the same response bounds.
    // Use their common maximizing delay for a legal witness, and scale
    // the upper envelope for independently chosen delays by multiplicity.
    std::map<vector<R>,size_t> group;
    std::map<Vec,size_t> fixed;
    vector<Driver> unique;
    for (int j=0;j<m;++j) {
        auto& d=drivers[j];
        if (!d.changing && !d.lo && !d.hi) continue;
        ++count;
        // Exactly identical fixed waveforms share a delay by construction.
        // Sum their transfer columns before projection so equal opposite
        // launches cancel without subdividing every observation interval.
        if (d.lo==d.hi || d.group) {
            Vec signature=wave[j]->args;
            signature.push_back(d.lo);
            signature.push_back(d.group);
            auto [where,fresh]=fixed.emplace(std::move(signature),unique.size());
            if (fresh) unique.push_back(std::move(d));
            else {
                auto& f=unique[where->second];
                f.dc+=d.dc;
                for (size_t i=0;i<width;++i) f.deficit[i]+=d.deficit[i];
                f.copies.push_back(std::move(d.name));
            }
            continue;
        }
        vector<R> key{d.lo,d.hi,d.dc.lo,d.dc.hi,R(d.finite_ramp)};
        for (Box x : d.deficit) key.insert(key.end(),{x.lo,x.hi});
        for (auto [t,s] : d.edges) key.insert(key.end(),{t,s.lo,s.hi});
        auto [it,new_group]=group.emplace(std::move(key),unique.size());
        if (new_group) unique.push_back(std::move(d));
        else unique[it->second].copies.push_back(std::move(d.name));
    }
    for (auto& d : unique) if (!d.group && d.lo!=d.hi && !d.copies.empty()) {
        Box multiplicity(1+d.copies.size());
        d.dc=d.dc*multiplicity;
        for (auto& u : d.deficit) u=u*multiplicity;
    }
    drivers=std::move(unique);
}

void Network::dense(const Circuit& c,const vector<const Device*>& forced,
                    const vector<int>& source,const vector<int>& free,const Row& initial,
                    int n,int inductors,vector<int>& capacitances) {
    int m=int(drivers.size());
    // Scale branch-current unknowns to comparable voltages. Use a
    // power of two near the characteristic impedance sqrt(L/C).
    int branch=n, typical=0;
    if (!capacitances.empty()) {
        auto median=capacitances.begin()+capacitances.size()/2;
        std::nth_element(capacitances.begin(),median,capacitances.end());
        typical=*median;
    }
    n+=inductors;

    // Expand ideal rails and buffered signals into the free node / input
    // basis. KCL is imposed only on free nodes. A VCVS draws no input current.
    vector<Sparse> expression(c.nodes);
    vector<int> visit(c.nodes);
    std::function<void(int,int)> expand = [&](int k, int depth) {
        if (k<0 || visit[k]==2) return;
        if (visit[k] || depth>256) bad("Cyclic or too deep a VCVS chain.");
        visit[k]=1;
        auto& z=expression[k];
        if (free[k]>=0) z.emplace_back(free[k],1);
        else {
            const Device& d=*forced[k];
            R sign=d.pin[0]==k ? 1 : -1;
            if (d.kind==Kind::V) z.emplace_back(n+source[k],sign);
            else for (int j : {2,3}) {
                int p=d.pin[j];
                if (p<0) continue;
                expand(p,depth+1);
                if (z.size()+expression[p].size()>4096) bad("VCVS expansion too large.");
                for (auto [u,v] : expression[p])
                    z.emplace_back(u,v*((j==2 ? sign : -sign)*d.value));
            }
        }
        visit[k]=2;
    };
    for (int i=0; i<c.nodes; ++i) expand(i,0);

    Matrix g(n,Row(n+m)), cap(n,Row(2*n+m));
    // A floating capacitor island has one static constraint. The sum
    // of its KCL equations cancels all internal charge exactly, even
    // if rounding the entries of C first would destroy the nullspace.
    vector<int> component(branch+1);
    std::iota(component.begin(),component.end(),0);
    auto root=[&](int j) {
        while (component[j]!=j) j=component[j];
        return j;
    };
    int current=branch;
    int p=0;
    for (auto& d : c.devices) {
        if (d.kind==Kind::C) {
            auto id=[&](int k) { return root(k<0 || free[k]<0 ? branch : free[k]); };
            component[id(d.pin[0])]=id(d.pin[1]);
        }
        if (d.kind==Kind::L) {
            int k=current++;
            R z=std::ldexp(R(1),(std::ilogb(d.value)-typical)/2);
            if (!(z>0 && std::isfinite(z)))
                throw Error("E_RANGE","Inductor scaling exceeds skew arithmetic range.");
            cap[k][k]=-Box(d.value)/z;
            for (int side : {0,1}) {
                int node=d.pin[side];
                if (node<0) continue;
                R sign=side==0 ? 1 : -1;
                if (free[node]>=0) g[free[node]][k]+=Box(sign)/z;
                for (auto [j,v] : expression[node]) g[k][j]+=(j<n ? sign : -sign)*v;
            }
            continue;
        }
        if (d.kind==Kind::E) continue;
        for (int k : {0,1}) {
            int node=d.pin[k];
            if (node<0 || free[node]<0) continue;
            int i=free[node];
            if (d.kind==Kind::I) g[i][n+p] += k==0 ? -1 : 1;
            if (d.kind!=Kind::R && d.kind!=Kind::C) continue;
            Box y = d.kind==Kind::R ? Box(1)/d.value : Box(d.value);
            auto& a = d.kind==Kind::R ? g : cap;
            a[i][i]+=y;
            int other=d.pin[1-k];
            if (other>=0)
                for (auto [j,v] : expression[other])
                    a[i][j]+=(j<n ? -y : y)*v;
        }
        if (d.kind==Kind::I || d.kind==Kind::V) ++p;
    }
    for (int k=0;k<branch;++k) if (root(k)==k && k!=root(branch)) {
        for (int i=0;i<branch;++i) if (i!=k && root(i)==k)
            for (int j=0;j<n+m;++j) g[k][j]+=g[i][j];
        std::fill(cap[k].begin(),cap[k].end(),Box{});
    }
    auto& q=c.queries[0];
    Row output(n+m);
    auto tap=[&](int k,R weight) {
        if (k>=0) for (auto [j,w] : expression[k]) output[j]+=weight*w;
    };
    R sign=q.metric==Metric::Max ? 1 : -1;
    tap(q.index,sign);
    tap(q.negative,-sign);
    // Eliminate resistive-only KCL rows before solving for the
    // differential state. Substitute into C as well as G when such a
    // voltage drives the control input of a capacitive output buffer.
    for (int k=n-1;k>=0;--k) {
        if (!std::all_of(cap[k].begin(),cap[k].end(),[](Box x){return x.zero();})) continue;
        // The chosen island representative need not have a DC path
        // leading outside the island. Pivot on any resolved coefficient,
        // keeping the voltage probe in the same unknown ordering.
        if (g[k][k].lo<=0 && g[k][k].hi>=0) {
            int pivot=k;
            R best=0;
            for (int j=0;j<n;++j) {
                R score=std::max(g[k][j].lo,-g[k][j].hi);
                if (score>best) { pivot=j; best=score; }
            }
            if (!best) bad("No resolved static pivot in a capacitor island.");
            for (int i=0;i<n;++i) {
                std::swap(g[i][k],g[i][pivot]);
                std::swap(cap[i][k],cap[i][pivot]);
            }
            std::swap(output[k],output[pivot]);
        }
        Box inv=Box(1)/g[k][k];
        for (int j=0;j<n+m;++j) if (j!=k) {
            Box factor=g[k][j]*inv;
            for (int i=0;i<n;++i) if (i!=k) {
                g[i][j]+= -g[i][k]*factor;
                cap[i][j]+= -cap[i][k]*factor;
            }
            output[j]+=(j<n ? -output[k] : output[k])*factor;
        }
        output.erase(output.begin()+k);
        g.erase(g.begin()+k);
        cap.erase(cap.begin()+k);
        --n;
        for (int i=0;i<n;++i) {
            g[i].erase(g[i].begin()+k);
            cap[i].erase(cap[i].begin()+k);
            cap[i].pop_back();
        }
    }
    // G x + C x' = P u + Q u'. A unit step of port i gives
    // X_i + exp(Ht) D_i, with X=G^-1 P, D=C^-1 Q-X, H=-C^-1 G.
    for (int i=0;i<n;++i)
        for (int j=0;j<n;++j) cap[i][n+m+j]=-g[i][j];
    eliminate(g);
    eliminate(cap);
    h.assign(n,Row(n));
    for (int i=0;i<n;++i)
        for (int j=0;j<n;++j) h[i][j]=cap[i][n+m+j];

    probe.assign(output.begin(),output.begin()+n);
    for (int j=0;j<m;++j) {
        auto& u=drivers[j];
        u.dc=output[n+j];
        for (int i=0;i<n;++i) {
            u.dc += probe[i]*g[i][n+j];
            u.deficit.push_back(cap[i][n+j]-g[i][n+j]);
        }
        bias += initial[j]*u.dc;
    }
}

Impulse::Impulse(Network& net,double stop) {
    const int n=int(net.h.size());
    if (!(stop>0 && std::isfinite(stop))) bad("Require a finite positive skew horizon.");
    if (net.passive) {
        slabs=std::move(net.slabs);
        return;
    }
    dt=std::ldexp(R(1),std::ilogb(stop));
    Matrix a=net.h;
    R size=0;
    for (auto& row : a) size=std::max(size,norm(row));
    while (up(size*dt)>0.25) dt*=0.5;
    // Slab offsets and indices use exact powers of two. Refuse a
    // scale whose reciprocal cannot be used to normalize local times.
    if (!(dt>0 && std::isfinite(1/dt)))
        throw Error("E_RANGE","Impulse slab width exceeds skew arithmetic range.");
    if (stop/dt > 8192 || (stop/dt+1)*n*order > 2000000)
        bad("Too many impulse slabs. Shorten the measurement window or reduce stiffness.");
    for (auto& row : a) for (auto& x : row) x=x*dt;
    Matrix transition(n,Row(n));
    for (int i=0; i<n; ++i) {
        Row unit(n);
        unit[i]=1;
        auto poly=coefficients(unit,a);
        for (int j=0;j<n;++j) {
            Box value(-remainder,remainder);
            for (auto& row : poly) value+=row[j];
            transition[i][j]=value;
        }
    }
    // Boxing a rotating row at every step can amplify interval widths
    // exponentially even for a decaying mode. Enclose T^(2^k) by squaring
    // and reach slab j from j with its low bit cleared. This gives a
    // logarithmic depth of interval products for each row.
    vector<Matrix> powers;
    powers.push_back(std::move(transition));
    Row v=net.probe, integral(n);
    for (unsigned j=0; dt*j<stop; ++j) {
        if (j) {
            size_t k=std::countr_zero(j);
            if (k==powers.size()) {
                Matrix square;
                for (const Row& row : powers.back())
                    square.push_back(multiply(row,powers.back()));
                powers.push_back(std::move(square));
            }
            v=multiply(slabs[j & (j-1)].coefficients[0],powers[k]);
        }
        Slab s{integral,coefficients(v,a),up(norm(v)*remainder),dt*j,dt};
        for (int i=0; i<n; ++i) {
            Box u(-s.tail,s.tail);
            for (int k=0;k<=order;++k) u+=s.coefficients[k][i]/(k+1);
            integral[i]+=dt*u;
        }
        slabs.push_back(std::move(s));
    }
}

Curve::Curve(const Driver& d, const Impulse& imp)
    : driver(d), dt(imp.dt) {
    R magnitude=0;
    for (auto x : d.deficit) magnitude=std::max(magnitude,x.mag());
    auto product=imp.dt ? dot : project;
    sections.reserve(imp.slabs.size());
    for (auto& s : imp.slabs) {
        auto& w=sections.emplace_back();
        w.start=s.start;
        w.width=s.width;
        w.integral=product(s.integral,d.deficit);
        w.tail=up(s.tail*magnitude);
        for (int k=0;k<=order;++k) w.coeff[k]=product(s.coefficients[k],d.deficit);
    }
}

Response::Response(const vector<const Driver*>& inputs, const Impulse& imp, R stop, R gap)
    : window(*inputs.front()) {
    vector<R> knots;
    for (auto d : inputs) {
        curves.emplace_back(*d,imp);
        for (auto& edge : d->edges) knots.push_back(edge.time);
    }
    std::sort(knots.begin(),knots.end());
    knots.erase(std::unique(knots.begin(),knots.end()),knots.end());
    int budget=65536;
    R prev=0;
    for (R t : knots) {
        if (t>stop) break;
        peaks.push_back({t,t,t,sample(t).hi});
        if (t>prev) isolate(prev,t,gap,budget);
        prev=t;
    }
    if (stop>prev) isolate(prev,stop,gap,budget);
}

Box Curve::ramp(Box age, int derivative) const {
    bool past=age.lo<0;
    int count=int(sections.size());
    auto index=[&](R t) {
        if (dt) return std::clamp(int(t/dt),0,count-1);
        auto it=std::upper_bound(sections.begin(),sections.end(),t,
                                 [](R x,const Section& s){ return x<s.start; });
        return std::max(0,int(it-sections.begin())-1);
    };
    int first=index(std::max(R(0),age.lo)), last=index(age.hi);
    Box result;
    for (int j=first; j<=last; ++j) {
        auto& s=sections[j];
        R start=s.start, dt=s.width;
        Box t(std::max(age.lo,start),std::min(age.hi,start+dt));
        Box z=(t-start)/dt;
        Box p, value;
        if (derivative==2) {
            for (int k=order;k>0;--k) p=p*z+s.coeff[k]*k;
            // Differentiating the omitted powers of z costs at most
            // 2*(1/4)^19/18! in row norm, less than 32*2^-90.
            value=(p+Box(-s.tail,s.tail)*32)/dt;
        } else {
            for (int k=order;k>=0;--k)
                p=p*z+(derivative ? s.coeff[k] : s.coeff[k]/(k+1));
            p+=Box(-s.tail,s.tail);
            value=derivative ? driver.dc+p : driver.dc*t+s.integral+(t-start)*p;
        }
        result=(j==first && !past) ? value : join(result,value);
    }
    return result;
}

// Slopes on the open age interval, or values on the closed interval.
// A pre-launch response vanishes because the deck starts at steady state.
Box Curve::sample(Box age, bool derivative) const {
    // After a single ramp, its slope response is the divided difference
    // of two shifted step responses. Bound this difference directly by
    // the mean value theorem. It avoids subtracting nearly equal intervals
    // and subdividing an entire time constant down to the ramp width.
    Box mean(-infinity,infinity);
    if (derivative && driver.finite_ramp && age.lo>=driver.edges[1].time) {
        auto [start,slope]=driver.edges[0];
        R finish=driver.edges[1].time;
        Box ages=age-Box(start,finish);
        ages.lo=std::max(R(0),ages.lo);
        mean=slope*(Box(finish)-start)*ramp(ages,2);
    }
    Box value;
    for (auto [start,slope] : driver.edges) {
        if (age.hi<=start) break;
        Box offset=age-start;
        if (age.lo>=start) offset.lo=std::max(R(0),offset.lo);
        value += slope*ramp(offset,derivative);
    }
    // The mean alone need not shrink with the search interval.
    // Opposite slopes of two lockstep sources can almost cancel.
    value.lo=std::max(value.lo,mean.lo);
    value.hi=std::min(value.hi,mean.hi);
    if (value.lo>value.hi) bad("Inconsistent derivative bounds after ramp.");
    return value;
}

Box Response::sample(Box age, bool derivative) const {
    Box value;
    for (auto& curve : curves) value+=curve.sample(age,derivative);
    return value;
}

// A nonzero derivative over a smooth interval excludes every interior
// extremum. Retain unresolved brackets only after bounding their excursion.
void Response::isolate(R a, R b, R gap, int& budget, int depth) {
    if (--budget<0 || depth>=128) bad("Stationary point search exhausted. Widen --gap.");
    Box slope=sample({a,b},true);
    if (slope.lo>0 || slope.hi<0) return;
    R mid=std::midpoint(a,b);
    // A sum of independently ranged shifted ramps loses their common
    // time. On this open interval there are no slope knots, so keep
    // cancellation at the center and range just the curvature.
    if (a<mid && mid<b && !slope.zero() && (Box(slope.mag())*(Box(b)-a)).hi>gap) {
        Box curvature;
        for (auto& curve:curves) for (auto [start,change]:curve.driver.edges) {
            if (start>=b) break;
            Box age=Box(a,b)-start;
            age.lo=std::max(R(0),age.lo);
            curvature+=change*curve.ramp(age,2);
        }
        Box local=sample(mid,true)+curvature*(Box(a,b)-mid);
        slope.lo=std::max(slope.lo,local.lo);
        slope.hi=std::min(slope.hi,local.hi);
        if (slope.lo>slope.hi) bad("Inconsistent derivative bounds during peak search.");
        if (slope.lo>0 || slope.hi<0) return;
    }
    Box center=sample(mid);
    Box spread=Box(slope.mag())*(Box(b)-a);
    // Bisection controls the excursion, not the arithmetic uncertainty
    // at a single time. Keep the whole upper enclosure of that sample.
    // Search::bound still has to close the global gap against a legal
    // rounded witness, even if the stationary point is exactly known.
    if (spread.hi<=gap) {
        peaks.push_back({a,b,mid,up(center.hi+spread.hi)});
        return;
    }
    if (!(mid>a && mid<b))
        bad("Impulse enclosure cannot reach requested --gap. Widen the gap or reduce stiffness.");
    isolate(a,mid,gap,budget,depth+1);
    isolate(mid,b,gap,budget,depth+1);
}
} // namespace mirch::skew
