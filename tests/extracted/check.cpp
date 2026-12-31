#include "analysis.hpp"
#include "extraction/residual.hpp"
#include "extraction/rc_bound.hpp"
#include "extraction/rc_boundary.hpp"
#include "extraction/rc_metric.hpp"
#include "extraction/rc_snapshot.hpp"

#include <bit>
#include <bitset>
#include <cassert>

#include <cstdio>
#include <cstdlib>
#include <random>

using namespace mirch::extraction;

// Dense generalized eigensolve on the physical network. Exercise both
// source orientations, shuffled declarations, differential taps, signed
// currents and local edits over several decades of component ratios.
static bool compare(int seed) {
    using namespace mirch;
    std::mt19937 rng(seed);
    auto unit=[&] { return std::generate_canonical<double,53>(rng); };
    int m=2+rng()%6,n=1+rng()%7;
    Circuit c;
    c.nodes=m*(n+1);
    c.names.resize(c.nodes+m);
    c.opt.analysis=Analysis::Tran;
    c.opt.given=true;
    c.opt.stop=5e-6;
    auto add=[&](Kind kind,int i,int j,double value,int branch=-1) {
        Device d;
        d.kind=kind;
        if (rng()%2) std::swap(i,j);
        d.pin={i,j,-1,-1};
        d.branch=branch;
        d.value=value;
        c.devices.push_back(d);
    };
    int type=seed%5,at=rng()%(m*n);
    if (type>=3) at=n+rng()%((m-1)*n);
    double ratio=std::pow(10.,5*unit()-2.5),edit=std::pow(10.,4*unit()-2);
    for (int j=0; j<m; ++j) {
        add(Kind::V,m*n+j,-1,2*unit()-1,c.nodes+j);
        for (int i=0; i<n; ++i) {
            int p=j*n+i;
            add(Kind::R,p,i ? p-1:m*n+j,1e3*(p==at && type==1 ? edit:1));
            add(Kind::C,p,-1,1e-9*(p==at && type==2 ? edit:1));
            if (j && !(type==4 && p==at))
                add(Kind::C,p,p-n,1e-9*ratio*(p==at && type==3 ? edit:1));
        }
    }
    std::shuffle(c.devices.begin(),c.devices.end(),rng);
    for (int k=0; k<9; ++k) {
        Query q;
        q.to=c.opt.stop;
        q.index=rng()%c.nodes;
        q.negative=rng()%c.nodes;
        if (k%3==0) {
            q.current=true;
            q.index=c.nodes+rng()%m;
            q.negative=-1;
        }
        q.metric=k%3==0 || k==7 ? Metric::Integral:Metric::Value;
        q.at=c.opt.stop*unit();
        c.queries.push_back(q);
    }
    Stats a,b;
    Results got,want;
    // Without a complete row the lane order is unknown.
    if (!extracted(c,got,a)) return type==4 && n==1;
    if (!modal(c,want,b)) return false;
    for (int k=0; k<9; ++k) {
        auto& q=c.queries[k];
        double scale=(q.current ? 1e-3:1)*(q.metric==Metric::Integral ? 1e-6:1);
        if (!(std::abs(got[k].value-want[k].value)<=scale*1e-10)) {
            std::fprintf(stderr,"query %d got %.17g, dense %.17g\n",k,got[k].value,want[k].value);
            return false;
        }
    }
    return true;
}


// On small graphs we can afford to enumerate every simple path
// between terminals. The union is exactly the retained node set.
static void boundary(unsigned seed) {
    std::mt19937 rng(seed);
    int n=2+int(rng()%7);
    rc::Boundary cut(n);
    std::vector<std::vector<int>> adjacent(n);
    cut.pin[0]=true;
    auto link=[&](int i,int j) {
        adjacent[i].push_back(j);
        adjacent[j].push_back(i);
    };
    for (int i=1; i<n; ++i) {
        cut.pin[i]=rng()%3==0;
        link(i,rng()%i);
        for (int j=0; j<i; ++j) if (rng()%7==0) link(i,j);
    }
    cut.trim([&](auto add) {
        for (int i=0; i<n; ++i) for (int j:adjacent[i]) if (i<j) add(i,j);
    });
    unsigned kept=0;
    auto visit=[&](auto&& self,int i,unsigned mask)->void {
        mask|=1u<<i;
        if (cut.pin[i]) kept|=mask;
        for (int j:adjacent[i]) if (!(mask>>j&1)) self(self,j,mask);
    };
    for (int i=0; i<n; ++i) if (cut.pin[i]) visit(visit,i,0);
    for (int i=0; i<n; ++i) {
        assert((cut.port[i]==i)==bool(kept>>i&1));
        assert(kept>>cut.port[i]&1);
        if (cut.port[i]!=i)
            for (int j:adjacent[i]) assert(cut.port[j]==cut.port[i]);
    }
}

// Compare the implicit cliques against literal elimination, including
// ties, parallel and reversed edges. A missing fill edge would corrupt
// both the proposal and the check of its full equations.
static void ordering(unsigned seed) {
    std::mt19937 rng(seed);
    int n=1+rng()%32;
    std::vector<unsigned> row(n);
    rc::Ordering plan;
    bool ok=plan.arrange(n,[&](auto add) {
        for (int i=0;i<n;++i) for (int j=0;j<i;++j) if (rng()%7<seed%5) {
            int id=add(i,j);
            assert(id==add(j,i));
            row[i]|=1u<<j;
            row[j]|=1u<<i;
        }
    });
    assert(ok);
    unsigned live=~0u>>(32-n);
    for (auto [first,_,count]:plan.order) {
        int i=plan.neighbor[first];
        assert(live>>i&1);
        live^=1u<<i;
        unsigned neighbors=0;
        for (int j=1;j<count;++j) neighbors|=1u<<plan.neighbor[first+j];
        assert(row[i]==neighbors && std::popcount(neighbors)==count-1);
        for (int j=0;j<n;++j) if (live>>j&1) {
            assert(std::popcount(row[j])>=count-1);
            if (neighbors>>j&1) row[j]=(row[j]|neighbors)&live&~(1u<<j);
        }
    }
    assert(!live);
}

// Force the separator order on a modest, permuted mesh. Include a
// disconnected component too small to have any delayed vertices.
// Rebuild the resulting graph literally, checking each clique.
static void dissection() {
    constexpr int n=48*48+8;
    std::vector<std::bitset<n>> graph(n);
    rc::Ordering plan;
    plan.pattern(n,[&](auto add) {
        auto join=[&](int a,int b) {
            a=71*a%n;
            b=71*b%n;
            graph[a].set(b);
            graph[b].set(a);
            add(a,b);
        };
        for (int i=0;i<n-8;++i) {
            if (i>=48) join(i,i-48);
            if (i%48) join(i,i-1);
        }
        for (int i=n-7;i<n;++i) join(i,i-1);
    });
    assert(plan.eliminate(n,true));
    std::bitset<n> live;
    live.set();
    for (auto [first,_,count]:plan.order) {
        int i=plan.neighbor[first];
        assert(live.test(i));
        live.reset(i);
        auto adjacent=graph[i]&live;
        assert(adjacent.count()==size_t(count-1));
        for (int k=1;k<count;++k) {
            int j=plan.neighbor[first+k];
            assert(adjacent.test(j));
            graph[j]|=adjacent;
        }
    }
    assert(live.none());
}

int main(int argc,char** argv) {
    int trials=argc==2 ? std::atoi(argv[1]):64;
    for (int seed=0; seed<trials; ++seed) {
        boundary(seed);
        ordering(seed);
        if (!compare(seed)) {
            std::fprintf(stderr,"replay seed %d with out/check-extracted %d\n",seed,seed+1);
            return 1;
        }
    }
    // A hub starts above the bucket cutoff. It must become eligible
    // again as the leaves disappear.
    rc::Ordering fan;
    assert(fan.arrange(4096,[](auto add) {
        for (int i=1;i<4096;++i) add(0,i);
    }));
    assert(fan.spokes.size()==8191);
    dissection();

    // A transient has no compression error left at infinite age.
    // Do not forget an independent uncertainty passed to finish().
    for (double error:{0.,1e-12,1e-30}) {
        Spectrum step, early, late;
        step.add(1,1);
        step.add(2,-1);
        assert(step.finish(0,error));
        early.advance(&step,1,.5L);
        late.advance(&step,1,.5L,100);
        assert(!early.within(1e-15));
        assert(late.within(1e-31)==(error==0));
    }

    // A ramp shorter than one ULP of the observation clock still
    // leaves exp(-1) V of lag on a 1 s pole. Straddle time bands and
    // include a null mode, a fast contact and a nearly frozen pole.
    {
        std::vector<rc::Cap> c{{1,-1,1e-12},{2,-1,1},{3,-1,1e8}};
        rc::Metric model(c,4);
        model.root_r={1,1,1,1};
        rc::Snapshot field(model,1);
        assert(field.add(0,{1,1,1,1},0));
        struct Segment { double start,end; int id; Real slope; };
        for (auto [a,b,t]:std::vector<std::array<double,3>>{
                 {0,1e-24,1},{0,.1,1.05},{.25,.75,16.5},
                 {0,1,1},{1,2,1.25},{1,2,2.000001},{1,2,1e6}}) {
            Row lag;
            Real width=Real(std::min(t,b))-a;
            Real age=Real(t)-std::min(t,b);
            std::vector<Segment> segments{{a,b,0,1/(Real(b)-a)}};
            Real error=field.solve(segments,t,32*rc::Metric::residual_eps,lag);
            assert(error<1e-9L && std::abs(lag[0])<=error);
            for (auto [i,_,tau]:c) {
                Real exact=std::exp(-age/tau)*(-std::expm1(-width/tau))*(tau/(Real(b)-a));
                assert(std::abs(lag[i]-exact)<=error);
                assert(std::abs(lag[i]-exact)<1e-13L);
            }
        }
    }

    // The capacitor and age fit in double, but the reciprocal
    // interpolation shift exceeds its range. Keep the wide solve.
    if constexpr (std::numeric_limits<Real>::max_exponent>1024) {
        double t=std::ldexp(1.,-1021);
        std::vector<rc::Cap> c{{0,-1,t}};
        rc::Metric model(c,1);
        model.root_r={1};
        rc::Snapshot field(model,1);
        assert(field.add(0,{1},0));
        struct Segment { double start,end; int id; Real slope; };
        std::vector<Segment> segments{{0,t,0,Real(1)/t}};
        Row lag;
        Real error=field.solve(segments,t,32*rc::Metric::residual_eps,lag);
        assert(error<1e-10L && std::abs(lag[0]+std::expm1(Real(-1)))<=error);
    }

    // Two floating capacitor islands. Only y0, y2 and y4 change
    // a stored voltage. Reversing the plates leaves this unchanged.
    for (int reverse=0; reverse<2; ++reverse) {
        std::vector<rc::Cap> caps{{0,-1,1e-12},{1,2,1e-15},{3,4,1e-14}};
        if (reverse) std::swap(caps[1].a,caps[1].b);
        rc::Metric tree(caps,5);
        tree.root_r={1,2,3,4,5};
        tree.parent={-1,0,1,-1,3};
        rc::ChargeSpace space(tree);
        mirch::Vec v{1,2,3,4,5};
        space.remove_static(tree,v);
        assert(space.dimension()==3);
        for (int i=0; i<5; ++i) assert(std::abs(v[i]-(i%2 ? 0 : i+1))<1e-13);
    }

    // Total variation on a reciprocal ramp includes the algebraic
    // jump. Two opposing exponentials rise to 1/4 then return to zero.
    rc::Bound jump, pulse;
    assert(rc::envelope({0,1},{1,0},jump));
    assert(jump.variation>=1 && jump.variation<1.01);
    assert(rc::envelope({1,2},{1,-1},pulse));
    assert(pulse.variation>=.5L && pulse.variation<.65L);
    assert(pulse.value>=.25L && pulse.value<.4L);

    // A 1 s ramp excites at most one eighth of the column at
    // tau=8 s. An algebraic term has its full gain at every width.
    rc::Bound residual;
    residual.column(4,8);
    residual.column(1,0);
    assert(residual.after(1,0)==1.5 && residual.after(12,0)==5);
    assert(residual.variation==5 && residual.slope==20);

    // r=3 exp(-2t). A=9/4, B=9/32. Cauchy bound >= 3/2.
    Residual scalar({2});
    scalar.add({3},{2},1);
    assert(std::abs(scalar.integral()-std::sqrt(pi*std::sqrt(81.L/128)))<1e-12L);
    assert(std::abs(scalar.peak()-3)<1e-15L);

    // Opposite coefficients, near-coincident rates. Exact L1 integral
    // is delta/(1+delta), way below the resolution of a direct Gram sum.
    for (Real delta : {1e-5L,1e-9L,1e-12L}) {
        Row rates{1,1+delta};
        Residual pair(rates);
        pair.add({1,-1},rates,1);
        Real area=delta/(1+delta);
        Real peak=area*std::exp(-std::log1p(delta)/delta);
        assert(pair.integral()>=area && pair.integral()<2*area);
        assert(pair.peak()>=peak && pair.peak()<4*peak);
    }
}
