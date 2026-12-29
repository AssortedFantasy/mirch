#include "analysis.hpp"
#include "error.hpp"
#include "feed_tape.hpp"
#include "feed_sweep.hpp"

#include <algorithm>
#include <cassert>

using namespace mirch;

namespace {
Device& device(Circuit& c, const string& name) {
    auto it = std::find_if(c.devices.begin(), c.devices.end(),
                           [&](const Device& d) { return d.name == name; });
    assert(it != c.devices.end());
    return *it;
}

Results verify(Circuit& c, int reused) {
    Results fresh, warm;
    Stats stats, gold;
    FeedTape tape;
    assert(feed_reuse(c,warm,stats) && stats.method == "feed-replay");
    assert(feed_tape(c,fresh,gold,tape));
    assert(fresh.size()==warm.size() && tape.gates.size() == 6);
    assert(stats.feed_reused == reused && stats.feed_computed == 6-reused);
    if (reused==6) assert(stats.device_evals == 0);
    for (size_t j=0; j<warm.size(); ++j) {
        auto& a = fresh[j];
        auto& b = warm[j];
        assert(a.status == b.status && a.unit == b.unit);
        if (a.unit=="s") assert(a.value == b.value);
        if (a.unit=="V") assert(std::abs(a.value-b.value) <= 2*tape.grid.margin);
        // Completing a rising tail by charge balance costs at most C*margin.
        if (a.unit=="C") assert(std::abs(a.value-b.value) <= 100e-15*tape.grid.margin);
    }
    return warm;
}
void observe(Circuit c, bool reuse, size_t budget) {
    FeedCache cache(budget);
    auto solve=[&]() {
        Results r;
        Stats s;
        assert(reuse ? cache.solve(c,r,s) : feed(c,r,s));
        assert(s.method == (reuse ? "feed-replay" : "feed-rk4"));
        return r;
    };
    Results old=solve();
    auto rail=c.queries.back();
    auto power=c.queries[3];
    auto extra=[&](Query q,Metric how,double from=0,double to=1e-8) {
        q.metric=how;
        q.at=q.from=from;
        q.to=to;
        c.queries.push_back(q);
    };
    auto same=[&](const Results& r) {
        for (size_t j=0; j<old.size(); ++j) {
            assert(r[j].value==old[j].value);
            assert(r[j].status==old[j].status);
        }
    };
    extra(rail,Metric::Value,1.22e-9);
    same(solve());
    extra(power,Metric::Min);
    extra(power,Metric::Integral,0,1.2e-9);
    extra(power,Metric::Integral,1.2e-9);
    extra(power,Metric::Value,1.17e-9);
    extra(rail,Metric::Max);
    rail.index=-1;
    extra(rail,Metric::Integral);
    auto observed=solve();
    same(observed);
    assert(observed[11].value < -1e-5);
    assert(std::abs(observed[12].value + observed[13].value - observed[3].value) < 1e-28);
    assert(observed[14].value < 0 && observed[16].value == 0);
    std::reverse(c.queries.begin(),c.queries.end());
    auto reversed=solve();
    std::reverse(reversed.begin(),reversed.end());
    for (size_t j=0; j<observed.size(); ++j)
        assert(observed[j].value == reversed[j].value);
}

void boundaries(Circuit c) {
    int x6=device(c,"Mn6").pin[0], x5=device(c,"Mn5").pin[0];
    int vdd=device(c,"Vdd").pin[0], input=device(c,"Vin").pin[0];
    auto& drive=device(c,"Vin").source.args;
    const double end=drive[4];
    Stats stats;
    Results r, baseline;
    FeedCache cache;
    FeedTape tape;
    assert(cache.solve(c,baseline,stats));
    auto edge=[&](int pos,int neg,double level,Metric metric) {
        auto q=c.queries.front();
        q.index=pos;
        q.negative=neg;
        q.level=level;
        q.metric=metric;
        c.queries.push_back(q);
    };
    const size_t first=c.queries.size();
    edge(x6,-1,1.8,Metric::Rise);
    edge(x5,-1,0,Metric::Fall);
    edge(-1,x6,-1.8,Metric::Fall);
    edge(vdd,x6,0,Metric::Fall);
    edge(x6,vdd,0,Metric::Rise);
    edge(x6,x5,1.8,Metric::Rise);
    edge(input,-1,1.8,Metric::Rise);
    c.queries.back().to=std::nextafter(end,0.);
    edge(input,-1,1.8,Metric::Rise);
    c.queries.back().from=end;
    edge(vdd,input,0,Metric::Fall);
    auto check=[&]() {
        for (size_t i=first; i<first+7; ++i)
            assert(r.at(i).status=="no_crossing_in_window");
        for (size_t i=first+7; i<first+9; ++i)
            assert(r.at(i).status=="ok" && r.at(i).value==end);
        for (size_t i=first+9; i<c.queries.size(); ++i)
            assert(r.at(i).status=="uncertain_crossing");
    };
    assert(cache.solve(c,r,stats) && stats.feed_reused==6);
    check();
    for (size_t j=0; j<first; ++j) assert(r[j].value==baseline[j].value);
    vector<FeedSize> rows(32,{1e-6,1.7e-6,10e-15});
    FeedTable table;
    assert(feed_sweep(c,x6,rows,table,stats) && !table.at(first));
    auto copy=table;
    edge(x6,-1,std::nextafter(1.8,0.),Metric::Rise);
    edge(x5,-1,1e-14,Metric::Fall);
    assert(!feed_sweep(c,x6,rows,table,stats) && table==copy);
    for (double load : {10e-15,40e-15}) {
        device(c,"C6").value=load;
        assert(cache.solve(c,r,stats) && stats.method=="feed-replay");
        check();
        assert(feed_tape(c,r,stats,tape));
        check();
        assert(feed(c,r,stats));
        check();
    }
    // A changing primary drive with a shoulder is outside replay.
    // It still reaches its rail at the exact prescribed corner.
    drive.insert(drive.begin()+4,{1.02e-9,0.25});
    assert(feed(c,r,stats));
    check();
    // Uncertain events on a fixed prefix cannot be reduced to an empty
    // optional in the vectorized leaf table either.
    drive.erase(drive.begin()+4,drive.begin()+6);
    c.queries={c.queries.back()};
    assert(!feed_sweep(c,x6,rows,table,stats) && table==copy);
}

void refine(Circuit c, double tail) {
    // At 3 um the first three nominal tolerances used to give identical
    // trajectories on the wrong side of a close 1.16892894 ns limit.
    device(c,"Mp6").w=3e-6;
    const double end=device(c,"Vin").source.args[4];
    c.opt.stop=end+tail;
    for (auto& q : c.queries) {
        q.to=c.opt.stop;
        if (q.metric==Metric::Value) q.at=c.opt.stop;
    }
    FeedCache cache;
    Stats previous;
    vector<double> delay;
    for (int i=0; i<=8; ++i) {
        const double scale=std::pow(10.,-0.5*i);
        c.opt.rtol=1e-3*scale;
        c.opt.atol=1e-5*scale;
        Results r;
        Stats s;
        assert(cache.solve(c,r,s) && s.method=="feed-replay");
        assert(s.feed_ramps>previous.feed_ramps && s.feed_computed==6);
        if (tail==0) assert(s.feed_step==0 && s.steps==s.feed_ramps);
        else if (tail<1e-13) {
            assert(s.feed_step==c.opt.stop-end && s.steps==s.feed_ramps+1);
        } else {
            assert(s.feed_step>0 && (!i || s.feed_step<previous.feed_step));
            assert(r.at(1).status=="ok");
            delay.push_back(r.at(1).value);
        }
        previous=s;
        assert(cache.solve(c,r,s) && s.feed_reused==6);
        assert(s.feed_step==previous.feed_step && s.feed_ramps==previous.feed_ramps);
    }
    if (delay.empty()) return;
    constexpr double limit=1.16892894e-9;
    auto uncertainty=[&](int k) {
        return 2*std::max(std::abs(delay[k]-delay[k-1]),std::abs(delay[k-1]-delay[k-2]));
    };
    assert(delay[2]-uncertainty(2)<limit);
    assert(delay.back()+uncertainty(8)<limit);
    // Cross-check on the separate scalar stepping path with a much
    // smaller physical cap. 0.01 fs is below the margin to the limit.
    c.opt.maxstep=0.05e-12;
    Stats s;
    Results reference;
    assert(feed(c,reference,s) && reference.at(1).status=="ok");
    assert(std::abs(delay.back()-reference[1].value)<1e-17);
}

void sweep(Circuit c) {
    auto& n=device(c,"Mn6");
    auto& p=device(c,"Mp6");
    auto& cap=device(c,"C6");
    vector<FeedSize> sizes;
    for (int i=0; i<257; ++i) {
        double f=double(i)/256;
        sizes.push_back({(0.8+0.35*f)*1e-6, (1.4+0.5*f)*1e-6,
                         (i%3==0 ? 40 : i%3==1 ? 10 : 3)*1e-15});
    }
    Stats stats;
    FeedTable table;
    assert(feed_sweep(c,n.pin[0],sizes,table,stats));
    assert(table.size()==sizes.size()*c.queries.size());
    assert(stats.feed_reused>0 && stats.feed_computed>=257);
    FeedCache cache;
    for (size_t i=0; i<sizes.size(); ++i) {
        n.w=sizes[i].wn;
        p.w=sizes[i].wp;
        cap.value=sizes[i].cap;
        Results result;
        assert(cache.solve(c,result,stats));
        for (size_t j=0; j<result.size(); ++j) {
            auto& a=table[i*result.size()+j];
            auto& b=result[j];
            assert(a.has_value()==(b.status=="ok"));
            if (a) {
                const double tol=b.unit=="s" ? 1e-19 : b.unit=="V" ? 3e-12 : 1e-24;
                assert(std::abs(*a-b.value)<=tol);
            }
        }
    }
    auto additional=c.queries.back();
    additional.at=1.17e-9;
    c.queries.push_back(additional);
    FeedTable expanded;
    assert(feed_sweep(c,n.pin[0],sizes,expanded,stats));
    c.queries.pop_back();
    for (size_t j=0; j<table.size(); ++j)
        assert(expanded[j+j/c.queries.size()] == table[j]);
    auto copy=table;
    assert(!feed_sweep(c,device(c,"Mn2").pin[0],sizes,table,stats));
    assert(table==copy);
    sizes.back().cap=-1;
    try {
        feed_sweep(c,n.pin[0],sizes,table,stats);
        assert(false);
    } catch (const Error& e) {
        assert(e.code=="E_SIZE" && table==copy);
    }
}
} // namespace

int main() {
    auto c = parse("examples/cell/chain.cir");
    observe(c,false,32768);
    observe(c,true,32768);
    observe(c,true,500);
    boundaries(c);
    refine(c,8.9e-9);
    refine(c,0);
    refine(c,1e-14);
    sweep(c);
    auto tight=c;
    tight.opt.rtol=3e-5;
    tight.opt.maxstep=0.81e-12;
    sweep(tight);
    auto descending=c;
    auto& args=device(descending,"Vin").source.args;
    for (size_t i=1; i<args.size(); i+=2) args[i]=1.8-args[i];
    for (int j=0; j<3; ++j) descending.queries[j].metric=Metric::Fall;
    sweep(descending);
    auto parallel=c;
    for (auto name : {"Mn4","Mp4","Mn6","Mp6"})
        device(parallel,name).pin[1]=device(parallel,"Mn2").pin[0];
    sweep(parallel);
    // Some lanes cross, others retain partial response at stop.
    auto short_run=c;
    short_run.opt.stop=1.19e-9;
    for (auto& q : short_run.queries) {
        q.to=short_run.opt.stop;
        if (q.metric==Metric::Value) q.at=short_run.opt.stop;
    }
    sweep(short_run);
    auto baseline = verify(c,0);
    verify(c,6);
    auto& last = device(c,"Mn6");
    last.w *= 1.05;
    verify(c,5);
    last.w = std::nextafter(last.w,0.);
    verify(c,5);
    last.w = 1e-6;
    auto restore = verify(c,5);
    for (size_t j=0; j<restore.size(); ++j)
        assert(baseline[j].value==restore[j].value);

    // A coarse variable step can reverse two nearby designs even though
    // both pass absolute error targets. Here the stronger opposing NMOS
    // must slow the rising edge and increase the supplied charge.
    last.w = 1034e-9;
    auto left = verify(c,5);
    last.w = 1085e-9;
    auto right = verify(c,5);
    assert(left[1].value < right[1].value && left[3].value > right[3].value);
    last.w = 1e-6;
    verify(c,5);

    auto& early = device(c,"Mn3");
    early.model.vto += 0.01;
    auto changed = verify(c,2);
    assert(changed[1].value != baseline[1].value);
    early.model.vto -= 0.01;
    verify(c,2);

    // A new measurement inside the otherwise skipped tail must force the
    // terminal gate to retain all its states. The rest is reusable.
    auto mid = c.queries.back();
    mid.at = 1.2e-9;
    c.queries.push_back(mid);
    auto detail = verify(c,5);
    assert(detail.back().value > 1.44 && detail.back().value < 1.799);
    c.queries.pop_back();
    verify(c,5);

    auto& load = device(c,"C6");
    load.value *= 4;
    verify(c,5);
    load.value /= 16;
    verify(c,0); // new, faster scheduling bin
    load.value *= 16;
    verify(c,6); // restored prior plane including its 40 fF leaf
    load.value /= 4;
    verify(c,5);
    auto& drive = device(c,"Vin").source;
    drive.args[4] += 15e-12;
    verify(c,0);

    // Stage four now branches from stage two. Edits at stage three must
    // leave the other branch untouched, including its measured events.
    int tap = device(c,"Mn2").pin[0];
    device(c,"Mn4").pin[1] = tap;
    device(c,"Mp4").pin[1] = tap;
    for (int i=0; i<3; ++i) c.queries[i].metric = Metric::Fall;
    auto fork = verify(c,2);
    early.w *= 1.08;
    auto edited = verify(c,5);
    assert(fork[1].value == edited[1].value && fork[3].value != edited[3].value);

    Results r;
    Stats stats;
    c.opt.maxsteps = 2;
    assert(!feed_reuse(c,r,stats));
    c.opt.maxsteps = 1000;
    early.model.cgd = 1e-15;
    assert(!feed_reuse(c,r,stats));
    early.model.cgd = 0;
    c.cascades.emplace_back();
    assert(!feed_reuse(c,r,stats));
}
