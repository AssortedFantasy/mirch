// Generate one common sizing script, run it through a selected solver and
// emit every measurement as full-precision doubles in row-major order.
#include "analysis.hpp"
#include "meter.hpp"
#include "feed_sweep.hpp"
#include "feed_tape.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>

using namespace mirch;

Device& named(Circuit& c, const string& name) {
    for (auto& d : c.devices) if (d.name==name) return d;
    throw std::runtime_error("No device " + name);
}

int main(int argc, char** argv) {
    if (argc!=4) {
        std::cerr << "Usage: run {generic|scalar|replay|table} COUNT {width|load}\n";
        return 2;
    }
    string mode=argv[1], sweep=argv[3];
    const int count=std::stoi(argv[2]);
    if (count<2 || (sweep!="width" && sweep!="load")) return 2;
    auto deck=parse("examples/cell/chain.cir");
    auto& n=named(deck,"Mn6");
    auto& p=named(deck,"Mp6");
    auto& cap=named(deck,"C6");
    vector<FeedSize> points;
    points.reserve(count);
    for (int i=0; i<count; ++i) {
        double mult=0.9+0.2*i/(count-1);
        double load=(sweep=="width" || i%3==0) ? 10 : (i%3==1 ? 3 : 40);
        points.push_back({1e-6*mult,1.7e-6*mult,1e-15*load});
    }
    FeedTable output;
    Stats total;
    if (mode=="table") {
        if (!feed_sweep(deck,n.pin[0],points,output,total)) {
            std::cerr << "Unsupported sizing sweep\n";
            return 1;
        }
    } else {
        output.reserve(count*deck.queries.size());
        FeedCache cache;
        if (mode=="generic") {
            deck.opt.atol=0.001;
            deck.opt.rtol=0.01;
        }
        for (const auto& x : points) {
            n.w=x.wn;
            p.w=x.wp;
            cap.value=x.cap;
            Results results;
            Stats s;
            if (mode=="generic") {
                Meter meter(deck);
                transient(deck,[&](double t,const Vec& state){ meter.sample(t,state); },s);
                results=meter.finish();
            } else if (mode=="scalar") {
                if (!feed(deck,results,s)) return 1;
            } else if (mode=="replay") {
                if (!cache.solve(deck,results,s)) return 1;
            } else return 2;
            total.steps+=s.steps;
            total.feed_computed+=s.feed_computed;
            total.feed_reused+=s.feed_reused;
            total.device_evals+=s.device_evals;
            for (const auto& r : results) {
                if (r.status!="ok") {
                    std::cerr << "Missing measurement in case " << output.size()/deck.queries.size() << '\n';
                    return 1;
                }
                output.emplace_back(r.value);
            }
        }
    }
    if (output.size()!=count*deck.queries.size()) return 1;
    Vec raw;
    raw.reserve(output.size());
    for (auto x : output) {
        if (!x || !std::isfinite(*x)) {
            std::cerr << "Missing measurement in case " << raw.size()/deck.queries.size() << '\n';
            return 1;
        }
        raw.push_back(*x);
    }
    std::cerr << total.feed_computed << ' ' << total.feed_reused << ' ' << total.device_evals << '\n';
    if (std::fwrite(raw.data(),sizeof(double),raw.size(),stdout)!=raw.size()) return 1;
    return std::fflush(stdout)==0 ? 0 : 1;
}
