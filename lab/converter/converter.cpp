// Synchronous buck experiment. Build with a C++20 compiler; see README.md.
#include "plant.hpp"
#include "reference.hpp"
#include "jump.hpp"

#include <charconv>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace buck {

using Count = std::int64_t;

struct Request {
    std::string method = "jump", trace;
    State initial;
    std::vector<Count> samples;
    Count cycles = 5000, connect = 2000, release = 3000;
    double offset = .801, gain = .0002, dither = 0;
    double kick(Count k) const { return k%2 ? -dither : dither; }
    int steps = 64;
};

struct Summary {
    double low = 1e10, high = -1e10, ripple = 0;
    double delta_i=0, delta_d=0;
    Count first = -1;
    int consecutive = 0;

    void update(Count index, const Cycle& c) {
        low = std::min(low,c.lo);
        high = std::max(high,c.hi);
        ripple = std::max(ripple,c.hi-c.lo);
        if (first < 0) {
            consecutive = std::abs(c.mean-target) <= .01*target ? consecutive+1 : 0;
            if (consecutive == 20) first = index-19;
        }
    }
};

struct Run {
    struct Sample {
        Count index;
        State start;
        Cycle output;
    };
    std::vector<Sample> samples;
    Summary total, span[3];
    State x;
    double projected_error = 0;
    Energy e;
    double falling[2] = {};
    Count visits = 0, jumps = 0, skipped = 0, rejected = 0;

    explicit Run(State init) : x(init) {}

    void write(const Request& r) {
        double gate = r.cycles * gate_loss;
        double stored = x.energy() - r.initial.energy();
        double closure = e.input - stored - e.winding - e.load - e.switches;
        std::cout << std::setprecision(17)
                  << "{\"method\":\"" << r.method << "\",\"cycles\":" << r.cycles
                  << ",\"steps\":" << r.steps << ",\"visits\":" << visits << ",\"jumps\":" << jumps
                  << ",\"skipped\":" << skipped << ",\"rejected\":" << rejected
                  << ",\"projected_error\":" << projected_error
                  << ",\"min_V\":" << total.low << ",\"max_V\":" << total.high
                  << ",\"ripple_V\":" << total.ripple
                  << ",\"final_A\":" << x.i << ",\"final_V\":" << x.v
                  << ",\"final_duty\":" << x.d
                  << ",\"offset_ns\":" << 1000*r.offset
                  << ",\"fall_ns\":[" << falling[0]*1000 << "," << falling[1]*1000 << "]"
                  << ",\"rail_uJ\":" << e.input << ",\"gate_uJ\":" << gate
                  << ",\"switch_uJ\":" << e.switches << ",\"winding_uJ\":" << e.winding
                  << ",\"load_uJ\":" << e.load << ",\"storage_change_uJ\":" << stored
                  << ",\"imbalance_uJ\":" << closure
                  << ",\"spans\":[";
        for (int j=0; j<3; ++j) {
            auto& q=span[j];
            std::cout << (j?",":"") << "{\"min_V\":" << q.low << ",\"max_V\":" << q.high
                      << ",\"last_delta_A\":" << q.delta_i << ",\"last_delta_duty\":" << q.delta_d
                      << ",\"ripple_V\":" << q.ripple << ",\"recovery_cycle\":";
            if (q.first >= 0) std::cout << q.first; else std::cout << "null";
            std::cout << "}";
        }
        std::cout << "],\"samples\":[";
        for (std::size_t j=0; j<samples.size(); ++j) {
            const auto& p=samples[j];
            const auto& c=p.output;
            std::cout << (j?",":"") << "{\"cycle\":" << p.index << ",\"start_A\":" << p.start.i
                      << ",\"start_V\":" << p.start.v << ",\"duty\":" << p.start.d
                      << ",\"end_A\":" << c.x.i << ",\"end_V\":" << c.x.v
                      << ",\"mean_V\":" << c.mean << ",\"min_V\":" << c.lo
                      << ",\"max_V\":" << c.hi << ",\"switch_uJ\":" << c.e.switches << "}";
        }
        std::cout << "]}\n";
    }
};

Run solve(const Request& r) {
    std::ofstream trace;
    if (!r.trace.empty()) {
        trace.exceptions(std::ios::failbit | std::ios::badbit);
        trace.open(r.trace);
        trace << "cycle,start_A,start_V,duty,end_A,end_V,mean_V,min_V,max_V,switch_uJ\n"
              << std::setprecision(17);
    }
    Run out(r.initial);
    Count k = 0;
    auto requested=[&]() {
        return out.samples.size() < r.samples.size() ? r.samples[out.samples.size()] : r.cycles;
    };
    auto record = [&](const Cycle& c) {
        if (trace.is_open()) {
            trace << k << ',' << out.x.i << ',' << out.x.v << ',' << out.x.d
                  << ',' << c.x.i << ',' << c.x.v << ',' << c.mean << ',' << c.lo
                  << ',' << c.hi << ',' << c.e.switches << '\n';
        }
        if (requested()==k) out.samples.push_back({k,out.x,c});
        ++out.visits;
        out.x = c.x;
        out.e += c.e;
        out.total.update(k++, c);
    };
    for (int span=0; span<3; ++span) {
        const Count end = span==0 ? r.connect : span==1 ? r.release : r.cycles;
        const double g = (span==1 ? 2. : 1.)/R;
        auto& q = out.span[span];
        jump::Tail tail{g,r.gain,out.visits};
        Count attempt=k;
        while (k < end) {
            if (out.visits>=1000000)
                throw std::runtime_error("one million resolved cycles exceeded");
            if (r.method=="jump" && !tail.unavailable && q.first>=0 && k>=attempt && end-k>=128) {
                jump::Tail::Result jump;
                // Keep the last two phases of each span for a direct
                // odd/even diagnostic, even on an accepted jump.
                tail.kick=r.kick(k);
                Count pairs=(end-k-2)/2;
                if (tail.attempt(out.x,pairs,jump)) {
                    for (auto item : {&q,&out.total}) {
                        item->low=std::min(item->low,jump.low);
                        item->high=std::max(item->high,jump.high);
                        item->ripple=std::max(item->ripple,jump.ripple);
                    }
                    out.projected_error=std::max(out.projected_error,jump.estimated_error);
                    while (requested()<k+2*pairs) {
                        Count index=requested();
                        State start=index==k ? out.x : tail.sample(jump,index-k);
                        Cycle c=cycle(start,g,r.gain,r.kick(index));
                        out.samples.push_back({index,start,c});
                        ++out.visits;
                    }
                    out.x=jump.final;
                    out.e+=jump.energy;
                    ++out.jumps;
                    out.skipped+=pairs*2;
                    k+=pairs*2;
                    continue;
                }
                ++out.rejected;
                attempt=k+32;
            }
            auto c = r.method=="reference" ? reference::period(out.x,g,r.gain,r.steps,r.kick(k))
                                           : cycle(out.x,g,r.gain,r.kick(k));
            q.delta_i=c.x.i-out.x.i;
            q.delta_d=c.x.d-out.x.d;
            q.update(k,c);
            record(c);
        }
        if (span<2) {
            // Stop before the edit cycle. Resolve that entire period on the
            // physical grid with the exact gate and load knots.
            out.falling[span] = T*out.x.d;
            record(reference::period(out.x,g,r.gain,r.steps,
                                     r.kick(k),r.offset,(span==0 ? 2. : 1.)/R));
        }
    }
    if (trace.is_open()) trace.close();
    return out;
}

Request parse(int argc, char** argv) {
    Request r;
    bool specified=false;
    for (int k=1;k<argc;++k) {
        std::string_view flag=argv[k];
        auto argument = [&]() -> std::string_view {
            if (++k == argc) throw std::runtime_error("missing argument for "+std::string(flag));
            return argv[k];
        };
        auto value = [&]<typename Number>(Number& dest) {
            auto v=argument();
            auto [p,ec]=std::from_chars(v.data(),v.data()+v.size(),dest);
            if (ec != std::errc() || p!=v.end() || !std::isfinite(dest))
                throw std::runtime_error("invalid number for "+std::string(flag));
        };
        if (flag=="--method") r.method=argument();
        else if (flag=="--sample") value(r.samples.emplace_back());
        else if (flag=="--trace") r.trace=argument();
        else if (flag=="--cycles") value(r.cycles);
        else if (flag=="--connect") value(r.connect);
        else if (flag=="--release") value(r.release);
        else if (flag=="--offset-ns") { value(r.offset); r.offset/=1000; }
        else if (flag=="--gain") value(r.gain);
        else if (flag=="--dither") value(r.dither);
        else if (flag=="--steps") { value(r.steps); specified=true; }
        else if (flag=="--initial") { value(r.initial.i); value(r.initial.v); value(r.initial.d); }
        else throw std::runtime_error("unknown option "+std::string(flag));
    }
    if (!specified && r.method=="reference") r.steps=256;
    if (r.method!="reference" && r.method!="direct" && r.method!="jump") throw std::runtime_error("unknown method");
    if (r.method=="jump" && !r.trace.empty())
        throw std::runtime_error("full traces require --method direct or --method reference");
    if (!(r.cycles<=1000000000000LL && r.connect>=1 && r.release>=1 &&
          r.release-r.connect>=2 && r.cycles>=r.release && r.cycles-r.release>=2 && r.offset>=0 && r.offset<T &&
          r.steps>=1 && r.steps<=8192 && r.gain>=0 && r.gain<=.05 && std::abs(r.dither)<=.05 &&
          r.initial.d>=.1 && r.initial.d<=.8 && r.initial.v>=0 && r.initial.v<=rail &&
          r.initial.i>=.1 && r.initial.i<=7))
        throw std::runtime_error("check load schedule, gain, initial state or step count");
    if (!std::is_sorted(r.samples.begin(),r.samples.end()) ||
        std::adjacent_find(r.samples.begin(),r.samples.end())!=r.samples.end() ||
        (!r.samples.empty() && (r.samples.front()<0 || r.samples.back()>=r.cycles)))
        throw std::runtime_error("samples must name unique increasing zero-based cycles in the run");
    return r;
}
} // namespace buck

int main(int argc, char** argv) try {
    auto r=buck::parse(argc,argv);
    buck::solve(r).write(r);
} catch(const std::exception& e) {
    std::cerr << "converter: " << e.what() << '\n';
    return 1;
}
