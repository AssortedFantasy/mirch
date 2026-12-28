#include "cli_help.hpp"
#include "skew.hpp"
#include "cli_input.hpp"
#include "skew/response.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <queue>
#include <sstream>

namespace mirch::skew {
namespace {

struct Region {
    double a,b;
    R upper;
    bool operator<(const Region& other) const { return upper<other.upper; }
};
struct Search {
    Box base;
    vector<Response> functions;
    Vec witness;
    Box best{-infinity};
    double time=0;
    int boxes=0;
    R upper=0;

    // At fixed t, the maximization separates exactly across drivers.
    // Evaluate the rounded witness too. A legal schedule must be realizable
    // using the binary64 numbers emitted in the result.
    void try_time(double t) {
        Vec delays;
        Box value=base;
        for (const auto& f : functions) {
            double lo=f.window.lo, hi=f.window.hi;
            Box ages=Box(t)-Box(lo,hi);
            Box choice=f.sample(Box(t)-lo);
            double chosen=lo;
            auto offer=[&](double d) {
                Box v=f.sample(Box(t)-d);
                if (v.lo>choice.lo) { choice=v; chosen=d; }
            };
            if (lo!=hi) {
                offer(hi);
                for (auto& p : f.peaks)
                    if (p.b>=ages.lo && p.a<=ages.hi)
                        offer(std::clamp(double(t-p.time),lo,hi));
            }
            value+=choice;
            delays.push_back(chosen);
        }
        if (value.lo>best.lo) {
            best=value;
            witness=std::move(delays);
            time=t;
        }
    }

    // Two independent upper bounds for all observation times in [a,b].
    // First relax the common time and sum the separate maxima. Also bound
    // moving endpoints by chords. Maxima of affine functions are convex,
    // so the summed upper envelope reaches its peak at an endpoint.
    Region bound(double a,double b,bool seed=false) {
        ++boxes;
        R independent=base.hi, left=base.hi, right=base.hi;
        R align=a;
        for (const auto& f : functions) {
            double lo=f.window.lo, hi=f.window.hi;
            Box range=Box(a,b)-Box(lo,hi);
            R peak=-infinity, age=0;
            for (auto& p : f.peaks) if (p.b>=range.lo && p.a<=range.hi && p.upper>peak) {
                peak=p.upper;
                age=p.time;
            }
            Box low=f.sample(Box(a)-hi), high=f.sample(Box(b)-lo);
            if (low.hi>peak) { peak=low.hi; age=R(a)-hi; }
            if (high.hi>peak) { peak=high.hi; age=R(b)-lo; }
            independent=up(independent+peak);
            align=std::max(align,age+lo);
            // Keep the constant interior bound separate from the moving
            // endpoints. For a fixed delay there is no interior choice.
            R common=-infinity;
            if (lo!=hi) for (auto& p : f.peaks)
                if (p.b>=range.lo && p.a<=range.hi) common=std::max(common,p.upper);
            R l=common, r=common;
            auto endpoint=[&](double delay,Box u,Box v) {
                Box slope=f.sample(Box(a,b)-delay,true);
                // If d lies in [p,q], the chord misses by at most
                // theta*(1-theta)*(b-a)*(q-p), even at slope breaks.
                R err=((Box(b)-a)*(Box(slope.hi)-slope.lo)*0.25L).hi;
                l=std::max(l,up(u.hi+err));
                r=std::max(r,up(v.hi+err));
            };
            if (hi==lo) endpoint(lo,low,high);
            else {
                endpoint(hi,low,f.sample(Box(b)-hi));
                endpoint(lo,f.sample(Box(a)-lo),high);
            }
            left=up(left+l);
            right=up(right+r);
        }
        if (seed) try_time(std::clamp(double(align),a,b));
        return {a,b,std::min(independent,std::max(left,right))};
    }

    Search(const Network& net,const Impulse& impulse,const Query& query,double gap)
        : base(net.bias) {
        size_t active=net.drivers.size();
        if (impulse.slabs.size()*active>1000000)
            throw Error("E_SKEW","Too many port projections. Shorten the measurement window.");
        std::unordered_map<int,size_t> shared;
        vector<vector<const Driver*>> controls;
        for (auto& d : net.drivers) {
            size_t group=controls.size();
            if (d.group) group=shared.emplace(d.group,group).first->second;
            if (group==controls.size()) controls.emplace_back();
            controls[group].push_back(&d);
        }
        R target=R(gap)/(8*std::max<size_t>(controls.size(),1));
        for (auto& group : controls)
            functions.emplace_back(group,impulse,query.to,target);
        double a=query.from, b=query.to;
        try_time(a);
        try_time(b);
        std::priority_queue<Region> todo;
        todo.push(bound(a,b,true));
        while (!todo.empty()) {
            auto cell=todo.top();
            upper=std::max(cell.upper,best.hi);
            if (up(upper-best.lo)<=gap) return;
            todo.pop();
            double mid=std::midpoint(cell.a,cell.b);
            if (boxes>65536 || !(cell.a<mid && mid<cell.b))
                throw Error("E_SKEW","Continuous time bound did not close. Widen --gap.");
            try_time(mid);
            todo.push(bound(cell.a,mid));
            todo.push(bound(mid,cell.b));
        }
    }
};

string quote(const string& s) {
    string out="\"";
    for (unsigned char ch : s) {
        if (ch=='"' || ch=='\\') out+='\\';
        out+=ch<32?' ':ch;
    }
    return out+'"';
}
double high(R x) {
    double r=std::nextafter(double(x),infinity);
    if (!std::isfinite(r)) throw Error("E_RANGE","Voltage exceeds output range.");
    return r;
}
double low(R x) { return -high(-x); }

const char* usage="usage: mirch --skew DECK [--delay SOURCE[,SOURCE...]=LO:HI]... [--all LO:HI] [--gap V] [--limit V] [--experiment NAME] [--observe NAME] [NAME=VALUE ...]";

Delay window(const BoundCase& data, const string& s) {
    size_t k=s.find(':');
    if (k==string::npos) throw Error("E_OPTION",usage);
    double lo=data.quantity(s.substr(0,k),mi::time_dim,"delay lower endpoint");
    double hi=data.quantity(s.substr(k+1),mi::time_dim,"delay upper endpoint");
    if (lo<0 || lo>hi) throw Error("E_OPTION","Delay window needs 0 <= lo <= hi.");
    return {lo,hi};
}

int run(int argc,char** argv) {
    auto start=std::chrono::steady_clock::now();
    arithmetic();
    if (argc<2) throw Error("E_OPTION",usage);
    CliInput input;
    std::optional<string> observation;
    vector<std::pair<string,string>> options;
    for (int i=1;i<argc;++i) {
        if (std::string_view(argv[i]) == "--json" || input.option(argc,argv,i)) continue;
        string key=argv[i];
        if (!key.starts_with("--")) input.argument(key);
        else if (++i==argc) throw Error("E_OPTION",usage);
        else if (key=="--observe" && !observation) observation=argv[i];
        else options.emplace_back(key,argv[i]);
    }
    input.load_modules();
    BoundCase data(input);
    data.select_one("skew",observation);
    data.prepare_models();
    const auto& c=data.circuit();
    double gap=1e-5, limit=0;
    bool test=false, use_gap=false, all=false;
    input::Map<Delay> shifts;
    Delay defaults;
    int group=0;
    for (const auto& [key,val] : options) {
        if (key=="--gap" && !use_gap) {
            gap=data.quantity(val,mi::voltage_dim,"--gap");
            use_gap=true;
            if (!(gap>0)) throw Error("E_OPTION","--gap requires positive volts.");
        } else if (key=="--limit" && !test) {
            limit=data.quantity(val,mi::voltage_dim,"--limit");
            test=true;
        } else if (key=="--all" && !all) {
            defaults=window(data,val);
            all=true;
        } else if (key=="--delay" && val.find('=')!=string::npos) {
            size_t k=val.find('=');
            Delay shift=window(data,val.substr(k+1));
            string names=val.substr(0,k);
            if (names.find(',')!=string::npos) shift.group=++group;
            for (size_t begin=0;;) {
                size_t end=names.find(',',begin);
                auto name=names.substr(begin,end-begin);
                if (name.empty()) throw Error("E_OPTION",usage);
                if (!shifts.emplace(c.devices[data.device(name)].name,shift).second)
                    throw Error("E_OPTION","Duplicate delay for "+name);
                if (end==string::npos) break;
                begin=end+1;
            }
        } else throw Error("E_OPTION",usage);
    }

    if (all)
        for (auto& d : c.devices) if (d.source.wave==Wave::PWL)
            shifts.try_emplace(d.name,defaults);
    Network net(c,std::move(shifts));
    auto& q=c.queries[0];
    Impulse impulse(net,q.to>0?q.to:c.opt.stop);
    Search search(net,impulse,q,gap);
    bool positive=q.metric==Metric::Max;
    double lower=positive ? low(search.best.lo) : low(-search.upper);
    double upper=positive ? high(search.upper) : high(-search.best.lo);
    if (up(R(upper)-lower)>gap)
        throw Error("E_RANGE","Output precision cannot resolve --gap. Use a wider gap.");
    bool safe=positive ? upper<=limit : lower>=limit;
    bool broken=positive ? lower>limit : upper<limit;
    string decision=!test ? "range" : safe ? "pass" : broken ? "fail" : "unresolved";
    std::ostringstream out;
    out << std::setprecision(17) << "{\"status\":\"ok\",\"unit\":\"V\",\"decision\":"
        << quote(decision) << ",\"measurement\":" << quote(q.name)
        << ",\"lower\":" << lower << ",\"upper\":" << upper
        << ",\"witness\":{\"time\":" << search.time
        << ",\"lower\":" << low(positive?search.best.lo:-search.best.hi)
        << ",\"upper\":" << high(positive?search.best.hi:-search.best.lo)
        << ",\"delays\":{";
    bool first=true;
    for (size_t i=0;i<search.functions.size();++i) {
        for (auto& line : search.functions[i].curves) {
            auto& d=line.driver;
            out << (first?"":",") << quote(d.name) << ':' << search.witness[i];
            first=false;
            for (auto& name : d.copies) out << ',' << quote(name) << ':' << search.witness[i];
        }
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    out << "}},\"stats\":{\"method\":\"adjoint-skew\",\"states\":" << net.h.size()
        << ",\"drivers\":" << net.count << ",\"responses\":" << search.functions.size()
        << ",\"slabs\":" << impulse.slabs.size()
        << ",\"boxes\":" << search.boxes << ",\"seconds\":" << seconds << "}}\n";
    if (!(std::cout << out.str()).flush()) return 3;
    return !test || safe ? 0 : broken ? 1 : 2;
}
} // namespace
} // namespace mirch::skew

namespace mirch {
int skew_cli(int argc,char** argv) {
    if (argc == 2 && help::option(argv[1])) { std::cout << skew::usage << '\n'; return 0; }
    try {
        return skew::run(argc,argv);
    } catch (const std::exception& e) {
        auto typed=dynamic_cast<const Error*>(&e);
        string code=typed?typed->code:"E_SKEW";
        std::cerr << code << ' ' << e.what() << '\n';
        std::cout << "{\"status\":\"error\",\"error\":{\"code\":" << skew::quote(code)
                  << ",\"message\":" << skew::quote(e.what()) << "}}\n";
        return 3;
    }
}
} // namespace mirch
