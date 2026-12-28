#include "stamp.hpp"
#include "error.hpp"
#include "noise.hpp"
#include "ac_ports.hpp"

#include <cmath>
#include <iostream>
#include <numbers>

using namespace mirch;
namespace {
using Z = std::complex<double>;
constexpr double k = 1.380649e-23, T = 300.15;

void require(bool ok, const string& message) {
    if (!ok) throw std::runtime_error(message);
}
void close(Z actual, Z expected, const string& name) {
    if (std::abs(actual-expected) <= 3e-11*std::abs(expected)) return;
    std::cerr << name << " actual " << actual << " expected " << expected << '\n';
    throw std::runtime_error("noise disagreement");
}

template<class F>
void error(F run, const string& code) {
    try { run(); }
    catch (const Error& e) {
        if (e.code==code) return;
        throw;
    }
    throw std::runtime_error("missing " + code);
}

// Compare every adjoint injection to a direct forward solve. A controlled
// source and quadrature input expose both a forward/transpose mixup and
// conjugating the imaginary part.
void transpose() {
    Circuit c=parse("bench/noise/tia.cir");
    auto& i=c.devices[0];
    auto& e=c.devices[1];
    int sum=i.pin[1], out=e.pin[0];
    NoiseRequest req;
    req.input=i.name;
    req.contributors=true;
    req.hz={3e3,1e5,2e6};
    const Z j(0,1);
    auto weight = [j](double hz) { return j*(hz/1e5); };
    req.injections.push_back({"coherent",{{-1,sum},{out,sum,1.,weight}},[](double f){return 3e-19/f;}});
    req.observations=c.queries;
    Query branch;
    branch.name="drive";
    branch.current=true;
    branch.index=e.branch;
    req.observations.push_back(branch);
    auto diff=c.queries[0];
    diff.name="difference";
    diff.negative=sum;
    req.observations.push_back(diff);
    req.cross={{req.observations[0].name,"drive"},{req.observations[0].name,"difference"}};
    Stats stats;
    auto r=noise_sweep(c,req,stats);
    require(r.stability.status=="stable" && r.stability.finite_modes==1,
            "controlled source leaves one finite mode");
    require(stats.factors==6,"one factorization per direction and frequency");
    require(r.input_unit=="A" && r.traces[1].unit=="A","branch and input units");
    System s;
    stamp(c,Vec(c.size()),0,s);
    for (size_t f=0;f<req.hz.size();++f) {
        Entries m;
        double w=2*std::numbers::pi*req.hz[f];
        append_ac_matrix(s,w,m);
        auto direct=[&](int n,int p) {
            Vec x(c.size()*2);
            if (n>=0) x[2*n]=1;
            if (p>=0) x[2*p]=-1;
            Linear{}.solve(m,x,stats);
            return x;
        };
        auto a=direct(sum,-1), b=direct(sum,out);
        vector<Z> feedback, coherent;
        for (size_t kq=0;kq<req.observations.size();++kq) {
            const auto& q=req.observations[kq];
            auto read=[&](const Vec& x){
                Z value{x[2*q.index],x[2*q.index+1]};
                if (q.negative>=0) value-=Z{x[2*q.negative],x[2*q.negative+1]};
                return value;
            };
            const auto& point=r.traces[kq].points[f];
            close(point.gain,read(a),"complex gain");
            auto psd=4*k*T/1e5*std::norm(read(b));
            close(point.source_psd[0],psd,"feedback resistor");
            auto custom=3e-19/req.hz[f]*std::norm(read(a)+weight(req.hz[f])*read(b));
            close(point.source_psd[1],custom,"coherent injections");
            close(point.output_psd,psd+custom,"sum independent powers");
            feedback.push_back(read(b));
            coherent.push_back(read(a)+weight(req.hz[f])*read(b));
        }
        const double thermal=4*k*T/1e5, extra=3e-19/req.hz[f];
        for (size_t i=1;i<3;++i)
            close(r.cross[i-1].psd[f],thermal*feedback[0]*std::conj(feedback[i])+
                  extra*coherent[0]*std::conj(coherent[i]),"cross phase and coherent injection");
        require(r.cross[0].difference_psd.empty(),"cannot subtract voltage and current");
        close(r.cross[1].difference_psd[f],
              thermal*std::norm(feedback[0]-feedback[2])+extra*std::norm(coherent[0]-coherent[2]),
              "unsquared subtraction");
        const auto& point=r.traces[0].points[f];
        close(point.gain,-1e5/100001.*1e5/(1.+j*w*1e-5),"TIA transfer");
    }
}

void provider() {
    Circuit c=parse("tests/noise/diode.cir");
    NoiseRequest req;
    req.input="Vbias";
    Stats stats;
    auto run=[&](){return noise_sweep(c,req,stats);};
    auto native=run();
    double q=1.602176634e-19;
    close(native.traces[0].points[0].output_psd,2*q*1e-14*(std::exp(.2*q/(k*T))+1),"shot");
    int calls=0;
    req.hz={1,10};
    req.model=[&](const Device& d,const Vec& bias) {
        require(d.kind==Kind::D,"unexpected provider");
        ++calls;
        close(bias[d.pin[0]],0.2,"actual operating point");
        // A synthetic constant test spectrum. No claim of diode shot accuracy.
        return vector<CurrentNoise>{{"test",{{d.pin[0],d.pin[1]}},[](double){return 1e-24;}}};
    };
    auto r=run();
    require(calls==1,"bias must be prepared once");
    require(r.stability.status=="stable" && r.stability.finite_modes==0,
            "voltage-driven diode has no free storage");
    auto direct=equilibrium_stability(c);
    require(direct.status==r.stability.status && direct.finite_modes==r.stability.finite_modes,
            "standalone check agrees with the noise Jacobian");
    close(*r.traces[0].output_rms,3e-12,"branch current band");
    req.model=[](const Device&,const Vec&){return vector<CurrentNoise>{};};
    error(run,"E_NOISE_MODEL");
}

void checks() {
    Circuit c=parse("bench/noise/divider.cir");
    NoiseRequest req;
    req.input="v1";
    req.hz={1,1e3,1e5};
    req.contributors=true;
    Stats stats;
    auto run=[&](){return noise_sweep(c,req,stats);};
    auto r=run();
    require(stats.solves==2,"frequency-independent sweep repeated a solve");
    auto trace=r.traces.front();
    close(*trace.output_rms,std::sqrt(4*k*T*5000*99999),"divider band");
    close(*trace.input_rms,2 * *trace.output_rms,"input referral");
    close(trace.points[1].source_psd[0],2*k*T*5000,"divider source");
    req.mute_resistors={"r2"};
    req.resistor_kelvin=2*T;
    close(*run().traces[0].output_rms,*trace.output_rms,"temperature and mute");
    req.mute_resistors={"missing"};
    error(run,"E_NOISE");
    req.mute_resistors.clear();
    req.resistor_kelvin.reset();
    req.injections={{"bad",{{0,1}},[](double){return -1.;}}};
    error(run,"E_NOISE_SOURCE");
    req.injections[0].psd=[](double){return 1.;};
    req.injections[0].branches[0].weight_hz=[](double){return Z(infinity);};
    error(run,"E_NOISE_SOURCE");
    req.injections.clear();
    req.hz={1,1};
    error(run,"E_NOISE_FREQ");
    req.hz.clear();
    c.has_parallel=true;
    error(run,"E_NOISE_UNSUPPORTED");
    c.has_parallel=false;
    c.devices[0].kind=Kind::T;
    error(run,"E_NOISE_UNSUPPORTED");
}
} // namespace

int main() try {
    checks();
    transpose();
    provider();
} catch (const std::exception& e) {
    std::cerr << "noise: " << e.what() << ". Replay out/check-noise\n";
    return 1;
}
