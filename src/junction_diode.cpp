#include "junction_diode.hpp"
#include "diode.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {

enum Field {
    Is, N, Eg, Xti, Tnom, Cjo, Vj, M, Fc, Tt, Rs, Bv, Ibv, Nbv,
    Trs, Trs2, Ttt1, Ttt2, Tcv, Temp
};

template<class T>
struct Junction {
    DiodeData<T> forward;
    T phi0, phi, cap, series, transit, breakdown;
};

// Level 1 silicon junction-potential correction. Keep this inside the
// staged graph so dQ/d(TNOM), dQ/d(VJ) and dQ/dM include the correction.
template<class T, class Read>
Junction<T> adjust(Read p, T temp) {
    T nominal = p(Tnom) + 273.15;
    auto offset = [](T t) {
        T ratio = t / 300.15;
        T log_ratio;
        if constexpr (std::is_same_v<T,double>) log_ratio = std::log(ratio);
        else log_ratio = ir_log(ratio);
        return 1.16 - 7.02e-4*t*t/(t+1108.) - 1.1150877*ratio
               - (3.*1.380649e-23/1.602176634e-19)*t*log_ratio;
    };
    T phi0 = (p(Vj)-offset(nominal)) * (300.15/nominal);
    T phi = p(Vj) + (temp-nominal)*phi0/300.15 + (offset(temp)-offset(nominal));
    auto factor = [&](T t, T voltage) {
        return 1. + p(M)*(4e-4*(t-300.15) - (voltage-phi0)/phi0);
    };
    T cap = p(Cjo)*(factor(temp,phi)/factor(nominal,p(Vj)));
    T dt = temp-nominal;
    return {diode_data(p(Is),p(N),p(Eg),p(Xti),p(Tnom),temp),
            phi0, phi, cap, p(Rs)*(1.+dt*(p(Trs)+dt*p(Trs2))),
            p(Tt)*(1.+dt*(p(Ttt1)+dt*p(Ttt2))), p(Bv)-p(Tcv)*dt};
}

Junction<double> adjusted(const Vec& params, double temp) {
    return adjust([&](Field key) { return params[key]; },temp);
}

// Same opposing exponential in the staged law and scalar noise evaluation.
// Normalize at -BV and subtract the zero-bias value without cancellation.
template<class T>
T breakdown_current(T reverse, T bv, T a, T ibv, DiodeData<T> forward) {
    auto expm1 = [](T x) {
        if constexpr (std::is_same_v<T,double>) return std::expm1(x);
        else return ir_expm1(x);
    };
    T gain = (ibv+forward.is*expm1(-bv/forward.scale))/(-expm1(-bv/a));
    if constexpr (std::is_same_v<T,double>) {
        return gain*(reverse > a ? std::exp((reverse-bv)/a)-std::exp(-bv/a)
                                 : std::exp(-bv/a)*expm1(reverse/a));
    } else {
        return gain*ir_select(reverse > a, ir_exp((reverse-bv)/a)-ir_exp(-bv/a),
                              ir_exp(-bv/a)*expm1(ir_min(reverse/a,1.)));
    }
}

// Integrate CJO*(1-v/phi)^(-M) up to FC*phi. Above the join,
// continue C with its tangent, keeping Q, C and dC/dv continuous.
// The work integral needs this same law between accepted endpoints.
template<class T>
T stored_charge(const Junction<T>& j, T v, T fc, T grade, T current) {
    auto log1p = [](T x) {
        if constexpr (std::is_same_v<T,double>) return std::log1p(x);
        else return ir_log1p(x);
    };
    auto expm1 = [](T x) {
        if constexpr (std::is_same_v<T,double>) return std::expm1(x);
        else return ir_expm1(x);
    };
    auto exp = [](T x) {
        if constexpr (std::is_same_v<T,double>) return std::exp(x);
        else return ir_exp(x);
    };
    T u;
    if constexpr (std::is_same_v<T,double>) u = std::min(v,fc*j.phi);
    else u = ir_min(v,fc*j.phi);
    T dv = v-u;
    T q = -j.phi*expm1((1.-grade)*log1p(-u/j.phi))/(1.-grade);
    q = q + dv*exp(-grade*log1p(-fc))*(1.+.5*grade*dv/(j.phi*(1.-fc)));
    return j.cap*q+j.transit*current;
}

PhysicsModel make_junction_diode() {
    PhysicsModel m;
    m.id = "junction_diode";
    m.ports = {{"p"}, {"n"}, {"vj",true}, {"i",false,true}};
    m.params = {
        {"is", Stage::Model, 1e-14, true}, {"n", Stage::Model, 1, true},
        {"eg", Stage::Model, 1.11, false, true}, {"xti", Stage::Model, 3},
        {"tnom", Stage::Model, 27}, {"cjo", Stage::Model, 0, false, true},
        {"vj", Stage::Model, 1, true}, {"m", Stage::Model, .5, false, true},
        {"fc", Stage::Model, .5, false, true}, {"tt", Stage::Model, 0, false, true},
        {"rs", Stage::Model, 0, false, true}, {"bv", Stage::Model, 0, false, true},
        {"ibv", Stage::Model, .001, true}, {"nbv", Stage::Model, 0, false, true},
        {"trs", Stage::Model}, {"trs2", Stage::Model}, {"ttt1", Stage::Model},
        {"ttt2", Stage::Model}, {"tcv", Stage::Model}
    };
    m.finalize();
    m.build = [](PhysicsBuilder& b) {
        auto p = [&](Field key) { return b.param(key); };
        auto j = adjust(p,b.temp_k());
        auto [sat,scale] = j.forward;
        Expr v = b.var(2), i = b.var(3);
        Expr z = v/scale;
        Expr forward = ir_select(z < 700., sat*ir_expm1(ir_min(z,700.)),
                                 ir_exp(ir_max(z,0.)+ir_log(sat))-sat);

        Expr enabled = p(Bv) > 0.;
        Expr bv = ir_select(enabled,j.breakdown,1.);
        Expr reverse = ir_select(enabled,-v,0.);
        Expr a = ir_select(p(Nbv)>0.,p(Nbv)*b.vt(),scale);
        Expr opposing = breakdown_current(reverse,bv,a,p(Ibv),j.forward);
        Expr current = forward - ir_select(enabled,opposing,0.);

        Expr q = stored_charge(j,v,p(Fc),p(M),current);

        // Keep Vj as a local *difference*, independent of common mode.
        // External KCL sees exactly +i and -i, even for a tiny or zero RS.
        // The local KCL includes all displacement current in that same i.
        b.add_branch_F(0,1,i);
        b.add_F(3,(b.var(0)-b.var(1))-v-j.series*i);
        b.add_F(2,current-i);
        b.add_Q(2,q);
    };
    m.damping = [](const Vec& p, vector<DampingHint>& hints) {
        hints.push_back({DampingHint::Kind::Junction,2,-1,.1*p[N],.45*p[N]});
        if (p[Bv]) {
            double n = p[Nbv] ? p[Nbv] : p[N];
            double bv = p[Bv]-p[Tcv]*(p[Temp]-273.15-p[Tnom]);
            hints.push_back({DampingHint::Kind::Junction,-1,2,.1*n,bv});
        }
    };
    return m;
}

} // namespace

const PhysicsModel& junction_diode_model() {
    static const PhysicsModel model = make_junction_diode();
    return model;
}

void bind_junction(Model& model, const vector<std::pair<string,double>>& fields) {
    if (fields.empty()) return;
    const auto& law = junction_diode_model();
    auto data = std::make_shared<PhysicsDeviceData>();
    data->model = &law;
    data->model_name = model.name;
    const auto& base = model.diode();
    auto& p = data->params;
    p = {base.is,base.n,base.eg,base.xti,base.tnom};
    while (p.size() < law.params.size()) p.push_back(law.params[p.size()].default_value);
    for (const auto& [name,x] : fields) {
        int key = law.find_param(name);
        if (key < Cjo || key >= Temp)
            throw Error("E_FIELD", "unsupported diode parameter " + name);
        const auto& desc = law.params[key];
        if (!std::isfinite(x) || ((desc.positive || key == Bv || key == Nbv) && x <= 0) ||
            (desc.nonnegative && x < 0) || ((key == Fc || key == M) && x > .95))
            throw Error("E_RANGE", "invalid diode " + name + (key == Fc || key == M ? " (expected 0 to .95)" : ""));
        p[key] = x;
    }
    for (const auto& [name,x] : fields)
        if (!p[Bv] && (name == "ibv" || name == "nbv" || name == "tcv"))
            throw Error("E_MODEL", "diode " + name + " requires bv");
    for (int key = 0; key < Temp; ++key) {
        if (!p[Bv] && (key == Bv || key == Ibv || key == Tcv)) continue;
        if (key == Nbv && !p[Nbv]) continue;
        data->exposed_params.emplace_back(law.params[key].name,key);
    }
    model.physics_model = std::move(data);
}

bool valid_junction(const Vec& p, double temp) {
    auto j = adjusted(p,temp);
    auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    auto scaled = [&](double x, double origin) { return origin ? positive(x) : x == 0; };
    return valid_diode(j.forward) && p[M] <= .95 && p[Fc] <= .95 &&
           positive(j.phi0) && positive(j.phi) && scaled(j.cap,p[Cjo]) &&
           scaled(j.series,p[Rs]) && scaled(j.transit,p[Tt]) &&
           (!p[Bv] || (positive(j.breakdown) &&
            p[Ibv] > -j.forward.is*std::expm1(-j.breakdown/j.forward.scale)));
}

void validate_junction(const Device& d, const Vec& p, double temp) {
    if (!valid_junction(p,temp))
        throw Error("E_RANGE", d.origin + " " + d.name +
                    " invalid temperature-adjusted diode parameters. Check IS, VJ, CJO, RS, TT and BV. "
                    "IBV must exceed leakage at -BV.");
}

DiodeData<double> junction_forward(const Device& d, double temp) {
    return adjusted(d.physics->params,temp).forward;
}

double junction_transit(const Device& d, double temp) {
    return adjusted(d.physics->params,temp).transit;
}

double junction_resistance(const Device& d, double temp) {
    return adjusted(d.physics->params,temp).series;
}

bool junction_breakdown(const Device& d) {
    return d.physics->params[Bv] != 0;
}

double junction_breakdown_current(const Device& d, double temp, double v) {
    const auto& p = d.physics->params;
    auto j = adjusted(p,temp);
    double a = p[Nbv] > 0 ? diode_scale(p[Nbv],temp) : j.forward.scale;
    return breakdown_current(-v,j.breakdown,a,p[Ibv],j.forward);
}

double junction_charge(const Device& d, double temp, double v) {
    const auto& p = d.physics->params;
    auto j = adjusted(p,temp);
    double current = 0;
    if (j.transit) {
        current = diode_current(j.forward.is,v/j.forward.scale);
        if (p[Bv]) {
            double a = p[Nbv] > 0 ? diode_scale(p[Nbv],temp) : j.forward.scale;
            current -= breakdown_current(-v,j.breakdown,a,p[Ibv],j.forward);
        }
    }
    return stored_charge(j,v,p[Fc],p[M],current);
}

bool junction_storage(const Device& d) {
    const auto& p = d.physics->params;
    return p[Tt] || p[Cjo];
}

bool junction_depletion(const Device& d) {
    return d.physics->params[Cjo] > 0;
}

} // namespace mirch
