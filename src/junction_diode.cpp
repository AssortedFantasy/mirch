#include "junction_diode.hpp"
#include "diode.hpp"

#include <algorithm>
#include <cmath>

namespace mirch {
namespace {

enum Field {
    Is, N, Eg, Xti, Tnom, Cjo, Vj, M, Fc, Tt, Rs, Bv, Ibv, Nbv,
    Trs, Trs2, Ttt1, Ttt2, Tcv, BaseEnd,
    Jsw = BaseEnd, Ns, Cjsw, Php, Mjsw, Fcs, Tlev, Tlevc, Cta, Ctp, Tpb, Tphp,
    Ikf, Ikr, Ikp, Jtun, Jtunsw, Ntun, Xtitun, Keg, Xw, Density, Tm1, Tm2, Gap1, Gap2, Isr, Nr,
    Xom, Xoi, Xm, Xp, Lm, Wm, Lp, Wp, Area, Pj, Mult, Dtemp, FixedC, W, L, LayoutEnd
};

template<class T>
struct Junction {
    DiodeData<T> forward;
    T phi0, phi, cap, series, transit, breakdown;
};

template<class T>
T choose(auto test, T a, T b) {
    if constexpr (std::is_same_v<T,double>) return test ? a : b;
    else return ir_select(test,a,b);
}

// For TLEV=2, E(T)=EG-GAP1*T^2/(T+GAP2). Factor
// E(T0)/T0-E(T)/T as A*(1/T0-1/T) to preserve tiny changes near TNOM.
// diode_data already uses the stable temperature difference.
template<class Read, class T>
T activation(Read p, T temp) {
    T nominal = p(Tnom)+273.15;
    T addition = p(Gap1)*(p(Gap2)/(temp+p(Gap2)))*temp*(nominal/(nominal+p(Gap2)));
    return choose(p(Tlev)>1.,p(Eg)+addition,p(Eg));
}

// Level 1 silicon junction-potential correction. Keep this inside the
// staged graph so dQ/d(TNOM), dQ/d(VJ) and dQ/dM include the correction.
template<bool process = false, class T, class Read>
Junction<T> adjust(Read p, T temp) {
    T nominal = p(Tnom) + 273.15;
    auto offset = [&](T t) {
        T ratio = t / 300.15;
        T log_ratio;
        if constexpr (std::is_same_v<T,double>) log_ratio = std::log(ratio);
        else log_ratio = ir_log(ratio);
        T gap = 1.16 - 7.02e-4*t*t/(t+1108.);
        if constexpr (process)
            gap = choose(p(Tlev)>1.,p(Eg)-p(Gap1)*t*(t/(t+p(Gap2))),gap);
        return gap - 1.1150877*ratio
               - (3.*1.380649e-23/1.602176634e-19)*t*log_ratio;
    };
    T phi0 = (p(Vj)-offset(nominal)) * (300.15/nominal);
    T phi = p(Vj) + (temp-nominal)*phi0/300.15 + (offset(temp)-offset(nominal));
    auto factor = [&](T t, T voltage) {
        return 1. + p(M)*(4e-4*(t-300.15) - (voltage-phi0)/phi0);
    };
    T cap = p(Cjo)*(factor(temp,phi)/factor(nominal,p(Vj)));
    T dt = temp-nominal;
    T eg = p(Eg);
    if constexpr (process) eg = activation(p,temp);
    return {diode_data(p(Is),p(N),eg,p(Xti),p(Tnom),temp),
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

// A process junction has two distinct depletion integrals. Keep all
// geometry and temperature scaling in the IR, including sensitivity paths.
// Scalar evaluation below shares this law with charge accounting and noise.
template<class T>
struct Layout {
    Junction<T> bottom, edge;
    T temp, area, perimeter, ibv, shift, tunnel_shift, overlap, grade;
};

template<class Read, class T>
Layout<T> layout(Read p, T ambient) {
    T temp = choose(p(FixedC)>-273.15,p(FixedC)+273.15,ambient+p(Dtemp));
    T one = 1. + p(Tlev)*0.;
    T w = p(W)+p(Xw), l = p(L)+p(Xw);
    T area = choose(p(W)>0.,w*l,p(Area))*p(Mult);
    T perimeter = choose(p(W)>0.,2.*(w+l),p(Pj))*p(Mult);
    T dt = temp - 300.15; // TLEVC=1 uses the SPICE reference, not TNOM.
    T delta = temp-(p(Tnom)+273.15);
    T grade = p(M)*(1.+delta*(p(Tm1)+delta*p(Tm2)));
    auto bottom = adjust<true>([&](Field i) { return i==M ? grade : p(i); },temp);
    auto edge = adjust<true>([&](Field i) {
        switch (i) {
        case Vj: return p(Php);
        case Cjo: return p(Cjsw);
        case M: return p(Mjsw);
        case N: return choose(p(Ns)>0.,p(Ns),one);
        case Is: return one;
        default: return p(i);
        }
    },temp);
    auto junction = [&](Junction<T>& j, T c, T phi, T tc, T tp, T size) {
        j.cap = size*choose(p(Tlevc)>0.,c*(1.+tc*dt),j.cap);
        j.phi = choose(p(Tlevc)>0.,phi-tp*dt,j.phi);
        j.phi0 = choose(p(Tlevc)>0.,phi,j.phi0);
    };
    junction(bottom,p(Cjo),p(Vj),p(Cta),p(Tpb),area);
    junction(edge,p(Cjsw),p(Php),p(Ctp),p(Tphp),perimeter);
    bottom.forward.is = bottom.forward.is*area;
    edge.forward.is = edge.forward.is*p(Jsw);
    // Without an explicit NS, sidewall leakage uses its own temperature
    // scale (NS=1) and the bottom junction's voltage characteristic.
    edge.forward.scale = choose(p(Ns)>0.,edge.forward.scale,bottom.forward.scale);
    bottom.series = bottom.series/area;
    bottom.breakdown = choose(p(Tlev)>0.,
        p(Bv)*(1.-p(Tcv)*(temp-273.15-p(Tnom))),bottom.breakdown);
    T ibv = p(Ibv)*choose(p(Density)>0.,area,p(Mult));
    T gap = activation(p,temp);
    T shift = diode_shift(one,gap,p(Xti),p(Tnom),temp);
    T tunnel_shift = diode_shift(p(Ntun),gap*p(Keg),p(Xtitun),p(Tnom),temp);
    // Oxide thicknesses use the card's Angstrom convention. Dimensions
    // and mask offsets use metres. Each plate exists only as a W,L pair.
    auto plate = [&](T length, T width, T offset, T thickness) {
        return choose(length>0.,(length+offset)*(width+offset)/thickness,length);
    };
    constexpr double epsilon_oxide = 3.9*8.8541878128e-12;
    T overlap = (epsilon_oxide*1e10)*p(Mult)*
        (plate(p(Lm),p(Wm),p(Xm),p(Xom)) + plate(p(Lp),p(Wp),p(Xp),p(Xoi)));
    return {bottom,edge,temp,area,perimeter,ibv,shift,tunnel_shift,overlap,grade};
}

Layout<double> layout_at(const Vec& params, double ambient) {
    return layout([&](Field i){ return params[i]; },ambient);
}

// nominal * exp(shift) * expm1(z). At low temperature exp(shift)
// can lose almost every bit before exp(z) restores a measurable current.
// Combine exponents first. Use expm1 only on the nonpositive argument.
// Four bounded factors span even the ratio DBL_MAX / denorm_min.
// Multiplying from the nominal value keeps the zero-density lane exactly
// zero without erasing its one-sided derivative or taking log(0).
template<class T>
T emission(T nominal, T shift, T z) {
    if constexpr (std::is_same_v<T,double>) {
        if (!nominal) return 0.;
        double factor = std::exp(std::min(700.,.25*(shift+std::max(z,0.))));
        return nominal*factor*factor*factor*factor*(z>0. ? -std::expm1(-z) : std::expm1(z));
    } else {
        auto factor = ir_exp(ir_min(.25*(shift+ir_select(z>0.,z,0.)),700.));
        auto sign = ir_select(z>0.,-1.,1.);
        return nominal*factor*factor*factor*factor*sign*ir_expm1(sign*z);
    }
}

template<class T>
T knee(T current, T limit) {
    if constexpr (std::is_same_v<T,double>)
        return limit>0. && current>0. ? current/(1.+std::sqrt(current/limit)) : current;
    else {
        auto ratio = current/ir_select(limit>0.,limit,1.);
        auto correction = ir_sqrt(ir_select(ratio>0.,ratio,1.));
        return ir_select(limit>0.,ir_select(current>0.,current/(1.+correction),current),current);
    }
}

// SPICE's fitted depletion-region generation/recombination term. The
// reverse plateau begins at -3*N*VT, even when NR differs from N.
// Differentiate the complete voltage-dependent factor in the same graph
// as DC. Its slope contributes to both conductance and diffusion charge.
template<class Read, class T>
T recombination(Read p, const Layout<T>& g, T v) {
    if constexpr (std::is_same_v<T,double>) if (!p(Isr)) return 0.;
    T floor = -3.*g.bottom.forward.scale;
    // A hard max makes TT*dI/dt jump on a perfectly smooth ramp.
    // Integrate the cubic smoothstep over a narrow band around the
    // fitted reverse join. The C2 patch changes u by at most 3*w/16.
    T w = 1e-6*g.bottom.forward.scale;
    T t = ((v-floor)/w+1.)*.5;
    T u;
    if constexpr (std::is_same_v<T,double>) {
        u = t>=1 ? v : t<=0 ? floor : floor+w*t*t*t*(2.-t);
    } else {
        auto q = ir_clamp(t,0.,1.);
        u = ir_select(t>=1.,v,floor+w*q*q*q*(2.-q));
    }
    T x = 1.-u/g.bottom.phi;
    T h = x*x+.005;
    T factor;
    if constexpr (std::is_same_v<T,double>) factor = std::pow(h,.5*g.grade);
    else factor = ir_exp(.5*g.grade*ir_log(h));
    return emission(p(Isr)*g.area,g.shift/p(Nr),u/diode_scale(p(Nr),g.temp))*factor;
}

template<class Read, class T>
T conduction(Read p, const Layout<T>& g, T v) {
    auto f = g.bottom.forward, sw = g.edge.forward;
    T i = emission(p(Is)*g.area,g.shift/p(N),v/f.scale) + recombination(p,g,v);
    // Apply IKP to a current density before multiplying by PJ. Dividing
    // a zero current by a zero knee would lose the slope at PJ=0.
    T side = emission(p(Jsw),g.shift/choose(p(Ns)>0.,p(Ns),1.+p(Ns)*0.),v/sw.scale);
    T z = -v/diode_scale(p(Ntun),g.temp);
    i = i - emission(p(Jtun)*g.area,g.tunnel_shift,z);
    side = side - emission(p(Jtunsw),g.tunnel_shift,z);
    T a = choose(p(Nbv)>0.,diode_scale(p(Nbv),g.temp),f.scale);
    T bv = choose(p(Bv)>0.,g.bottom.breakdown,1.+p(Bv)*0.);
    T reverse = choose(p(Bv)>0.,-v,v*0.);
    // The density law describes a parallel breakdown mechanism. IBV is
    // its current at -BV. Hot leakage can itself exceed the specified IBV.
    // Preserve the original level 1 normalized bottom law even when
    // a single instance acquires geometry or a temperature override.
    f.is = f.is*(1.-p(Density));
    T avalanche = breakdown_current(reverse,bv,a,g.ibv,f);
    i = i - avalanche;
    i = knee(i,p(Ikf)*g.area);
    i = -knee(-i,p(Ikr)*g.area);
    return i + knee(side,p(Ikp))*g.perimeter;
}

template<class Read, class T>
T charge(Read p, const Layout<T>& g, T v, T i) {
    return stored_charge(g.bottom,v,p(Fc),g.grade,i)
         + stored_charge(g.edge,v,p(Fcs),p(Mjsw),i*0.) + g.overlap*v;
}

PhysicsModel make_junction_diode(bool geometry = false) {
    PhysicsModel m;
    m.id = geometry ? "layout_diode" : "junction_diode";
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
    if (geometry) m.params.insert(m.params.end(),{
        {"jsw",Stage::Model,0,false,true}, {"ns",Stage::Model,0,false,true},
        {"cjsw",Stage::Model,0,false,true}, {"php",Stage::Model,1,true},
        {"mjsw",Stage::Model,.33,false,true}, {"fcs",Stage::Model,.5,false,true},
        {"tlev",Stage::Model,0,false,true,false}, {"tlevc",Stage::Model,0,false,true,false},
        {"cta"}, {"ctp"}, {"tpb"}, {"tphp"},
        {"ikf",Stage::Model,0,false,true}, {"ikr",Stage::Model,0,false,true},
        {"ikp",Stage::Model,0,false,true}, {"jtun",Stage::Model,0,false,true},
        {"jtunsw",Stage::Model,0,false,true}, {"ntun",Stage::Model,30,true},
        {"xtitun",Stage::Model,3}, {"keg",Stage::Model,1,false,true},
        {"xw"}, {"__density",Stage::Model,0,false,true,false},
        {"tm1"}, {"tm2"}, {"gap1",Stage::Model,7.02e-4,false,true},
        {"gap2",Stage::Model,1108.,false,true},
        {"isr",Stage::Model,0,false,true}, {"nr",Stage::Model,2,true},
        {"xom",Stage::Model,1e4,true}, {"xoi",Stage::Model,1e4,true},
        {"xm"}, {"xp"}, {"lm",Stage::Instance,0,false,true}, {"wm",Stage::Instance,0,false,true},
        {"lp",Stage::Instance,0,false,true}, {"wp",Stage::Instance,0,false,true},
        {"area",Stage::Instance,1,true}, {"pj",Stage::Instance,0,false,true},
        {"mult",Stage::Instance,1,true}, {"dtemp",Stage::Instance},
        {"__fixed_c",Stage::Instance,-273.15},
        {"w",Stage::Instance,0,false,true}, {"l",Stage::Instance,0,false,true}
    });
    m.finalize();
    m.build = [geometry](PhysicsBuilder& b) {
        if (geometry) {
            auto p = [&](Field key) { return b.param(key); };
            auto g = layout(p,b.temp_k());
            Expr v = b.var(2), i = b.var(3);
            Expr current = conduction(p,g,v);
            b.add_branch_F(0,1,i);
            b.add_F(3,(b.var(0)-b.var(1))-v-g.bottom.series*i);
            b.add_F(2,current-i);
            b.add_Q(2,charge(p,g,v,current));
            return;
        }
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
    m.damping = [geometry](const Vec& p, vector<DampingHint>& hints) {
        hints.push_back({DampingHint::Kind::Junction,2,-1,.1*p[N],.45*p[N]});
        if (p[Bv]) {
            double n = p[Nbv] ? p[Nbv] : p[N];
            double bv = geometry ? layout_at(p,p.back()).bottom.breakdown :
                                   p[Bv]-p[Tcv]*(p.back()-273.15-p[Tnom]);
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

const PhysicsModel& layout_diode_model() {
    static const PhysicsModel model = make_junction_diode(true);
    return model;
}

void bind_junction(Model& model, const vector<std::pair<string,double>>& fields) {
    if (fields.empty() && model.level == 1) return;
    bool geometry = model.level == 3;
    for (const auto& field : fields)
        geometry |= layout_diode_model().find_param(field.first) >= BaseEnd;
    const auto& law = geometry ? layout_diode_model() : junction_diode_model();
    auto data = std::make_shared<PhysicsDeviceData>();
    data->model = &law;
    data->model_name = model.name;
    const auto& base = model.diode();
    auto& p = data->params;
    p = {base.is,base.n,base.eg,base.xti,base.tnom};
    while (p.size() < law.params.size()) p.push_back(law.params[p.size()].default_value);
    for (const auto& [name,x] : fields) {
        int key = law.find_param(name);
        if (key < Cjo || key >= Mult || key == Density)
            throw Error("E_FIELD", "unsupported diode parameter " + name);
        const auto& desc = law.params[key];
        if (key==Bv && x==0)
            throw Error("E_RANGE","diode BV must be positive. A nonzero breakdown current at zero bias is undefined.");
        if (!std::isfinite(x) || ((desc.positive || key == Bv || key == Nbv) && x <= 0) ||
            (desc.nonnegative && x < 0) || ((key == Fc || key == M) && x > .95))
            throw Error("E_RANGE", "invalid diode " + name + (key == Fc || key == M ? " (expected 0 to .95)" : ""));
        if ((key==Tlev && x!=0 && x!=1 && x!=2) || (key==Tlevc && x!=0 && x!=1) ||
            ((key==Fcs || key==Mjsw) && x>.95) || (key==Ns && x==0))
            throw Error("E_RANGE","invalid diode " + name);
        if ((key==Xw || (key>=Xom && key<=Wp)) && model.level!=3)
            throw Error("E_MODEL","diode " + name + " requires level 3");
        p[key] = x;
    }
    if (geometry) {
        p[Density] = model.level==3;
        if (!p[Tlevc] && (p[Cta] || p[Ctp] || p[Tpb] || p[Tphp]))
            throw Error("E_MODEL","diode CTA, CTP, TPB and TPHP require TLEVC=1");
    }
    for (const auto& [name,x] : fields)
        if (!p[Bv] && (name == "ibv" || name == "nbv" || name == "tcv"))
            throw Error("E_MODEL", "diode " + name + " requires bv");
    for (int key = 0; key < (geometry ? Lm : BaseEnd); ++key) {
        if (!law.params[key].differentiable || (key==Ns && !p[Ns])) continue;
        if (!p[Bv] && (key == Bv || key == Ibv || key == Tcv)) continue;
        if (key == Nbv && !p[Nbv]) continue;
        if (geometry && key>=Ikf && key<=Ikp && !p[key]) continue;
        data->exposed_params.emplace_back(law.params[key].name,key);
    }
    model.physics_model = std::move(data);
}

void bind_diode_geometry(Device& d, const vector<std::pair<string,double>>& fields) {
    if (fields.empty() && !layout_diode(d)) return;
    if (d.physics && !junction_diode(d))
        throw Error("E_MODEL","Separate geometry is unavailable for self-heating diodes");
    if (!layout_diode(d)) {
        // Promote just this instance. Neighbors sharing the same model
        // still use the short junction or algebraic Shockley path.
        auto original = d.physics;
        bind_junction(d.model,{{"area",1}});
        d.kind = Kind::D;
        bind_physics_card(d);
        if (original) {
            std::copy_n(original->params.begin(),BaseEnd,d.physics->params.begin());
            d.physics->exposed_params = original->exposed_params;
        }
    }
    auto& p = d.physics->params;
    const auto& law = *d.physics->model;
    bool explicit_size = false, fixed_temp = false, offset = false;
    for (const auto& [key,x] : fields) {
        if (key == "temp") {
            fixed_temp = true;
            p[FixedC] = x;
            if (!(x>-273.15) || !std::isfinite(x)) throw Error("E_RANGE","diode temperature must exceed absolute zero");
            continue;
        }
        int i = law.find_param(key);
        if (i<Lm || i>=LayoutEnd || i==FixedC)
            throw Error("E_FIELD","unsupported diode instance field " + key);
        if (i<Area && d.model.level!=3)
            throw Error("E_MODEL","diode " + key + " requires level 3");
        if (!std::isfinite(x) || (i!=Dtemp && (i==Pj ? x<0 : x<=0)))
            throw Error("E_RANGE","invalid diode " + key);
        explicit_size |= i==Area || i==Pj;
        offset |= i==Dtemp;
        p[i] = x;
    }
    if (fixed_temp && offset)
        throw Error("E_MODEL","choose TEMP or DTEMP for a diode");
    if (bool(p[Wm])!=bool(p[Lm]) || bool(p[Wp])!=bool(p[Lp]))
        throw Error("E_MODEL","a diode overlap plate requires both WM and LM, or both WP and LP");
    if (p[W] || p[L]) {
        if (d.model.level!=3 || explicit_size || !p[W] || !p[L])
            throw Error("E_MODEL","use both W and L on a level 3 diode, or use AREA and PJ");
        d.w = p[W];
        d.l = p[L];
    }
    // The model field M is a grading coefficient. Dname.m is an
    // instance multiplier here, so reserve MJ for the grading derivative.
    auto& exposed = d.physics->exposed_params;
    for (auto& [name,i] : exposed) if (i==M) name = "mj";
    exposed.emplace_back("m",Mult);
    for (auto i : {Lm,Wm,Lp,Wp}) if (p[i]) exposed.emplace_back(law.params[i].name,i);
    if (fixed_temp) exposed.emplace_back("temp",FixedC);
    else exposed.emplace_back("dtemp",Dtemp);
    if (p[W]) {
        exposed.emplace_back("w",W);
        exposed.emplace_back("l",L);
    } else {
        exposed.emplace_back("area",Area);
        exposed.emplace_back("pj",Pj);
    }
}

bool valid_junction(const Vec& p, double temp) {
    auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    auto scaled = [&](double x, double origin) { return origin ? positive(x) : x == 0; };
    if (p.size() == LayoutEnd+1) {
        for (auto [l,w,x] : {std::array{Lm,Wm,Xm},std::array{Lp,Wp,Xp}}) {
            if ((p[l] || p[w]) && !(positive(p[l]) && positive(p[w]) &&
                                   positive(p[l]+p[x]) && positive(p[w]+p[x]))) return false;
        }
        auto g = layout_at(p,temp);
        const auto& b = g.bottom;
        const auto& e = g.edge;
        auto saturation = [&](double value, double shift) {
            return !value || positive(std::exp(std::log(value)+shift));
        };
        double rec_scale = diode_scale(p[Nr],g.temp);
        return positive(g.temp) && positive(g.area) && std::isfinite(g.perimeter) && g.perimeter>=0 &&
            (!p[W] || (positive(p[W]+p[Xw]) && positive(p[L]+p[Xw]))) &&
            valid_diode(b.forward) && positive(e.forward.scale) && positive(1/e.forward.scale) &&
            scaled(e.forward.is*g.perimeter,p[Jsw] && g.perimeter) &&
            saturation(p[Isr],g.shift/p[Nr]) && scaled(p[Isr]*g.area,p[Isr]) &&
            positive(rec_scale) && positive(1/rec_scale) &&
            p[M]<=.95 && g.grade>=0 && g.grade<=.95 && p[Fc]<=.95 && p[Mjsw]<=.95 && p[Fcs]<=.95 &&
            positive(b.phi0) && positive(b.phi) && positive(e.phi0) && positive(e.phi) &&
            scaled(b.cap,p[Cjo]) && scaled(e.cap,p[Cjsw] && g.perimeter) &&
            scaled(b.series,p[Rs]) && scaled(b.transit,p[Tt]) &&
            saturation(p[Jtun],g.tunnel_shift) && scaled(p[Jtun]*g.area,p[Jtun]) &&
            (!g.perimeter || saturation(p[Jtunsw],g.tunnel_shift)) &&
            std::isfinite(g.overlap) &&
            (!p[Bv] || (positive(b.breakdown) && positive(g.ibv) &&
                (p[Density] || g.ibv > -b.forward.is*std::expm1(-b.breakdown/b.forward.scale)))) &&
            std::isfinite(p[Ikf]*g.area) && std::isfinite(p[Ikr]*g.area) && std::isfinite(p[Ikp]*g.perimeter);
    }
    auto j = adjusted(p,temp);
    return valid_diode(j.forward) && p[M] <= .95 && p[Fc] <= .95 &&
           positive(j.phi0) && positive(j.phi) && scaled(j.cap,p[Cjo]) &&
           scaled(j.series,p[Rs]) && scaled(j.transit,p[Tt]) &&
           (!p[Bv] || (positive(j.breakdown) &&
            p[Ibv] > -j.forward.is*std::expm1(-j.breakdown/j.forward.scale)));
}

void validate_junction(const Device& d, const Vec& p, double temp) {
    if (!valid_junction(p,temp))
        throw Error("E_RANGE", d.origin + " " + d.name +
                    " invalid temperature-adjusted diode parameters. Check IS, VJ, CJO, RS, TT and BV. " +
                    (layout_diode(d) ? "Check effective geometry, sidewall and temperature coefficients." :
                     "IBV must exceed leakage at -BV."));
}

DiodeLayout diode_layout(const Device& d, double ambient) {
    auto g = layout_at(d.physics->params,ambient);
    return {g.temp-273.15,g.area,g.perimeter,g.bottom.cap,g.edge.cap,g.overlap,g.bottom.series};
}

double junction_multiplier(const Device& d) {
    return layout_diode(d) ? d.physics->params[Mult] : 1.;
}

double junction_temperature(const Device& d, double ambient) {
    if (!layout_diode(d)) return ambient;
    const auto& p = d.physics->params;
    return p[FixedC]>-273.15 ? p[FixedC]+273.15 : ambient+p[Dtemp];
}

bool junction_simple_shot(const Device& d) {
    if (!layout_diode(d)) return true;
    const auto& p = d.physics->params;
    if (p[Jtun] || p[Isr] || p[Ikf] || p[Ikr]) return false;
    if (!p[Pj] && !p[W]) return true;
    return !p[Jtunsw] && (!p[Jsw] || (!p[Ikp] && (!p[Ns] || p[Ns]==p[N])));
}

DiodeData<double> junction_forward(const Device& d, double temp) {
    if (layout_diode(d)) {
        auto g = layout_at(d.physics->params,temp);
        return {g.bottom.forward.is+g.edge.forward.is*g.perimeter,g.bottom.forward.scale};
    }
    return adjusted(d.physics->params,temp).forward;
}

double junction_transit(const Device& d, double temp) {
    if (layout_diode(d)) return layout_at(d.physics->params,temp).bottom.transit;
    return adjusted(d.physics->params,temp).transit;
}

double junction_resistance(const Device& d, double temp) {
    if (layout_diode(d)) return layout_at(d.physics->params,temp).bottom.series;
    return adjusted(d.physics->params,temp).series;
}

bool junction_breakdown(const Device& d) {
    return d.physics->params[Bv] != 0;
}

double junction_conduction(const Device& d, double temp, double v) {
    const auto& p = d.physics->params;
    if (layout_diode(d))
        return conduction([&](Field i){ return p[i]; },layout_at(p,temp),v);
    auto j = adjusted(p,temp);
    double current = diode_current(j.forward.is,v/j.forward.scale);
    if (!p[Bv]) return current;
    double a = p[Nbv] > 0 ? diode_scale(p[Nbv],temp) : j.forward.scale;
    return current - breakdown_current(-v,j.breakdown,a,p[Ibv],j.forward);
}

double junction_charge(const Device& d, double temp, double v) {
    const auto& p = d.physics->params;
    if (layout_diode(d)) {
        auto g = layout_at(p,temp);
        auto get = [&](Field i){ return p[i]; };
        return charge(get,g,v,g.bottom.transit ? conduction(get,g,v) : 0.);
    }
    auto j = adjusted(p,temp);
    double current = j.transit ? junction_conduction(d,temp,v) : 0.;
    return stored_charge(j,v,p[Fc],p[M],current);
}

bool junction_storage(const Device& d) {
    const auto& p = d.physics->params;
    return p[Tt] || junction_depletion(d);
}

bool junction_depletion(const Device& d) {
    const auto& p = d.physics->params;
    return p[Cjo]>0 || (layout_diode(d) && (p[Lm]>0 || p[Lp]>0 ||
                            (p[Cjsw]>0 && (p[Pj]>0 || p[W]>0))));
}

} // namespace mirch
