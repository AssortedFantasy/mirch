#include "parameter_gradient.hpp"
#include "cli.hpp"
#include "deck_source.hpp"
#include "geometry_domain.hpp"
#include "gradient_cli.hpp"
#include "probe.hpp"
#include "prepared.hpp"
#include "session.hpp"
#include "statistical.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace mirch {
namespace {

// The patcher proves all uses of a parameter are direct substitutions or
// exposes none. Only then is the complete binding Jacobian a column of
// ones. In particular a dotted override, a model dependency or even one
// additional expression anywhere must prevent this shortcut.
std::optional<CheckedEdit> direct(const BoundCase& data) {
    const auto& c = data.circuit();
    const auto& p = data.parameter();
    const auto* sites = data.parameter_deck()->sites(input::lower(p.name));
    if (!sites || c.opt.analysis == Analysis::Tran || c.prebias ||
        !c.nodeset.empty() || has_device_current(c)) return {};
    for (const auto& d : c.devices) {
        switch (d.kind) {
        case Kind::R: case Kind::L: case Kind::C:
        case Kind::V: case Kind::I: case Kind::G: case Kind::E:
        case Kind::NMOS: case Kind::PMOS: break;
        default: return {};
        }
        if (d.source.wave != Wave::DC) return {};
    }
    CheckedEdit edit{p.name,"native",p.value,{}};
    for (const auto& [i,key] : *sites) {
        const auto& d = c.devices.at(i);
        const bool dimension = mos_drain(d) && (key == "w" || key == "l");
        if (dimension) {
            if ((key == "w" ? d.w : d.l) != p.value) return {};
        } else {
            if (key != "r" && key != "c" && key != "l" && key != "dc") return {};
            if (d.value != p.value) return {};
        }
        edit.fields.emplace(d.name+"."+(dimension ? key : "value"),1);
    }
    return edit;
}

using Samples = std::array<double,5>;
struct Slope {
    double value, discrepancy;
    bool resolved;
};

// The samples are at -h, -h/2, 0, h/2, h. Two centered estimates alone
// agree perfectly at the vertex of abs(x). Also compare second-order
// left and right slopes, keeping the subtractions in extended precision.
Slope slope(const Samples& y, double h) {
    const long double a = y[0], b = y[1], c = y[2], d = y[3], e = y[4];
    const auto fine = d-b, coarse = (e-a)/2;
    const auto split = (4*((d-c)+(b-c))-((e-c)+(a-c)))/2;
    const auto disagreement = std::max(std::abs(fine-coarse), std::abs(split));
    const double value = (4*fine-coarse)/(3*h);
    const double error = disagreement/h;
    const auto noise = 128*std::numeric_limits<double>::epsilon()*std::abs(c);
    return {value,error,std::isfinite(value) && std::isfinite(error) &&
                        disagreement <= .002L*std::abs(fine) + noise};
}

struct Direction {
    std::map<string,Samples> fields;
    std::map<string,string> bins;

    // Report the observed paths for ordinary scalar fields. This is solely
    // an audit trail. A stencil solve also includes model expressions,
    // bias changes, signal arguments and moving measurement definitions.
    void compare(const Circuit& base, const Circuit& trial, int k, bool no_geometry) {
        auto changed = [](const string& what) {
            throw Error("E_SENSITIVITY", "Parameter stencil changes " + what + ".");
        };
        if (base.names != trial.names || base.devices.size() != trial.devices.size() ||
            base.queries.size() != trial.queries.size() || base.opt.analysis != trial.opt.analysis ||
            base.opt.given != trial.opt.given || base.opt.method != trial.opt.method)
            changed("topology or analysis");
        for (size_t i=0; i<base.queries.size(); ++i) {
            const auto& q = base.queries[i];
            const auto& t = trial.queries[i];
            if (q.name != t.name || q.probe != t.probe || q.metric != t.metric ||
                q.index != t.index || q.negative != t.negative ||
                q.device_current != t.device_current || q.count != t.count)
                changed("the selected observation " + q.name);
        }
        for (size_t i=0; i<base.devices.size(); ++i) {
            const auto& a = base.devices[i];
            const auto& b = trial.devices[i];
            if (a.name != b.name || a.kind != b.kind || a.origin != b.origin ||
                a.pin != b.pin || a.branch != b.branch || a.control != b.control ||
                a.windings != b.windings || a.source.wave != b.source.wave ||
                a.source.args.size() != b.source.args.size())
                changed("topology at " + a.name);
            if (a.model.name != b.model.name || a.model.level != b.model.level)
                changed(a.name + " model at a bin boundary from " + a.model.name + " to " + b.model.name);
            if (no_geometry && mos_drain(a) && a.model.level != 1 && !a.physics) {
                bool moved = a.w != b.w || a.l != b.l;
#ifdef MIRCH_OSDI
                moved |= a.nfin != b.nfin;
#endif
#ifdef MIRCH_BSIM4
                moved |= a.bsim_params != b.bsim_params;
#endif
                if (moved)
                    throw Error("E_SENSITIVITY",a.name+" changes compact geometry. "
                                "Omit --no-compact-geometry to follow the whole parameter.");
            }
            auto record = [&](const string& suffix, double x, double y) {
                if (x == y) return;
                auto [it, inserted] = fields.try_emplace(a.name+"."+suffix);
                if (inserted) it->second.fill(x);
                it->second[k] = y;
            };
            record("value",a.value,b.value);
            record("ac",a.source.ac,b.source.ac);
            record("ic",a.ic,b.ic);
            record("w",a.w,b.w);
            record("l",a.l,b.l);
            record("delvto",a.delvto,b.delvto);
            for (size_t j=0; j<a.source.args.size(); ++j)
                record("args["+std::to_string(j)+"]",a.source.args[j],b.source.args[j]);
#ifdef MIRCH_OSDI
            record("nfin",a.nfin,b.nfin);
#endif
#ifdef MIRCH_BSIM4
            if (a.model.level != 54) continue;
            if (a.model.bsim_version != b.model.bsim_version) changed(a.name + " model revision");
            if (a.model.bsim_family) bins.emplace(a.name,a.model.name);
            // A short step in a design parameter can span many geometry
            // bins, or barely move the width. Bound the actual segment,
            // including competing bins hidden between the two samples.
            if (a.w != b.w || a.l != b.l)
                detail::check_bin_box(a,std::min(a.w,b.w),std::max(a.w,b.w),
                                      std::min(a.l,b.l),std::max(a.l,b.l));
            if (a.bsim_params.size() != b.bsim_params.size()) changed(a.name+" instance fields");
            for (size_t j=0; j<a.bsim_params.size(); ++j) {
                const auto& [key, value] = a.bsim_params[j];
                if (key != b.bsim_params[j].first) changed(a.name+" instance fields");
                record(key,value,b.bsim_params[j].second);
            }
#endif
        }
    }
};
} // namespace

bool parameter_gradient(const InputSpec& in, BoundCase& data, const string& id, bool human, bool verbose,
                        bool no_geometry, const string& elaboration, const string* stream_record) {
    // Each perturbed elaboration must see the nominal sample, even after
    // the binding that constructed the center circuit has gone out of scope.
    const input::statistics::Binding sample(in.seed);
    auto& deck = *data.parameter_deck();
    const auto& p = data.parameter();
    const auto& name = p.name;
    auto& center = data.circuit();
    if (center.queries.empty()) throw Error("E_SENSITIVITY","Request at least one measurement.");
    if ((center.opt.analysis != Analysis::Op && center.opt.analysis != Analysis::Tran &&
         center.opt.analysis != Analysis::AC) || center.opt.projected() || center.opt.band.count)
        throw Error("E_SENSITIVITY","Expected .op, single .ac or SDIRK2 .tran.");
    if (auto edit = direct(data)) {
        ExperimentLinks links;
        std::optional<bool> geometry;
        if (no_geometry) geometry = false;
        auto grad = sensitivity(center,false,geometry,&links,&*edit);
        if (verbose) std::cerr << "All uses of " << name << " are direct device substitutions. "
                               << grad.reverse.solves << " reverse solves.\n";
        return report_gradients(center,grad,id,human,false,false,elaboration,stream_record,true);
    }
    const double h = std::abs(p.value)*detail::compact_step;
    if (!(h > 0) || p.value == p.value+h/2 || !std::isfinite(std::abs(p.value)+h))
        throw Error("E_SENSITIVITY",name+" needs a representable nonzero nominal for a relative stencil.");
    Overrides set = in.overrides;
    std::erase_if(set,[&](const auto& item){ return input::lower(item.first)==input::lower(name); });
    set.emplace_back(name,"");
    Direction direction;
    std::array<Results,5> rows;
    RunStats work;
    Request request;
    request.strategy = Strategy::Generic;
    for (int k : {2,0,1,3,4}) {
        try {
            std::ostringstream literal;
            literal << std::setprecision(17) << p.value+(k-2)*(h/2);
            set.back().second = literal.str();
            auto& c = k==2 ? center : deck.bind(set,in.asks);
            if (k!=2) {
                prepare_models(c);
                direction.compare(center,c,k,no_geometry);
            }
            RunStats stats;
            rows[k] = simulate(c,request,stats);
            work.steps += stats.steps;
            work.rejected += stats.rejected;
            work.newton += stats.newton;
            if (k==2) work.method = stats.method;
        } catch (const Error& e) {
            if (k==2) throw;
            throw Error(e.code,"At "+name+"="+set.back().second+" in parameter stencil: "+e.what(),e.dc);
        }
    }
    std::map<string,double> fields;
    for (const auto& [key,samples] : direction.fields) {
        auto s = slope(samples,h);
        if (!s.resolved)
            throw Error("E_SENSITIVITY",name+" has inconsistent slopes through "+key);
        fields.emplace(key,s.value);
    }
    bool active = !fields.empty(), ok = true;
    vector<Slope> gradients(center.queries.size());
    for (size_t i=0; i<center.queries.size(); ++i) {
        auto& r = rows[2][i];
        if (r.status == "ok") {
            Samples y;
            for (int k=0; k<5; ++k) {
                const auto& t = rows[k].at(i);
                if (t.status != "ok") {
                    r.status = "stencil_"+t.status;
                    break;
                }
                y[k] = t.value;
                active |= t.value != r.value;
            }
            if (r.status == "ok") {
                gradients[i] = slope(y,h);
                if (!gradients[i].resolved) r.status = "inconsistent_parameter_slopes";
            }
        }
        ok &= r.status == "ok";
    }
    if (ok && !active)
        throw Error("E_SENSITIVITY",name+" has no resolved change. Check downstream overrides or use a larger finite edit.");

    std::ostringstream out;
    out << std::setprecision(17);
    if (human || verbose)
        (human ? out : static_cast<std::ostream&>(std::cerr))
            << "Total numerical derivative with respect to " << name << " at " << p.value
            << ". Five independent solves with steps " << h << " and " << h/2 << ".\n";
    if (!human) {
        out << "{\"case\":" << json(id) << ",\"solve\":\"ok\",\"status\":" << json(ok?"ok":"incomplete")
            << ",\"method\":" << json(work.method) << ",\"steps\":" << work.steps
            << ",\"rejected\":" << work.rejected << ",\"forward_newton\":" << work.newton
            << ",\"reverse_solves\":0,\"reverse_factors\":0,\"records\":0";
        if (stream_record) {
            out << R"(,"analysis":"sensitivity")";
            if (!stream_record->empty()) out << R"(,"record":)" << *stream_record;
        }
        if (!elaboration.empty()) out << R"(,"elaboration":)" << json(elaboration);
        out << ",\"parameters\":{" << json(name) << ':' << p.value
            << "},\"derivative_scope\":{\"parameter\":\"native_parameter\","
               "\"method\":\"centered_rebind\",\"forward_runs\":5,\"outer_step\":" << h
            << ",\"binding\":{\"name\":" << json(name) << ",\"field_derivatives\":{";
        bool comma = false;
        for (const auto& [key,value] : fields) {
            out << (comma ? "," : "") << json(key) << ':' << value;
            comma = true;
        }
        out << "}}},\"active_bins\":{";
        comma = false;
        for (const auto& [key,value] : direction.bins) {
            out << (comma ? "," : "") << json(key) << ':' << json(value);
            comma = true;
        }
        out << "},\"results\":{";
    }
    for (size_t i=0; i<center.queries.size(); ++i) {
        const auto& q = center.queries[i];
        const auto& r = rows[2][i];
        if (human) {
            out << q.name << "  ";
            if (r.status != "ok") out << r.status;
            else out << r.value << ' ' << r.unit << "  slope " << gradients[i].value;
            out << '\n';
        } else {
            out << (i ? "," : "") << json(q.name) << ":{\"status\":" << json(r.status)
                << ",\"unit\":" << json(r.unit);
            if (r.status == "ok")
                out << ",\"value\":" << r.value << ",\"derivatives\":{" << json(name)
                    << ':' << gradients[i].value << "},\"stencil_disagreement\":" << gradients[i].discrepancy;
            out << '}';
        }
    }
    if (!human) out << "}}\n";
    std::cout << out.str();
    return ok;
}
} // namespace mirch
