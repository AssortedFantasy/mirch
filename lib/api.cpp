#include "mirch.h"

#include "frontend.hpp"
#include "gradient_cli.hpp"
#include "native_edit.hpp"
#include "parameter_gradient.hpp"
#include "session.hpp"
#include "simulate.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <limits>
#include <mutex>
#include <set>

using namespace mirch;

namespace {
// The compact-model runtime and its worker resources are process-wide.
// Serialize native entry, but never borrow another session's OSDI registry.
std::mutex solver;
thread_local char last_code[80], last_message[4096];

template<class F>
int protect(F operation) noexcept {
    last_code[0] = last_message[0] = '\0';
    try {
        std::lock_guard guard(solver);
        operation();
        return 0;
    } catch (const Error& e) {
        std::snprintf(last_code,sizeof(last_code),"%s",e.code.c_str());
        std::snprintf(last_message,sizeof(last_message),"%s",e.what());
    } catch (const std::exception& e) {
        std::snprintf(last_message,sizeof(last_message),"%s",e.what());
    } catch (...) {
        std::snprintf(last_message,sizeof(last_message),"Unknown native failure.");
    }
    if (!last_code[0]) std::snprintf(last_code,sizeof(last_code),"E_INTERNAL");
    return 1;
}

void expect(bool ok, const char* message) {
    if (!ok) throw Error("E_ARGUMENT",message);
}

struct Modules {
#ifdef MIRCH_OSDI
    std::shared_ptr<OsdiRegistry> saved = osdi_registry();
    void swap() { swap_osdi(*saved); }
#else
    void swap() {}
#endif
    struct Use {
        Modules& modules;
        explicit Use(Modules& m) : modules(m) { m.swap(); }
        ~Use() { modules.swap(); }
    };
};

void validate(const Circuit& c) {
    if (c.opt.band.count || (c.opt.analysis != Analysis::Op &&
        c.opt.analysis != Analysis::Tran && c.opt.analysis != Analysis::AC))
        throw Error("E_ANALYSIS","Use a scalar operating point, transient or single-frequency AC deck.");
}

// Only the existing terminal reporting helpers append these labels.
struct Restore {
    Circuit& circuit;
    size_t count = circuit.queries.size();
    ~Restore() { circuit.queries.resize(count); }
};

vector<string> names(const BoundCase& data, size_t n, const char* const* values) {
    vector<string> result;
    std::set<string> seen;
    expect(!n || values,"Missing name array.");
    for (size_t i=0; i<n; ++i) {
        expect(values[i] && *values[i],"Expected a nonempty name.");
        if (!seen.insert(data.key(values[i])).second)
            throw Error("E_ARGUMENT","Repeated name " + string(values[i]));
        result.emplace_back(values[i]);
    }
    return result;
}

string number(double value, const string& suffix) {
    expect(std::isfinite(value),"All parameters must be finite.");
    char buffer[64];
    auto [end,ec] = std::to_chars(buffer,buffer+sizeof(buffer),value);
    expect(ec == std::errc{},"Cannot represent input value.");
    return string(buffer,end) + suffix;
}

string checked_unit(const BoundCase& data, const string& name) {
    const auto& fields = data.design()->parameters;
    if (auto it=fields.find(name); it!=fields.end()) return mi::unit_name(it->second.value.dim);
    if (name.ends_with(".freq") && data.circuit().opt.analysis == Analysis::AC) return "Hz";
    throw Error("E_OVERRIDE","Expected a numeric .mi binding, got "+name);
}
} // namespace

struct mirch_session {
    Modules modules;
    Session session;
    InputSpec input;
    vector<string> parameters, outputs, suffixes;
    vector<string> input_units, output_units;
    string scope;

    void open(const char* path, const char* experiment, size_t n, const char* const* params,
              size_t m, const char* const* probes, size_t count, const char* const* files) {
        expect(path && *path && std::string_view(path)!="-","Expected a named deck.");
        expect(m && n<=std::numeric_limits<size_t>::max()/m,"Invalid output count or matrix shape.");
        expect(!count || files,"Missing OSDI module paths.");
        Modules::Use use(modules);
        for (size_t i=0; i<count; ++i) {
            expect(files[i] && *files[i],"Expected an OSDI path.");
#ifdef MIRCH_OSDI
            load_osdi(files[i]);
#else
            throw Error("E_OPTION","This library was built without OSDI support.");
#endif
        }
        input.path = path;
        if (experiment) input.experiment = experiment;
        BoundCase data(input,&session);
        validate(data.circuit());
        parameters = names(data,n,params);
        outputs = names(data,m,probes);
        for (const auto& name : parameters) {
            string unit = data.typed() ? checked_unit(data,name) : "native";
            suffixes.push_back(data.typed() && unit!="1" ? "["+unit+"]" : "");
            input_units.push_back(unit);
            input.overrides.emplace_back(name,"");
        }
        input.path = "-"; // all subsequent calls reuse this exact source snapshot
    }

    void evaluate(const double* x, double* y, double* jac) {
        Modules::Use use(modules);
        const size_t n = parameters.size(), m = outputs.size();
        Vec values(m), matrix(jac ? n*m : 0);
        vector<string> units(m), coordinates = input_units;
        bool numerical = false, compact = false;
        for (size_t j=0; j<n; ++j) input.overrides[j].second = number(x[j],suffixes[j]);
        for (size_t j=0; j<(jac ? n : 1); ++j) {
            const string wrt = jac ? parameters[j] : "";
            BoundCase data(input,&session,wrt);
            Circuit& c = data.circuit();
            validate(c);
            data.prepare_models();
            Restore restore{c};
            Sensitivity s;
            if (!jac) {
                RunStats stats;
                if (!session.measure(c,s.values,stats)) s.values = simulate(c,{},stats);
                append_derived(c.derived,c,s.values);
            } else if (data.parameter_deck()) {
                parameter_gradient(input,data,"",false,false,false,"",nullptr,&s);
                numerical |= s.edit.name.empty();
            } else {
                if (c.opt.projected())
                    throw Error("E_SENSITIVITY","Sensitivity requires an automatic or SDIRK2 transient.");
                ExperimentLinks moving;
                CheckedEdit field;
                const auto* links = data.typed() ? &data.design()->links : &moving;
                if (!data.typed()) field = native_edit(data,wrt,moving);
                const auto* edit = data.typed() ? &data.design()->edit : &field;
                const bool shift = std::any_of(edit->fields.begin(),edit->fields.end(),
                    [](const auto& item){return item.first.ends_with(".delvto");});
                coordinates[j] = edit->unit;
                if (!session.measure_sensitivity(c,s,{},links,edit,shift))
                    s = sensitivity(c,false,{},links,edit,shift);
                s.checked = data.typed();
                complete_gradients(c,s);
                compact |= shift;
            }
            if (jac) {
                compact |= !s.numerical_geometry.empty();
                if (c.opt.analysis == Analysis::AC)
                    for (const auto& d : c.devices)
                        compact |= (d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level != 1 && !d.physics;
            }
            for (size_t i=0; i<m; ++i) {
                const size_t q = data.observation(outputs[i]);
                const auto& result = s.values.at(q);
                if (result.status!="ok" || !std::isfinite(result.value))
                    throw Error("E_MEASURE",outputs[i]+": "+result.status);
                if (j && (units[i]!=result.unit || values[i]!=result.value))
                    throw Error("E_SENSITIVITY",outputs[i]+": derivative paths used different forward results.");
                units[i] = result.unit;
                values[i] = result.value;
                if (jac) {
                    const auto& row = s.gradients.at(q);
                    if (row.size()!=1 || !std::isfinite(row.front()))
                        throw Error("E_SENSITIVITY","No resolved derivative of "+outputs[i]+" for "+wrt);
                    matrix[i*n+j] = row.front();
                }
            }
        }
        scope = jac ? "local derivative at fixed event selection" : "forward";
        if (numerical) scope += ", numerical centered parameter rebind";
        if (compact) scope += ", numerical compact-model partials";
        input_units.swap(coordinates);
        output_units.swap(units);
        std::copy(values.begin(),values.end(),y);
        if (jac) std::copy(matrix.begin(),matrix.end(),jac);
    }
};

int mirch_abi_version() { return MIRCH_ABI_VERSION; }

mirch_session* mirch_open(const char* deck, const char* experiment,
        size_t n, const char* const* parameters, size_t m, const char* const* outputs,
        size_t count, const char* const* modules) {
    mirch_session* handle = nullptr;
    protect([&] {
        auto session = std::make_unique<mirch_session>();
        session->open(deck,experiment,n,parameters,m,outputs,count,modules);
        handle = session.release();
    });
    return handle;
}

void mirch_close(mirch_session* session) {
    if (session) protect([&] { delete session; });
}

int mirch_eval(mirch_session* session, size_t n, const double* x, size_t m, double* y,
               size_t nj, double* jacobian) {
    return protect([&] {
        expect(session && n==session->parameters.size() && m==session->outputs.size(),
               "Parameter or observation count differs from session.");
        expect((x || !n) && y && (jacobian ? nj==n*m && n : nj==0),"Invalid input or output buffer.");
        session->evaluate(x,y,jacobian);
    });
}

const char* mirch_output_unit(const mirch_session* s, size_t i) {
    return s && i<s->output_units.size() ? s->output_units[i].c_str() : nullptr;
}

const char* mirch_parameter_unit(const mirch_session* s, size_t j) {
    return s && j<s->input_units.size() ? s->input_units[j].c_str() : nullptr;
}

const char* mirch_derivative_scope(const mirch_session* s) { return s ? s->scope.c_str() : nullptr; }
const char* mirch_error_code() { return last_code; }
const char* mirch_error_message() { return last_message; }
