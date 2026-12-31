#include "mirch.h"

#include "cli_input.hpp"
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
int protect(F operation, bool clear=true) noexcept {
    if (clear) last_code[0] = last_message[0] = '\0';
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

bool compact_bias(const Circuit& c) {
    if (c.opt.analysis!=Analysis::AC) return false;
    for (const auto& d : c.devices)
        if (d.kind==Kind::OSDI || d.kind==Kind::NPN || d.kind==Kind::PNP ||
            ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level!=1 && !d.physics))
            return true;
    return false;
}

struct DerivativeInfo {
    bool rebind=false, bias=false, geometry=false, shift=false, fins=false;

    void observe(const Circuit& c, const Sensitivity& s) {
        bias |= compact_bias(c);
        geometry |= !s.numerical_geometry.empty();
        for (const auto& [field,_] : s.edit.fields) {
            fins |= field.ends_with(".nfin");
            shift |= field.ends_with(".delvto") && std::any_of(c.devices.begin(),c.devices.end(),
                [&](const auto& d){return d.model.level!=1 && !d.physics && d.name+".delvto"==field;});
        }
    }

    string describe(bool batched) const {
        string scope = "local derivative at fixed event selection";
        if (batched) scope += ", shared physical adjoint";
        if (rebind) scope += ", numerical centered parameter rebind";
        if (geometry) scope += ", numerical geometry";
        if (bias) scope += ", numerical compact bias";
        if (shift) scope += ", numerical threshold shift";
        if (fins) scope += ", continuous fin count";
        return scope;
    }
};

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

    // Independent physical fields share one forward trajectory and one
    // reverse pass. Prove each column is an identity projection first.
    // A tied geometry, linked experiment, temperature conversion or
    // moving source needs the full direction-specific sensitivity path.
    bool batch(Sensitivity& s, vector<size_t>& columns, vector<string>& coordinates,
               vector<size_t>& observations, DerivativeInfo& info) {
        const size_t n = parameters.size();
        if (n<2) return false;
        vector<CheckedEdit> edits;
        if (session.typed_snapshot()) {
            for (const auto& name : parameters) {
                BoundCase bound(input,&session,name);
                if (!bound.design()->links.empty()) return false;
                edits.push_back(bound.design()->edit);
            }
        }
        const bool aliases = !session.typed_snapshot() && parameters.front().find('.')==string::npos;
        BoundCase data(input,&session,aliases ? parameters.front() : "");
        auto& c = data.circuit();
        validate(c);
        if (c.opt.projected()) return false;
        if (aliases) {
            vector<ParameterProbe> probes;
            for (const auto& [name,value] : input.overrides) {
                if (name.find('.')!=string::npos) return false;
                probes.push_back({name,parse_literal(value,false)});
            }
            edits = direct_parameters(c,*data.parameter_deck(),probes);
            if (edits.empty()) return false;
        }
        vector<string> fields;
        bool compact = false;
        for (size_t j=0; j<n; ++j) {
            ExperimentLinks links;
            if (!data.typed() && !aliases) {
                if (parameters[j].find('.')==string::npos) return false;
                edits.push_back(native_edit(data,parameters[j],links));
            }
            const auto& edit = edits[j];
            if (!links.empty() || edit.fields.size()!=1) return false;
            const auto& [field, scale] = *edit.fields.begin();
            if (scale!=1) return false;
            auto dot = field.rfind('.');
            if (dot==string::npos) return false;
            const auto& d = c.devices.at(data.device(field.substr(0,dot)));
            auto key = field.substr(dot+1);
            if (key=="value" && (d.kind==Kind::R || d.kind==Kind::C || d.kind==Kind::L)) {
                if (d.nominal_value()!=d.value) return false;
                fields.push_back(d.name+(d.kind==Kind::R ? ".r" : d.kind==Kind::C ? ".c" : ".l"));
            } else if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && !d.physics &&
                       (key=="w" || key=="l" || key=="nfin")) {
                fields.push_back(field);
                compact |= d.model.level!=1;
            } else return false;
            coordinates[j] = edit.unit;
        }
        if (compact) {
            // Budget the additional compact stencils and preserve the
            // combined-error check for derived observations.
            if (!c.derived.empty()) return false;
            size_t count = 0;
            for (const auto& d : c.devices) {
                if (d.kind==Kind::OSDI) return false;
                if ((d.kind==Kind::NMOS || d.kind==Kind::PMOS) && d.model.level!=1) ++count;
            }
            if (count>n) return false;
        }
        data.prepare_models();
        std::optional<bool> geometry;
        if (!compact) geometry = false;
        try {
            if (!session.measure_sensitivity(c,s,geometry)) s = sensitivity(c,false,geometry);
        } catch (const Error& e) {
            // An unrequested field may have an undefined partial. Recheck
            // each direction separately before deciding what to report.
            if (e.code=="E_SENSITIVITY") return false;
            throw;
        }
        Restore restore{c};
        complete_gradients(c,s);
        std::map<string,size_t> by_name;
        for (size_t k=0; k<s.parameters.size(); ++k)
            if (!by_name.emplace(s.parameters[k],k).second) return false;
        for (const auto& field : fields) {
            auto it = by_name.find(field);
            if (it==by_name.end()) return false;
            columns.push_back(it->second);
        }
        for (const auto& name : outputs) {
            size_t q = data.observation(name);
            if (s.values.at(q).status!="ok") return false;
            observations.push_back(q);
        }
        info.observe(c,s);
        for (const auto& field : fields) info.fins |= field.ends_with(".nfin");
        return true;
    }

    void bind(const double* x) {
        for (size_t j=0; j<parameters.size(); ++j) input.overrides[j].second = number(x[j],suffixes[j]);
    }

    void evaluate(const double* x, double* y, double* jac) {
        Modules::Use use(modules);
        const size_t n = parameters.size(), m = outputs.size();
        Vec values(m), matrix(jac ? n*m : 0);
        vector<string> units(m), coordinates = input_units;
        DerivativeInfo info;
        bind(x);
        Sensitivity shared;
        vector<size_t> columns, observations;
        const bool batched = jac && batch(shared,columns,coordinates,observations,info);
        if (batched) {
            for (size_t i=0; i<m; ++i) {
                auto q = observations[i];
                const auto& r = shared.values.at(q);
                units[i] = r.unit;
                values[i] = r.value;
                if (!std::isfinite(r.value)) throw Error("E_MEASURE",outputs[i]+" is nonfinite.");
                for (size_t j=0; j<n; ++j) {
                    auto v = shared.gradients.at(q).at(columns[j]);
                    if (!std::isfinite(v)) throw Error("E_SENSITIVITY","Nonfinite derivative for "+outputs[i]);
                    matrix[i*n+j] = v;
                }
            }
        } else for (size_t j=0; j<(jac ? n : 1); ++j) {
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
                info.rebind |= s.edit.name.empty();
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
            }
            if (jac) info.observe(c,s);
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
        scope = jac ? info.describe(batched) : "forward";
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
        // Compact workers share one scheduling policy for the lifetime of
        // this library. Honour the CLI environment before starting any.
        static std::once_flag options;
        std::call_once(options, [] { CliInput{}.configure_threads(); });
        auto session = std::make_unique<mirch_session>();
        session->open(deck,experiment,n,parameters,m,outputs,count,modules);
        handle = session.release();
    });
    return handle;
}

void mirch_close(mirch_session* session) {
    // Finalizers can close another handle while the host is collecting
    // diagnostics for a failed call on this thread.
    if (session) protect([&] { delete session; },false);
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

struct mirch_wave {
    Vec samples;
    vector<string> units{"s"}, statuses{"ok"};
    string method;
};

static mirch_wave* waveform(mirch_session* s, size_t n, const double* x,
                            size_t count, const char* const* probes,
                            const double* window, size_t max_rows, bool grid) {
    mirch_wave* wave = nullptr;
    protect([&] {
        expect(s && n==s->parameters.size() && (x || !n),"Invalid waveform parameters.");
        expect(count && max_rows,"Supply at least one probe and a positive row limit.");
        Modules::Use use(s->modules);
        s->bind(x);
        BoundCase data(s->input,&s->session);
        auto& c = data.circuit();
        if (c.opt.analysis!=Analysis::Tran)
            throw Error("E_ANALYSIS","Waveforms require a transient experiment.");
        data.prepare_models();
        auto result = std::make_unique<mirch_wave>();
        Request request;
        request.trace_from = c.opt.tstart;
        if (grid) {
            expect(max_rows>=2 && max_rows<=std::numeric_limits<unsigned>::max(),
                   "Supply at least two grid points within the unsigned range.");
            request.trace_points=static_cast<unsigned>(max_rows);
        }
        if (window) {
            request.trace_from = window[0];
            request.trace_to = window[1];
            if (!(0<=window[0] && window[0]<window[1] && window[1]<=c.opt.stop))
                throw Error("E_WINDOW","Expected 0 <= start < end <= transient stop in seconds.");
        }
        for (const auto& name : names(data,count,probes)) {
            int i=data.observation(name);
            request.trace_probes.push_back(i);
            result->units.emplace_back(c.queries.at(i).signal_unit());
        }
        size_t rows = 0;
        request.trace_sink = [&](double t, const Vec& row) {
            if (rows++==max_rows)
                throw Error("E_TRACE","Waveform exceeds row limit. Use a shorter window or increase max_rows.");
            if (row.size()!=count || !std::isfinite(t) ||
                !std::all_of(row.begin(),row.end(),[](double v){return std::isfinite(v);}))
                throw Error("E_TRACE","Invalid waveform sample.");
            result->samples.push_back(t);
            result->samples.insert(result->samples.end(),row.begin(),row.end());
        };
        RunStats stats;
        auto readings = simulate(c,request,stats);
        if (!rows) throw Error("E_TRACE","No accepted samples in this window.");
        for (int i : request.trace_probes) result->statuses.push_back(readings.at(i).status);
        result->method = stats.method;
        wave = result.release();
    });
    return wave;
}

mirch_wave* mirch_trace(mirch_session* s, size_t n, const double* x,
                        size_t count, const char* const* probes,
                        const double* window, size_t max_rows) {
    return waveform(s,n,x,count,probes,window,max_rows,false);
}

mirch_wave* mirch_trace_grid(mirch_session* s, size_t n, const double* x,
                             size_t count, const char* const* probes,
                             const double* window, size_t points) {
    return waveform(s,n,x,count,probes,window,points,true);
}

size_t mirch_wave_rows(const mirch_wave* wave) {
    return wave ? wave->samples.size()/wave->units.size() : 0;
}

const double* mirch_wave_data(const mirch_wave* wave) {
    return wave ? wave->samples.data() : nullptr;
}

const char* mirch_wave_unit(const mirch_wave* wave, size_t i) {
    return wave && i<wave->units.size() ? wave->units[i].c_str() : nullptr;
}

const char* mirch_wave_status(const mirch_wave* wave, size_t i) {
    return wave && i<wave->statuses.size() ? wave->statuses[i].c_str() : nullptr;
}

const char* mirch_wave_method(const mirch_wave* wave) { return wave ? wave->method.c_str() : nullptr; }
void mirch_wave_free(mirch_wave* wave) { delete wave; }
