#ifdef MIRCH_OSDI
#include "compact_team.hpp"
#include "compact_noise.hpp"
#include "bias.hpp"
#ifdef MIRCH_BSIM4
#include "bsim_team.hpp"
#endif
#include "stamp.hpp"
#include "deck_source.hpp"
#include "dc.hpp"
#include "private_nodes.hpp"
#include <algorithm>
#include <osdi.h>

#include <bit>
#include <cmath>
#include <cstdlib>
#include <cstring>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <filesystem>
#else
#include <dlfcn.h>
#endif
#include <exception>
#include <map>
#include <numeric>
#include <optional>

#ifndef MIRCH_OSDI_THREADS
#define MIRCH_OSDI_THREADS 8
#endif

namespace mirch {
namespace {

[[noreturn]] void fail(const string& message) { throw Error("E_OSDI", message); }

// Maximum across the pinned OSDI modules (four pins, optional T, private nodes).
// Local index 0 represents ground. T must collapse in isothermal operation.
constexpr unsigned node_count = 13;
constexpr unsigned terminals = 4;
using Voltages = std::array<double, node_count + 1>;
using Block = std::unique_ptr<void, decltype(&std::free)>;
Block allocate(size_t size) {
    auto ptr = std::calloc(1, size ? size : 1);
    if (!ptr) throw std::bad_alloc();
    return {ptr, &std::free};
}

struct Diagnostic {
    const char* name;
    bool failed = false;
};

void log_message(void* context, char* msg, uint32_t level) {
    auto& diagnostic = *static_cast<Diagnostic*>(context);
    std::fprintf(stderr, "OSDI %s %s\n", diagnostic.name, msg ? msg : "invalid diagnostic");
    // CMG 107 diagnoses some invalid geometries using $strobe("Fatal: ...").
    if (level >= LOG_LVL_ERR || (msg && std::strstr(msg, "Fatal:"))) diagnostic.failed = true;
}

// The pinned source only uses $simparam for GMIN and MINR. Leave MINR
// unspecified so the source's documented default applies.
OsdiSimParas parameters() {
    static char gmin[] = "gmin";
    static char* names[] = {gmin, nullptr};
    static char* no_strings[] = {nullptr};
    static double values[] = {1e-12};
    return {names, values, no_strings, nullptr};
}

// The Xyce source allows these geometry values on model cards, but the
// compiled OSDI interface stores them in each instance.
bool geometry(const string& key) {
    return key == "tfin" || key == "fpitch" || key == "d" || key == "tgaa" ||
           key == "tsus" || key == "hpff" || key == "wgaa" || key == "ngaa";
}

struct Library {
    struct Close {
        void operator()(void* handle) const {
#ifdef _WIN32
            FreeLibrary(static_cast<HMODULE>(handle));
#else
            dlclose(handle);
#endif
        }
    };
    std::unique_ptr<void, Close> file;
    const char* data;
    uint32_t count, stride;

    void* lookup(const char* name) const {
#ifdef _WIN32
        return reinterpret_cast<void*>(GetProcAddress(static_cast<HMODULE>(file.get()),name));
#else
        return dlsym(file.get(),name);
#endif
    }

    template<class T>
    T& symbol(const char* name) {
        auto* address = lookup(name);
        if (!address) fail(string("Missing OSDI symbol ") + name);
        return *static_cast<T*>(address);
    }

    explicit Library(const string& path) {
#ifdef _WIN32
        // OSDI modules execute native code. A bare name must never
        // resolve via the current directory or the process search path.
        std::filesystem::path module(path);
        if (path.find_first_of("/\\")==string::npos)
            fail("Use an explicit trusted file path for --osdi, e.g. .\\bsimcmg.osdi");
        auto absolute = std::filesystem::absolute(module);
        file.reset(LoadLibraryExW(absolute.c_str(),nullptr,
                                 LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_SYSTEM32));
        if (!file) {
            auto code = GetLastError();
            fail("Cannot load " + path + " (Windows error " + std::to_string(code) +
                 "). Supply a trusted x64 Windows OSDI module and its dependencies.");
        }
#else
        if (path.find('/') == string::npos)
            fail("Use an explicit trusted file path for --osdi, e.g. ./bsimcmg.osdi");
        file.reset(dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL));
        if (!file) fail("Cannot load " + path + " " + dlerror());
#endif
        // 0.5 extends the common descriptor prefix with compiler metadata.
        // Step by the exported size, never the size of our prefix.
        count = symbol<uint32_t>("OSDI_NUM_DESCRIPTORS");
        stride = symbol<uint32_t>("OSDI_DESCRIPTOR_SIZE");
        if (symbol<uint32_t>("OSDI_VERSION_MAJOR") != 0 ||
            symbol<uint32_t>("OSDI_VERSION_MINOR") != 5 || !count ||
            stride < sizeof(OsdiDescriptor) || stride % alignof(OsdiDescriptor))
            fail("Expected OpenVAF Reloaded OSDI 0.5 descriptors");
        data = &symbol<char>("OSDI_DESCRIPTORS");
        if (auto* callback = lookup("osdi_log"))
            *static_cast<decltype(&log_message)*>(callback) = log_message;
    }
};

struct Module {
    std::shared_ptr<Library> library;
    const OsdiDescriptor* desc;
    input::Map<uint32_t> ids, opvars;
    Module(std::shared_ptr<Library> file, size_t index)
        : library(std::move(file)), desc(reinterpret_cast<const OsdiDescriptor*>(
            library->data + index*library->stride)) {
        if (!desc->name || !*desc->name || !desc->num_terminals ||
            desc->num_terminals > desc->num_nodes || desc->num_nodes > INT32_MAX ||
            desc->num_instance_params > desc->num_params || !desc->nodes ||
            !desc->setup_model || !desc->setup_instance || !desc->eval ||
            !desc->load_residual_resist || !desc->load_residual_react ||
            !desc->load_jacobian_resist || !desc->load_jacobian_react ||
            (desc->num_opvars > UINT32_MAX - desc->num_params) ||
            ((desc->num_params || desc->num_opvars) && (!desc->access || !desc->param_opvar)) ||
            (desc->num_jacobian_entries && !desc->jacobian_entries) ||
            (desc->num_collapsible && !desc->collapsible))
            fail("Invalid OSDI descriptor");
        for (unsigned j = 0; j < desc->num_nodes; ++j)
            if (!desc->nodes[j].name) fail("Missing OSDI node name");
        for (uint32_t n = 0; n < desc->num_params; ++n) {
            const auto& p = desc->param_opvar[n];
            if (!p.name || p.num_alias == UINT32_MAX) fail("Invalid OSDI parameter metadata");
            for (uint32_t j = 0; j <= p.num_alias; ++j) {
                if (!p.name[j]) fail("Missing OSDI parameter name");
                auto [it,added] = ids.emplace(input::lower(p.name[j]), n);
                if (!added && it->second != n)
                    fail(string("Ambiguous OSDI parameter ") + p.name[j]);
            }
        }
        for (uint32_t i = desc->num_params; i < desc->num_params + desc->num_opvars; ++i) {
            const auto& p = desc->param_opvar[i];
            if (!p.name || !p.name[0]) fail("Missing OSDI operating point name");
            if (p.len || (p.flags & PARA_TY_MASK) != PARA_TY_REAL) continue;
            auto [pos,unique] = opvars.emplace(input::lower(p.name[0]),i);
            if (!unique) pos->second = UINT32_MAX; // Case-folded name is ambiguous.
        }
    }

    // Only M-line compatibility adapters assume an electrode order, a
    // stateless evaluator and bounded storage for parallel stamping.
    void check_mos(int level) const {
        if (desc->num_states || desc->num_nodes > node_count ||
            desc->num_terminals != (level == 111 ? 5u : 4u))
            fail("Incompatible MOS adapter. Bind the descriptor with an N device.");
        const char* pins[] = {"d", "g", "s", "e", "t"};
        const char* cmg107[] = {"di", "si", "ddrop", "sdrop"};
        const char* psp[] = {"D", "G", "S", "B", "NOI", "GP", "SI", "DI", "BP",
                             "BI", "BS", "BD", "flow(NOII)"};
        if ((level == 103 && desc->num_nodes != std::size(psp)) ||
            (level == 107 && desc->num_nodes != terminals + std::size(cmg107)))
            fail("Incompatible MOS contact layout");
        for (unsigned n = 0; n < desc->num_nodes; ++n) {
            const auto& node = desc->nodes[n];
            if (level == 103) {
                if (node.is_flow != (n == 12) || std::strcmp(psp[n], node.name))
                    fail("Unexpected PSP103VA node or flow unknown");
            } else if (node.is_flow || (n < desc->num_terminals && std::strcmp(pins[n], node.name)) ||
                       (level == 107 && n >= terminals && std::strcmp(cmg107[n-terminals],node.name)))
                fail("Unexpected CMG terminal order or flow unknown");
        }
    }

    void check_aliases(const vector<std::pair<string,double>>& params) const {
        if (params.size() < 2 || ids.size() == desc->num_params) return;
        vector<bool> given(desc->num_params);
        for (const auto& [name,value] : params) {
            auto it = ids.find(name);
            if (it == ids.end()) continue; // checked by set()
            if (given[it->second]) fail("Duplicate OSDI parameter via alias " + name);
            given[it->second] = true;
        }
    }

    void set(void* model, void* instance, const string& name, double value) const {
        auto pos = ids.find(name);
        if (pos == ids.end()) fail("Unknown OSDI parameter " + name);
        const auto id = pos->second;
        const auto& p = desc->param_opvar[id];
        if ((id < desc->num_instance_params) != (instance != nullptr))
            fail("Wrong scope for OSDI parameter " + name);
        if (p.len || !std::isfinite(value)) fail("Expected finite scalar for " + name);
        auto* dest = desc->access(instance, model, id, ACCESS_FLAG_SET |
                                  (instance ? ACCESS_FLAG_INSTANCE : 0));
        if (!dest) fail("OSDI refused parameter " + name);
        switch (p.flags & PARA_TY_MASK) {
        case PARA_TY_REAL:
            *static_cast<double*>(dest) = value;
            break;
        case PARA_TY_INT:
            if (std::trunc(value) != value || value > INT32_MAX || value < INT32_MIN)
                fail("Expected integer for " + name);
            *static_cast<int32_t*>(dest) = static_cast<int32_t>(value);
            break;
        default:
            fail("Unsupported OSDI parameter type for " + name);
        }
    }

    void check(const Diagnostic& log, const OsdiInitInfo& result) const {
        Block cleanup(result.errors, &std::free);
        if (result.num_errors) {
            auto error = result.errors[0];
            uint32_t id = error.payload.parameter_id;
            if (error.code == INIT_ERR_OUT_OF_BOUNDS && id < desc->num_params)
                fail(string(log.name) + " out of bounds " + desc->param_opvar[id].name[0]);
            fail(string(log.name) + " model setup error " + std::to_string(error.code));
        }
        if (log.failed || result.flags) fail(string(log.name) + " model setup failed");
    }

    Block setup(const Model& card, int polarity) const {
        int level = card.level;
        if (!card.osdi_module) check_mos(level);
        else if (card.osdi_params) check_aliases(*card.osdi_params);
        auto data = allocate(desc->model_size);
        if (card.osdi_params) for (auto& [name, value] : *card.osdi_params) {
            if (card.osdi_module) {
                if (name == "default_dta" && (*card.osdi_module == "psp103va" ||
                                              *card.osdi_module == "pspnqs103va")) continue;
                set(data.get(), nullptr, name, value);
                continue;
            }
            if (level == 103) {
                if (!name.starts_with("fixed_")) set(data.get(), nullptr, name, value);
                continue;
            }
            if (geometry(name) || (level == 107 && name == "l")) continue;
            if (name == "type" || name == "devtype")
                fail("Set polarity with nmos or pmos instead of " + name);
            if (level == 107 && name == "rgatemod" && value != 0)
                fail("RGATEMOD must be zero for the pinned CMG 107 source");
            if ((name == "shmod" || name == "nqsmod") && value != 0)
                fail("Only isothermal quasi-static CMG is supported. Set " + name + "=0");
            set(data.get(), nullptr, name, value);
        }
        if (level == 107) set(data.get(), nullptr, "devtype", polarity > 0 ? 1 : 0);
        else if (!card.osdi_module) set(data.get(), nullptr, "type", polarity);
        auto sim = parameters();
        Diagnostic log{card.name.c_str()};
        OsdiInitInfo result{};
        desc->setup_model(&log, data.get(), &sim, &result);
        check(log, result);
        return data;
    }
};

std::map<string,Module> modules;
std::function<void()> default_cmg;

const Module& resolve(const Model& card) {
    const string name = card.osdi_module ? *card.osdi_module : card.psp() ? "psp103va" :
                        card.level == 107 ? "bsimcmg_107" : "bsimcmg_111";
    if (modules.empty() && card.level == 111 && default_cmg) default_cmg();
    if (auto pos = modules.find(name); pos != modules.end()) return pos->second;
    if (card.osdi_module)
        fail("No descriptor " + name + ". Supply its trusted library with --osdi ./FILE.");
    fail("Level " + std::to_string(card.level) +
         (modules.empty() ? " needs --osdi with a trusted " : " does not match --osdi. Expected ") +
         (card.psp() ? "PSP103VA" : "BSIM-CMG") +
         " file. Select the matching trusted module with --osdi FILE. "
         "For a design prepared with pdk init --build-module, use --osdi DIR/process.osdi.");
}

} // namespace

struct OsdiRegistry {
    std::map<string,Module> saved;
};

std::shared_ptr<OsdiRegistry> osdi_registry() { return std::make_shared<OsdiRegistry>(); }

void swap_osdi(OsdiRegistry& other) noexcept { modules.swap(other.saved); }

void set_default_cmg(std::function<void()> load) {
    default_cmg = std::move(load);
}

void load_osdi(const string& path) {
    auto file = std::make_shared<Library>(path);
    std::map<string,Module> incoming;
    for (size_t j = 0; j < file->count; ++j) {
        Module module(file,j);
        string name = input::lower(module.desc->name);
        if (modules.contains(name) || !incoming.emplace(name,std::move(module)).second)
            fail("Duplicate OSDI descriptor " + name + " in " + path);
    }
    modules.merge(incoming);
}

struct OsdiDevice {
    const Module* module;
    const OsdiDescriptor& api;
    Block model, instance;
    vector<string> private_names;
    // Collapse aliases once, then keep only the derivative pairs that
    // the module can write. Slot zero represents an absent entry.
    static_assert((node_count+1)*(node_count+1) <= 255);
    struct Partial { double g, c; };
    using Indices = std::array<unsigned char,node_count+1>;
    std::array<Indices,node_count+1> indices{};
    struct Stamp {
        Voltages bias{}, currents{}, charges{};
        vector<Partial> jac;
    };
    Stamp last;
    bool cached = false;
    bool gate_current = true;
    std::array<unsigned,node_count + 1> columns{};
    // Remember short cycles of exact biases across interleaved devices.
    // Allocate the larger stamps only after a bias actually repeats.
    struct Slot {
        uint64_t tag = 0;
        bool valid = false;
        std::unique_ptr<Stamp> stamp;
    };
    struct Set {
        std::array<Slot,4> slots;
        unsigned next = 0;
    };
    std::array<Set,16> sets;

    Slot* find(const Voltages& v) {
        // Tags select candidates only. Always compare all voltage bits.
        uint64_t hash = 0;
        for (size_t j = 1; j <= terminals + private_names.size(); ++j)
            hash = std::rotl(hash,11) ^ std::bit_cast<uint64_t>(v[j]);
        hash ^= hash >> 31;
        hash *= UINT64_C(0x9e3779b97f4a7c15);
        auto& set = sets[hash >> 60];
        hash |= 1;
        for (auto& slot : set.slots) if (slot.tag == hash) return &slot;
        auto& slot = set.slots[set.next++ % set.slots.size()];
        slot.tag = hash;
        slot.valid = false;
        return nullptr;
    }

    template<class T>
    T* field(uint32_t offset, unsigned count = 1) {
        if (offset > api.instance_size || offset % alignof(T) ||
            count > (api.instance_size - offset) / sizeof(T))
            fail("Invalid OSDI instance layout");
        return reinterpret_cast<T*>(static_cast<char*>(instance.get()) + offset);
    }

    std::optional<int32_t> selector(const char* key) const {
        auto pos = module->ids.find(key);
        if (pos == module->ids.end() || pos->second < api.num_instance_params) return {};
        const auto& field = api.param_opvar[pos->second];
        if (field.len || (field.flags & PARA_TY_MASK) != PARA_TY_INT) return {};
        auto* value = api.access(nullptr, model.get(), pos->second, ACCESS_FLAG_READ);
        if (!value) return {};
        return *static_cast<const int32_t*>(value);
    }

    OsdiDevice(const Device& d, double temperature)
        : module(&resolve(d.model)), api(*module->desc), model(module->setup(d.model, d.kind == Kind::PMOS ? -1 : 1)),
          instance(allocate(api.instance_size)) {
        if (d.model.psp()) {
            // SG13G2 evaluates some model expressions using W, L and NF.
            // Its card and its instance geometry form one immutable binding.
            bool w = false, l = false, given = false;
            // PSP adds DELVTO to the polarity-normalized flat-band
            // potential. Preserve the process wrapper's original offset.
            double shift = d.kind == Kind::PMOS ? -d.delvto : d.delvto;
            if (d.model.osdi_params) for (const auto& [name, value] : *d.model.osdi_params) {
                if (!name.starts_with("fixed_")) continue;
                if (name == "fixed_w") w = value == d.w && value > 0;
                if (name == "fixed_l") l = value == d.l && value > 0;
                if (name == "fixed_delvto") {
                    shift += value;
                    given = true;
                } else module->set(model.get(), instance.get(), name.substr(6), value);
            }
            if (given || shift != 0) module->set(model.get(), instance.get(), "delvto", shift);
            if (!w || !l)
                fail("PSP103VA needs positive fixed_w and fixed_l matching W and L. "
                     "Regenerate the card for a geometry change");
        } else {
            module->set(model.get(), instance.get(), "l", d.l);
            module->set(model.get(), instance.get(), "nfin", d.nfin);
            // Both CMG revisions add DELVTRAND to polarity-normalized
            // gate overdrive, so the signed threshold shift is opposite.
            if (d.delvto != 0)
                module->set(model.get(), instance.get(), "delvtrand",
                            d.kind == Kind::PMOS ? d.delvto : -d.delvto);
            if (d.model.osdi_params) {
                for (auto& [name, value] : *d.model.osdi_params)
                    if (geometry(name)) module->set(model.get(), instance.get(), name, value);
            }
        }
        Diagnostic log{d.name.c_str()};
        auto sim = parameters();
        OsdiInitInfo result{};
        api.setup_instance(&log, instance.get(), model.get(), temperature + 273.15,
                           terminals, &sim, &result);
        module->check(log, result);
        connect(d.model.psp());
        if (d.model.psp()) return; // retain all gate feedback paths
        // In the pinned isothermal QS module these two selectors control
        // every DC path from the gate electrode to the other terminals.
        // Read effective model values, including defaults. A missing or
        // unfamiliar selector must keep the conservative feedback edges.
        gate_current = selector("igcmod").value_or(1) || selector("igbmod").value_or(1);
    }

    void connect(bool psp) {
        // Resolve model-supplied ideal shorts before allocating local unknowns.
        // The smallest representative preserves a terminal over a private node.
        std::array<unsigned,node_count+1> parent;
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](unsigned n) {
            if (n > api.num_nodes) fail("Invalid OSDI node number");
            while (n != parent[n]) n = parent[n];
            return n;
        };
        auto* collapsed = api.num_collapsible ?
            field<bool>(api.collapsed_offset, api.num_collapsible) : nullptr;
        for (unsigned j = 0; j < api.num_collapsible; ++j) {
            if (!collapsed[j]) continue;
            auto [a,b] = api.collapsible[j];
            unsigned p = root(a+1), q = root(b == UINT32_MAX ? 0 : b+1);
            if (p == q) continue;
            if (std::max(p,q) <= terminals) fail("OSDI shorted distinct external terminals");
            parent[std::max(p,q)] = std::min(p,q);
        }
        auto* map = field<uint32_t>(api.node_mapping_offset, api.num_nodes);
        for (unsigned j = 0; j < api.num_nodes; ++j) {
            unsigned r = root(j+1);
            // In PSP103_module.include branch NOII is a white-noise
            // source only. Its deterministic flow is identically zero.
            // Reserve row 0 for that equation and verify it at every bias.
            if (psp && api.nodes[j].is_flow) map[j] = 0;
            else if (r <= terminals) map[j] = r;
            else if (r != j+1) map[j] = map[r-1];
            else {
                private_names.emplace_back(api.nodes[j].name);
                map[j] = terminals + private_names.size();
            }
        }
        if (api.num_terminals == 5 && map[4] != 0) fail("The CMG thermal node must collapse to ground");
        // Published pointers must stay valid through every evaluation.
        // Each descriptor entry can create at most one new slot.
        last.jac.reserve(api.num_jacobian_entries+1);
        last.jac.emplace_back();
        auto** jac = field<double*>(api.jacobian_ptr_resist_offset, api.num_jacobian_entries);
        for (unsigned j = 0; j < api.num_jacobian_entries; ++j) {
            const auto& entry = api.jacobian_entries[j];
            auto [a,b] = entry.nodes;
            if (a >= api.num_nodes || b >= api.num_nodes) fail("Invalid OSDI Jacobian index");
            if (psp && !map[a] && map[b])
                fail("PSP103VA noise flow depends on an electrical unknown");
            auto& index = indices[map[a]][map[b]];
            if (!index) {
                index = static_cast<unsigned char>(last.jac.size());
                last.jac.emplace_back();
            }
            jac[j] = &last.jac[index].g;
            if (entry.react_ptr_off != UINT32_MAX)
                *field<double*>(entry.react_ptr_off) = &last.jac[index].c;
            if (map[a] && map[b]) columns[map[a]] |= 1u << map[b];
        }
    }

    const Stamp& evaluate(const Device& d, const Voltages& v, bool shared) {
        auto match = [&](const Voltages& x) {
            return !std::memcmp(v.data(), x.data(), v.size()*sizeof(double));
        };
        if (cached && match(last.bias)) return last;
        auto* slot = shared ? find(v) : nullptr;
        if (slot && slot->valid && match(slot->stamp->bias)) return *slot->stamp;
        for (unsigned j = 1; j <= terminals + private_names.size(); ++j)
            if (!std::isfinite(v[j]))
                throw Error("E_DEVICE", d.origin + " " + d.name + " nonfinite OSDI bias.");
        cached = false;
        last.bias = v;
        // The pinned OSDI modules have no time-dependent forcing or stored simulator state.
        // Request both F and Q at one bias, without analog-simulator limiting.
        OsdiSimInfo info{parameters(), 0, last.bias.data(), nullptr, nullptr,
                          CALC_RESIST_RESIDUAL | CALC_REACT_RESIDUAL |
                          CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN | ANALYSIS_TRAN};
        Diagnostic log{d.name.c_str()};
        if (api.eval(&log, instance.get(), model.get(), &info) || log.failed)
            throw Error("E_DEVICE", d.origin + " " + d.name + " OSDI evaluation failed");
        std::fill(last.jac.begin(),last.jac.end(),Partial{});
        last.currents = {};
        last.charges = {};
        api.load_residual_resist(instance.get(), model.get(), last.currents.data());
        api.load_residual_react(instance.get(), model.get(), last.charges.data());
        api.load_jacobian_resist(instance.get(), model.get());
        api.load_jacobian_react(instance.get(), model.get(), 1.);
        if (d.model.psp()) {
            const auto& noise = last.jac[indices[0][0]];
            if (last.currents[0] != 0 || last.charges[0] != 0 ||
                std::abs(noise.g) != 1 || noise.c != 0)
                fail("Unexpected PSP103VA noise flow equation at " + d.name);
        }
        cached = true;
        if (slot) {
            if (!slot->stamp) slot->stamp = std::make_unique<Stamp>();
            *slot->stamp = last;
            slot->valid = true;
        }
        return last;
    }
};

static double checked(const Device& d, double y) {
    if (!std::isfinite(y)) throw Error("E_DEVICE", d.origin + " " + d.name +
                                       " nonfinite OSDI stamp. Check bias and geometry.");
    return y;
}

#include "osdi_descriptor.hpp"
struct OsdiTask : CompactTask<OsdiDevice, node_count+1> {
    const Device* device;
    bool shared;
    struct Position { unsigned char index, row, col; };
    std::exception_ptr failure;

    void evaluate(const vector<Position>& pairs, const Vec& x, System& s) noexcept {
        try {
            failure = nullptr;
            Voltages v{};
            for (int j = 1; j < n; ++j) v[j] = get(x,node[j]);
            if (prediction->base && charge_ready) {
                if (extrapolate(pairs,v.data(),s)) return;
            } else age_history();
            charge_ready = false;
            // The OSDI instance has permanent pointers into its last stamp.
            // Use the scalar evaluator so its cache always owns matching
            // current, charge and derivative data at one exact bias.
            const auto& e = handle->evaluate(*device,v,shared);
            for (int j = 1; j < n; ++j) {
                i[j] = checked(*device,e.currents[j]);
                q[j] = checked(*device,e.charges[j]);
            }
            std::copy_n(v.data(),n,bias);
            for (unsigned j = 0; j < count; ++j) {
                const auto& partial = e.jac[pairs[first+j].index];
                s.df[df+j].value = checked(*device,partial.g);
                s.dq[dq+j].value = checked(*device,partial.c);
            }
            charge_ready = true;
        } catch (...) {
            // A cache allocation can also fail. Never unwind a worker or
            // leave one running after the caller releases the stage buffers.
            failure = std::current_exception();
        }
    }
};

struct OsdiTeam : CompactTeam<OsdiTask, MIRCH_OSDI_THREADS> {
    bool paired = false;
};

void bind_osdi(std::shared_ptr<OsdiTeam>& team, const Device& d,
               const System& s, size_t df, size_t dq, const CompactPrediction& prediction) {
    if (!team) team = std::make_shared<OsdiTeam>();
    auto& t = team->tasks.emplace_back();
    t.device = &d;
    t.prediction = &prediction;
    t.shared = d.osdi.use_count() > 1;
    t.handle = d.osdi;
    t.pins(d,1,d.osdi_start,d.osdi_count);
    t.bind(d,team->pairs,d.osdi->columns.data(),s,df,dq,
           [&](int row, int col) -> OsdiTask::Position {
               return {d.osdi->indices[row][col],
                       static_cast<unsigned char>(row), static_cast<unsigned char>(col)};
           });
}

void DevicePlan::add_cmg107_charge_scale(Vec& scale, const System* trial) const {
    if (!osdi) return;
    for (const auto& t : osdi->tasks) {
        if (!t.charge_ready || t.device->model.level != 107 || t.device->osdi_count != 4) continue;
        // The CMG 107 CV model sets qs = -qg - qd - qb and swaps
        // source and drain on reversal. Include grounded pins as well.
        double norm = 0;
        for (int j = 1; j < t.n; ++j) norm += std::abs(t.q[j]);
        for (int j : {5,6}) scale[t.node[j]] += norm;
        if (!trial) continue;
        // A CMG channel near zero terminal bias still computes internal
        // potentials on the thermal voltage scale (Vtm, nVtm in the CV
        // model). Its final terminal charge can be far smaller than the
        // terms being subtracted. Include |C| kT/q for this device only
        // when checking a sampled charge against short-step quadrature.
        // The Newton and endpoint KCL tests never use this estimate.
        const double vt = (1.380649e-23 / 1.602176634e-19)*(circuit.opt.temp_c + 273.15);
        for (unsigned j = 0; j < t.count; ++j) {
            const auto& e = trial->dq[t.dq+j];
            scale[e.row] += vt*std::abs(e.value);
        }
    }
}

void start_osdi(OsdiTeam& team, const Circuit& c) {
    team.start(c);
}

#ifdef MIRCH_BSIM4
void start_mixed(BsimTeam& bulk, const std::shared_ptr<OsdiTeam>& fin, const Circuit& c) {
    // Keep mixed circuits on the same physical path regardless of
    // whether the available CPUs let the two teams share a dispatch.
    fin->paired = bulk.combine(c,fin);
    if (!fin->paired) {
        bulk.start(c);
        fin->start(c);
    }
}
#endif

long long DevicePlan::osdi_predictions() const {
    long long count = 0;
    if (osdi) for (const auto& task : osdi->tasks) count += task.predicted;
    return count;
}

void evaluate_osdi(OsdiTeam& team, const Vec& x, System& s) {
    if (!team.paired) team.run(x,s);
}

void collect_osdi(const OsdiTeam& team, size_t index, DeviceOutput& s, Vec* currents) {
    const auto& t = team.tasks[index];
    if (t.failure) std::rethrow_exception(t.failure);
    t.collect(s,currents);
}

void validate_osdi(const Model& card, Kind kind) {
    auto& module = resolve(card);
    if (card.osdi_module) {
        module.setup(card,0);
        return;
    }
    // Check the compiler's geometry bounds even for an unused card.
    if (card.psp() || card.level == 107 || (card.osdi_params && std::ranges::any_of(*card.osdi_params,
        [](auto& p) { return geometry(p.first); }))) {
        Device probe;
        probe.kind = kind;
        probe.name = card.name;
        probe.model = card;
        probe.l = card.cmg_length();
        if (card.psp() && card.osdi_params) for (const auto& [name, value] : *card.osdi_params) {
            if (name == "fixed_w") probe.w = value;
            if (name == "fixed_l") probe.l = value;
        }
        OsdiDevice instance(probe, 27);
    } else module.setup(card, kind == Kind::PMOS ? -1 : 1);
}

bool osdi_gate_current(const Device& d) {
    return !d.osdi || d.osdi->gate_current;
}

// The current through each series contact cancels when we sum the KCL
// rows on either side. Charge at the intrinsic terminal then contributes
// to the source branch's interpolation scale. A collapsed contact already
// stamps that charge at the external pin.
void osdi_contact_charges(const Device& d, vector<std::pair<int,int>>& contacts) {
    if (!d.osdi || !(d.model.psp() || d.model.level == 107)) return;
    auto& m = *d.osdi;
    auto* map = m.field<uint32_t>(m.api.node_mapping_offset, m.api.num_nodes);
    auto add = [&](unsigned pin, unsigned intrinsic) {
        if (d.pin[pin] >= 0 && map[intrinsic] > terminals)
            contacts.emplace_back(d.pin[pin], d.osdi_start + int(map[intrinsic]-terminals-1));
    };
    // Descriptor node order checked at module load, before ideal shorts.
    if (d.model.psp()) {
        add(0,7); // D–DI
        add(1,5); // G–GP
        add(2,6); // S–SI
    } else {
        add(0,4); // d–di
        add(2,5); // s–si
    }
}

bool osdi_local(const Device& d, int index) {
    const auto& name = d.osdi->private_names[index];
    return name == "ddrop" || name == "sdrop" || name == "n" || name == "NOI";
}

void prepare_osdi(Circuit& circuit) {
    // Instance and model storage is mutable scratch. Share an exact cache
    // within each lane, never across simultaneous calls into the module.
    const size_t n = std::count_if(circuit.devices.begin(),circuit.devices.end(),
                                   [](const Device& d) { return d.model.uses_osdi(); });
    if (!n) return;
    const unsigned lanes = OsdiTeam::width(circuit,n);
    size_t ordinal = 0;
    using Key = std::tuple<const void*,Kind,uint64_t,uint64_t,uint64_t,size_t>;
    std::map<Key,std::shared_ptr<OsdiDevice>> handles;
    vector<string> internal;
    for (auto& d : circuit.devices) {
        if (!d.model.uses_osdi()) continue;
        if (d.osdi_binding) {
            try { prepare_descriptor(circuit,d,internal); }
            catch (const Error& e) {
                auto name = std::string_view(e.what()).starts_with(d.name + " ") ? "" : d.name + " ";
                throw Error(e.code,d.origin + " " + name + e.what());
            }
            continue;
        }
        auto& handle = handles[{d.model.osdi_params.get(),d.kind,std::bit_cast<uint64_t>(d.l),
                                std::bit_cast<uint64_t>(d.model.psp() ? d.w : d.nfin),
                                std::bit_cast<uint64_t>(d.delvto),OsdiTeam::lane(ordinal++,n,lanes)}];
        if (!handle) {
            try {
                handle = std::make_shared<OsdiDevice>(d, circuit.opt.temp_c);
            } catch (const Error& e) {
                throw Error(e.code, d.origin + " " + d.name + " " + e.what());
            }
        }
        d.osdi = handle;
        int count = static_cast<int>(handle->private_names.size());
        if (d.osdi_count) {
            if (d.osdi_count != count) fail("OSDI internal topology changed. Rebind the deck.");
            continue;
        }
        d.osdi_count = count;
        d.osdi_start = circuit.nodes + static_cast<int>(internal.size());
        for (auto& suffix : handle->private_names) internal.push_back("@" + d.name + "[" + suffix + "]");
    }
    append_private_nodes(circuit, internal);
}

static void osdi_bias(const Device& d, const Vec& x, const DCNodes* wide,
                      std::array<int,node_count+1>& pin, Voltages& v) {
    pin[0] = -1;
    for (unsigned j = 0; j < terminals; ++j) pin[j+1] = d.pin[j];
    for (int j = 0; j < d.osdi_count; ++j) pin[terminals+j+1] = d.osdi_start+j;
    unsigned n = terminals + d.osdi_count;
    if (wide) {
        // CMG is isothermal. Subtract the common source in extended
        // precision before passing binary64 biases to the evaluator.
        // CMG 107 contact drops and the CMG 111 and PSP noise
        // auxiliaries are local quantities independent of common mode.
        for (unsigned j = 1; j <= n; ++j) {
            bool local = j > terminals && osdi_local(d,j-terminals-1);
            v[j] = local ? get(x,pin[j]) : wide->drop(pin[j],d.pin[2]);
        }
    } else for (unsigned j = 1; j <= n; ++j) v[j] = get(x,pin[j]);
}

// Can an entire CMG 107 D/G/S island follow an inductive voltage jump
// with its body left behind? Check the *stamped* charges, including the
// grounded body, on both sides. GIDL can be enabled yet many orders of
// magnitude below one rounding unit of the terminal current. A resolved
// substrate path, even at just one endpoint, invalidates this cutset.
bool cmg107_shift(const Device& d, const Vec& left, const Vec& right) {
    auto& m = *d.osdi;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    constexpr int gate = 2, body = 4, drain = 5, source = 6;
    const int count = terminals + d.osdi_count;
    Voltages q{}, scale{}, current{};
    for (auto x : {&left,&right}) {
        std::array<int,node_count+1> pin{};
        Voltages v{};
        osdi_bias(d,*x,nullptr,pin,v);
        const auto& s = m.evaluate(d,v,false);
        auto c = [&](int i,int j) { return s.jac[m.indices[i][j]].c; };
        // Two independent stored charges constrain both intrinsic
        // differences. A missing rank can leave a gate free to jump.
        double a = c(gate,gate)*c(drain,drain);
        double b = c(gate,drain)*c(drain,gate);
        if (!(std::abs(a-b) > 64*eps*(std::abs(a)+std::abs(b)))) return false;
        double leakage = std::abs(s.currents[body]);
        for (int j=1; j<=count; ++j) {
            const auto& p = s.jac[m.indices[body][j]];
            if (p.c != 0 || c(j,body) != 0) return false;
            leakage += std::abs(p.g)*(1+std::abs(v[j]));
        }
        double flow = std::abs(s.currents[1])+std::abs(s.currents[3]);
        if (!(leakage <= eps*flow) || s.charges[body] != 0) return false;
        // A body-dependent contact resistance can change the external
        // KCL even with the local drop fixed. Require identical flow.
        for (int i : {1,3}) {
            if (x == &left) current[i] = s.currents[i];
            else if (!(std::abs(s.currents[i]-current[i]) <= 64*eps*flow)) return false;
        }
        for (int i=1; i<=count; ++i) {
            // One intrinsic terminal charge is formed by conservation.
            scale[i] += std::abs(s.charges[i]);
            if (i == drain || i == source)
                scale[i] += std::abs(s.charges[gate])+std::abs(s.charges[drain])+std::abs(s.charges[source]);
            for (int j=1; j<=count; ++j) scale[i] += std::abs(c(i,j)*v[j]);
            if (x == &left) q[i] = s.charges[i];
            else if (!(std::abs(s.charges[i]-q[i]) <= 256*eps*scale[i])) return false;
        }
    }
    return true;
}

// Group each solved electrical charge row once, after ideal shorts.
// A module's QG/QD/QS/QB opvars need not be the stamped charges. For
// example CMG 111 can report a nonzero QB even with BULKMOD disabled.
static void contact_charges(const OsdiDevice& m, BiasPoint& result) {
    constexpr const char* keys[] = {"qd", "qg", "qs", "qb"};
    std::array<long double,terminals> charge{};
    for (unsigned j=0; j<terminals; ++j) charge[j] = result.terminals[j].q;
    for (size_t j=0; j<m.private_names.size(); ++j) {
        double q = result.internal[j].q;
        if (q == 0) continue;
        auto name = input::lower(m.private_names[j]);
        if (name == "di" || name == "di1") charge[0] += q;
        else if (name == "gi" || name == "ge" || name == "gp") charge[1] += q;
        else if (name == "si" || name == "si1") charge[2] += q;
        else if (name == "bp" || name == "bi" || name == "bs" || name == "bd") charge[3] += q;
        else return; // No physical electrode assignment for an auxiliary state.
    }
    for (unsigned j=0; j<terminals; ++j)
        result.fields.push_back({keys[j],static_cast<double>(charge[j]),"C"});
}

// An exact stamp cache hit can leave instance storage at another bias.
// Evaluate auxiliary outputs with the solved contact voltages on a copy.
// The pinned stateless modules need no Jacobian loads for these queries.
static Block private_eval(const Device& d, Voltages& volts, uint32_t flags,
                          const char* code, const char* query) {
    auto& m = *d.osdi;
    auto data = allocate(m.api.instance_size);
    std::memcpy(data.get(), m.instance.get(), m.api.instance_size);
    OsdiSimInfo info{parameters(), 0, volts.data(), nullptr, nullptr, flags};
    Diagnostic log{d.name.c_str()};
    if (m.api.eval(&log, data.get(), m.model.get(), &info) || log.failed)
        throw Error(code, d.name + " OSDI " + query + " evaluation failed");
    return data;
}

void osdi_mos_point(const Device& d, const Vec& x, const DCNodes* wide, BiasPoint& result) {
    auto& m = *d.osdi;
    const auto& api = m.api;
    contact_charges(m,result);
    if (m.module->opvars.empty()) return;
    std::array<int,node_count+1> pin{};
    Voltages volts{};
    osdi_bias(d,x,wide,pin,volts);
    auto data = private_eval(d,volts,CALC_OP | ANALYSIS_DC | ANALYSIS_STATIC,
                             "E_BIAS","operating point");

    // These scalar outputs belong to the named MOS adapters only. Their
    // signs, intrinsic terminals and even derivative definitions differ.
    // Keep them separate from external terminal currents and derivatives.
    auto read = [&](const char* name, const char* unit) -> std::optional<double> {
        auto it = m.module->opvars.find(name);
        if (it == m.module->opvars.end() || it->second == UINT32_MAX) return {};
        auto* value = static_cast<const double*>(api.access(data.get(),m.model.get(),it->second,
                                                           ACCESS_FLAG_READ));
        if (!value || !std::isfinite(*value)) return {};
        result.opvars.push_back({name,*value,unit});
        return *value;
    };
    int polarity = d.kind == Kind::PMOS ? -1 : 1;
    if (auto threshold = read("vth","V")) {
        // CMG 107's cylindrical wire branch, like PSP103, already
        // evaluates the threshold in n-channel coordinates.
        auto geomod = d.model.level == 107 ? m.selector("geomod") : std::optional<int32_t>(0);
        if (geomod || polarity == 1) {
            double vth = d.model.psp() || geomod == 3 ? *threshold : polarity * *threshold;
            result.fields.push_back({"vth",vth,"V"});
        }
    }
    if (auto sat = read(d.model.psp() ? "vdss" : "vdssat","V")) {
        result.fields.push_back({"vdsat",*sat,"V"});
        // The descriptor can collapse DI and SI onto external pins.
        auto* map = m.field<uint32_t>(api.node_mapping_offset, api.num_nodes);
        int drain = -1, source = -1;
        for (uint32_t i=0; i<api.num_nodes; ++i) {
            auto name = input::lower(api.nodes[i].name);
            if (name == "di") drain = map[i];
            if (name == "si") source = map[i];
        }
        if (drain > 0 && source > 0) {
            double vds = polarity * (wide ? wide->drop(pin[drain],pin[source]) :
                                            volts[drain]-volts[source]);
            result.fields.push_back({"intrinsic_vds",vds,"V"});
            result.fields.push_back({"saturation_margin",std::abs(vds)-*sat,"V"});
        }
    }
    read("ids","A");
    read("gm","S");
    read("gds","S");
    read(d.model.psp() ? "gmb" : "gmbs","S");
}

string osdi_noise_law(const Device& d) {
    if (d.osdi_binding) return string("OSDI ") + d.osdi_binding->instance->api.name;
    return string("OSDI ") + d.osdi->api.name;
}

namespace {
struct OsdiSpectrum {
    std::shared_ptr<OsdiDevice> device;
    Block data;
    Vec densities;
    double last = 0;

    OsdiSpectrum(const Device& d, Voltages& volts)
        : device(d.osdi), data(nullptr, &std::free),
          densities(device->api.num_noise_src) {
        const auto& api = device->api;
        if (densities.empty() || !api.noise_sources || !api.load_noise)
            throw Error("E_NOISE_MODEL", d.name + " missing OSDI noise routine");
        data = private_eval(d,volts,CALC_NOISE | ANALYSIS_NOISE | ANALYSIS_AC,
                            "E_NOISE_MODEL","noise");
    }

    double sample(unsigned index, double hz) {
        if (last != hz) {
            std::fill(densities.begin(), densities.end(), NAN);
            device->api.load_noise(data.get(), device->model.get(), hz, densities.data());
            last = hz;
        }
        return densities[index];
    }
};
} // namespace

vector<CurrentNoise> osdi_noise(const Device& d, const Vec& bias, const DCNodes* wide) {
    if (d.osdi_binding) return descriptor_noise(d,bias);
    auto& m = *d.osdi;
    const auto& api = m.api;
    std::array<int,node_count+1> pin{};
    Voltages volts{};
    osdi_bias(d,bias,wide,pin,volts);
    auto spectrum = std::make_shared<OsdiSpectrum>(d,volts);
    auto* map = m.field<uint32_t>(api.node_mapping_offset, api.num_nodes);
    vector<CurrentNoise> result;
    for (unsigned k = 0; k < api.num_noise_src; ++k) {
        const auto& source = api.noise_sources[k];
        auto [a,b] = source.nodes;
        if (a >= api.num_nodes || (b != UINT32_MAX && b >= api.num_nodes) || !source.name)
            throw Error("E_NOISE_MODEL", d.name + " invalid OSDI noise source descriptor");
        auto p = map[a], n = b == UINT32_MAX ? 0 : map[b];
        vector<NoiseBranch> paths;
        if (api.nodes[a].is_flow) {
            if (!d.model.psp() || b != UINT32_MAX || p != 0)
                throw Error("E_NOISE_MODEL", d.name + " unsupported OSDI noise flow");
            // PSP's NOII row is independent of the electrical unknowns
            // and has unit diagonal (checked by evaluate). Eliminate it
            // from the noisy system as well. All its KCL contributions,
            // including the NOI auxiliary circuit, share a single phase.
            const auto& stamp = m.evaluate(d,volts,false);
            double diag = stamp.jac[m.indices[0][0]].g;
            for (unsigned i = 1; i <= terminals + d.osdi_count; ++i) {
                const auto& partial = stamp.jac[m.indices[i][0]];
                if (partial.c != 0)
                    throw Error("E_NOISE_MODEL", d.name + " unexpected dynamic NOII coupling");
                if (pin[i] >= 0 && partial.g != 0) paths.push_back({pin[i],-1,-partial.g/diag});
            }
            if (paths.empty()) throw Error("E_NOISE_MODEL", d.name + " unconnected NOII flow");
        } else if (pin[p] != pin[n]) {
            paths.push_back({pin[p],pin[n]});
        } else continue;
        // The pinned CMG 111 and PSP Verilog-A sources explicitly multiply
        // flicker power by sigVds. Undo exactly that orientation sign.
        // Other negative densities remain errors.
        string name = source.name;
        bool oriented = (d.model.level == 111 && name == "1overf") ||
                        (d.model.psp() && (name == "flicker" || name == "flickeredge"));
        bool reverse = d.kind == Kind::PMOS ? volts[p] > volts[n] : volts[p] < volts[n];
        double sign = oriented && reverse ? -1 : 1;
        // A descriptor may reuse the same label for distinct branches.
        result.push_back({d.name+"."+name+"["+std::to_string(k)+"]", std::move(paths),
                          [spectrum,k,sign](double hz) { return sign*spectrum->sample(k,hz); }});
        result.back().frozen_orientation = sign;
    }
    return result;
}

void stamp_osdi(const Device& d, const Vec& x, DeviceOutput& s, Vec* currents, const DCNodes* wide) {
    if (!d.osdi) fail(d.name + " missing OSDI setup");
    auto& m = *d.osdi;
    std::array<int,node_count+1> pin{};
    Voltages v{};
    osdi_bias(d,x,wide,pin,v);
    unsigned n = terminals + d.osdi_count;
    auto& e = m.evaluate(d, v, d.osdi.use_count() > 1);
    for (unsigned i = 1; i <= n; ++i) {
        int row = pin[i];
        auto f = checked(d,e.currents[i]);
        auto q = checked(d,e.charges[i]);
        if (row < 0) continue;
        s.terminal_current(row,f);
        s.q[row] += q;
        if (currents) (*currents)[row] += std::abs(f);
        for (unsigned bits = m.columns[i]; bits; bits &= bits-1) {
            unsigned j = std::countr_zero(bits);
            int col = pin[j];
            if (col < 0) continue;
            const auto& partial = e.jac[m.indices[i][j]];
            s.df.push_back({row,col,checked(d,partial.g)});
            s.dq.push_back({row,col,checked(d,partial.c)});
        }
    }
}

} // namespace mirch
#endif
