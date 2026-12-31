#include "frontend.hpp"
#include "deck_source.hpp"
#include "prepared.hpp"
#include "session.hpp"
#include "statistical.hpp"

namespace mirch {

void InputSpec::set_seed(std::string_view text) {
    std::uint64_t value;
    auto [end, ec] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (seed || ec != std::errc{} || end != text.data() + text.size())
        throw Error("E_OPTION", "Supply --seed once with an unsigned 64-bit decimal integer.");
    seed = value;
}

void InputSpec::set_sampling(std::string_view rule) {
    if (!sampling.empty() || (rule != "native" && rule != "ngspice47"))
        throw Error("E_OPTION", "Supply --sampling once with native or ngspice47.");
    sampling = rule;
}

bool InputSpec::option(int argc, char** argv, int& i) {
    std::string_view arg = argv[i];
    if (arg == "--mi") typed = true;
    else if (arg == "--legacy") legacy = true;
    else if (arg == "--sampling" && i+1 < argc) set_sampling(argv[++i]);
    else if (arg == "--seed" && i+1 < argc) set_seed(argv[++i]);
    else if (arg == "--experiment" && i+1 < argc) experiment = argv[++i];
    else if (arg == "--ask" && i+1 < argc) asks.emplace_back(argv[++i]);
    else return false;
    return true;
}

void InputSpec::argument(const string& arg) {
    if (path.empty()) {
        if (arg.empty()) throw Error("E_CASE", "Expected an explicit deck path.");
        path = arg;
        return;
    }
    const auto eq = arg.find('=');
    if (eq == string::npos || eq == 0 || eq + 1 == arg.size())
        throw Error("E_OVERRIDE", "Expected name=value, got " + arg);
    overrides.emplace_back(arg.substr(0,eq),arg.substr(eq+1));
}

BoundCase::BoundCase(const InputSpec& in, Session* session, const string& wrt)
    : session_(session), legacy_(in.legacy) {
    const input::statistics::Binding sample(in.seed, in.sampling == "ngspice47");
    const bool checked = in.typed || in.path.ends_with(".mi")
        || (session && in.path == "-" && session->typed_snapshot());
    // Before loading a replacement, a malformed named request must
    // invalidate the old snapshot. Session owns failures after this point.
    auto invalid = [&](const string& code, const string& message) {
        if (session && in.path != "-") session->discard();
        throw Error(code, message);
    };
    if (in.path.empty()) invalid("E_CASE", "Expected an explicit deck path.");
    if (checked && legacy_) invalid("E_OPTION", "Choose either checked .mi input or --legacy.");
    if (!checked && !in.experiment.empty()) invalid("E_OPTION", "--experiment needs checked .mi input.");

    if (checked) {
        if (session) design_ = &session->load_mi(in.path,in.overrides,in.experiment,in.asks,wrt);
        else {
            auto program = mi::read_program(in.path,in.experiment,{},in.visit,in.overrides);
            owned_ = std::make_unique<mi::Design>(mi::bind_program(program,in.overrides,in.asks,wrt));
            design_ = owned_.get();
        }
    } else if (!wrt.empty() && wrt.find('.') == string::npos) {
        if (session) rebind_ = &session->parameter_deck(in.path,legacy_);
        else {
            retained_ = std::make_unique<PreparedDeck>(in.path,legacy_);
            rebind_ = retained_.get();
        }
        parameter_.name = wrt;
        native_ = std::move(rebind_->bind(in.overrides,in.asks,&parameter_));
        if (!session && in.visit) rebind_->visit_sources(in.visit);
    } else if (session) {
        borrowed_ = &session->load(in.path,in.overrides,legacy_,in.asks);
    } else {
        PreparedDeck deck(in.path,legacy_);
        native_ = std::move(deck.bind(in.overrides,in.asks));
        if (in.visit) deck.visit_sources(in.visit);
    }
    if (session && in.visit) session->visit_sources(in.visit);
}

Circuit& BoundCase::circuit() {
    return design_ ? design_->circuit : borrowed_ ? *borrowed_ : native_;
}

const Circuit& BoundCase::circuit() const {
    return design_ ? design_->circuit : borrowed_ ? *borrowed_ : native_;
}

void BoundCase::prepare_models() {
    if (session_) session_->prepare_models(circuit());
    else mirch::prepare_models(circuit());
}

void BoundCase::require_primitive(const string& tool) const {
    if (!circuit().derived.empty())
        throw Error("E_PROBE", tool + " requires primitive observations. " +
                    circuit().derived.front().name + " is derived.");
}

void BoundCase::select_one(const string& tool, const std::optional<string>& name) {
    require_primitive(tool);
    for (const auto& q : circuit().queries)
        if (q.band != Metric::Value)
            throw Error("E_PROBE",tool + " requires primitive observations. " + q.name + " is a band measurement.");
    if (!name) return;
    auto& queries = circuit().queries;
    auto probe = queries[observation(*name)];
    queries = {probe};
}

string BoundCase::key(const string& name) const {
    return typed() ? name : input::lower(name);
}

int BoundCase::node(const string& name) const {
    if (design_) {
        auto it = design_->nodes.find(name);
        if (it != design_->nodes.end()) return it->second;
    } else {
        if (name == "0") return -1;
        if (nodes_.empty()) {
            const auto& c = circuit();
            nodes_.reserve(c.nodes);
            for (int i=0; i<c.nodes; ++i) nodes_.emplace(key(c.names[i]),i);
        }
        auto it = nodes_.find(key(name));
        if (it != nodes_.end()) return it->second;
    }
    throw Error("E_NODE", "Unknown node " + name);
}

int BoundCase::device(const string& name) const {
    if (design_) {
        auto it = design_->devices.find(name);
        if (it != design_->devices.end()) return it->second;
    } else {
        if (devices_.empty()) {
            const auto& devices = circuit().devices;
            devices_.reserve(devices.size());
            for (size_t i=0; i<devices.size(); ++i) devices_.emplace(key(devices[i].name),i);
        }
        auto it = devices_.find(key(name));
        if (it != devices_.end()) return it->second;
    }
    throw Error("E_DEVICE", "Unknown device " + name);
}

int BoundCase::observation(const string& name) const {
    const auto wanted = key(name);
    const auto& queries = circuit().queries;
    for (size_t i=0; i<queries.size(); ++i)
        if (key(queries[i].name) == wanted) return static_cast<int>(i);
    string hint;
    if (name.find('(')!=string::npos) {
        hint = ". Select an observation by name.";
        for (const auto& q : queries) {
            if (key(q.probe)!=wanted) continue;
            hint += " For " + name + " use " + q.name + ".";
            break;
        }
    }
    throw Error("E_PROBE", "Unknown observation " + name + hint);
}

double BoundCase::quantity(const string& literal, mi::Dimension dim, std::string_view label) const {
    return typed() ? mi::require(mi::parse_quantity(literal),dim,label)
                   : parse_literal(literal,legacy_);
}

} // namespace mirch
