#pragma once
#include <optional>
#include "experiment_links.hpp"
#include "input_files.hpp"
#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"

namespace mirch {
namespace mi { struct Design; }
class PreparedDeck;
struct Sensitivity;
struct Stability;

// Resolve private voltages and branch probes once for every active family.
void prepare_models(Circuit&);

// One serial, bounded batch session. A named deck is checked against disk,
// including its transitive includes. "-" explicitly selects the last snapshot.
// Returned references are valid only until load() is called again. The client
// prepares models and solves as usual. Never retain Newton or transient state.
class Session {
    struct Typed;
    std::unique_ptr<Typed> typed;
    struct Data;
    std::unique_ptr<Data> data;
    string action = "fresh";
    void open_native(const string&, bool);
public:
    // Re-elaborate a direction without re-reading a stream snapshot or
    // retaining patches into the perturbed circuit.
    PreparedDeck& parameter_deck(const string& path, bool legacy);
    Session();
    ~Session();
    // Requests are local to this case. Each is the body of a .measure line.
    Circuit& load(const string& path, const Overrides& set, bool legacy = false,
                  const vector<string>& asks = {});
    void prepare_models(Circuit&);
    const string& mode() const { return action; }
    bool measure(const Circuit& circuit, Results& results, Stats& stats, bool generic = false);
    Stability stability(const Circuit&);
    bool measure_sensitivity(const Circuit& circuit, Sensitivity& result,
                             std::optional<bool> compact_geometry = {},
                             const ExperimentLinks* links = nullptr,
                             const CheckedEdit* edit = nullptr, bool delvto = false);
    // Both dialects share one most-recent source. Frozen loads never fall
    // back to a previous file after a switch or failed replacement.
    mi::Design& load_mi(const string& path, const Overrides& set, const string& experiment = {},
                       const vector<string>& asks = {}, const string& wrt = {});
    bool typed_snapshot() const { return bool(typed); }
    void visit_sources(const InputVisitor&) const;
    // The original capture can include more files than the active selection.
    bool visit_snapshot(const InputVisitor&) const;
    void discard();
};

} // namespace mirch
