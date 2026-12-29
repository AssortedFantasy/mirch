#pragma once

#include "circuit.hpp"
#include "dc_balance.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "system.hpp"

#include <memory>

namespace mirch {

class CompiledPlan;

// A device writes in physical pin order, including zero derivatives.
// The first pass records coordinates. Later evaluations update just
// the numbers. A changed structural pattern must never reuse a factor.
class PartialWriter {
    Entries& entries;
    size_t offset = 0;
    bool updating;
public:
    PartialWriter(Entries& entries, bool updating) : entries(entries), updating(updating) {}
    void push_back(Entry e) {
        if (!updating) {
            entries.push_back(e);
        } else {
            if (offset >= entries.size() || entries[offset].row != e.row || entries[offset].col != e.col)
                throw Error("E_PATTERN","A device changed its derivative pattern during evaluation.");
            entries[offset++].value = e.value;
        }
    }
    size_t size() const { return updating ? offset : entries.size(); }
    void advance(size_t count) { offset += count; }
};

struct DeviceOutput {
    Vec& f;
    Vec& q;
    PartialWriter df, dq;
    bool split_storage = false;
    DCBalance* balance = nullptr;
    // Compact models return individual terminal rows. Add them to
    // the DC cut before tying pins or summing unrelated branch flows.
    void terminal_current(int row, double amps) {
        if (balance) balance->flow(f,row,-1,amps);
        else f[row] += amps;
    }
    explicit DeviceOutput(System& s, bool updating = false)
        : f(s.f), q(s.q), df(s.df,updating), dq(s.dq,updating) {}
};

#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
struct CompactPrediction {
    const System* base = nullptr;
    double radius = 0, smooth_radius = 0;
};
#endif

#ifdef MIRCH_BSIM4
struct BsimTeam;
std::array<int,4> bsim_intrinsic_pins(const Device&, vector<std::pair<int,int>>* contacts = nullptr);
void bind_bsim(std::shared_ptr<BsimTeam>&, const Device&, const Vec&, const System&, size_t, size_t,
               const CompactPrediction&);
void start_bsim(BsimTeam&, const Circuit&);
void evaluate_bsim(BsimTeam&, const Vec&, System&);
void collect_bsim(const BsimTeam&, size_t, const Device&, DeviceOutput&, Vec*);
#endif

#ifdef MIRCH_OSDI
struct OsdiTeam;
bool osdi_gate_current(const Device&);
void osdi_contact_charges(const Device&, vector<std::pair<int,int>>&);
void bind_osdi(std::shared_ptr<OsdiTeam>&, const Device&, const System&, size_t, size_t,
               const CompactPrediction&);
void start_osdi(OsdiTeam&, const Circuit&);
void evaluate_osdi(OsdiTeam&, const Vec&, System&);
void collect_osdi(const OsdiTeam&, size_t, DeviceOutput&, Vec*);
#ifdef MIRCH_BSIM4
void start_mixed(BsimTeam&, const std::shared_ptr<OsdiTeam>&, const Circuit&);
#endif
#endif
// Preserve the established level-1 and diode equations on mixed decks.
void stamp_builtin_nonlinear(const Device&, double temp_c, const Vec&, DeviceOutput&, Vec*);

// One plan per frozen circuit. Bind after compact model setup, then
// keep pin numbers, model options, temperature and geometry immutable.
// Each System is output storage. Plans can alternate between buffers.
class DevicePlan {
    struct Storage { int p, n; double coefficient; };
    vector<Storage> storage;
    Entries mutual_storage;
    struct Op {
        // Keep the operation at six words with the extra diode scale.
        Kind kind : 8;
        unsigned char fixed_f = 0, fixed_q = 0;
        std::array<int,4> pin;
        int branch;
        double value, scale; // For D, IS(T) and N*kT/q
        const Device* device;
    };
    const Circuit& circuit;
    vector<Op> program;
#if defined(MIRCH_BSIM4) || defined(MIRCH_OSDI)
    CompactPrediction prediction;
    const Entry *last_df = nullptr, *last_dq = nullptr;
#endif
#ifdef MIRCH_BSIM4
    std::shared_ptr<BsimTeam> bsim;
#endif
#ifdef MIRCH_OSDI
    std::shared_ptr<OsdiTeam> osdi;
#endif
    // Every fresh System starts from the same recorded coordinates.
    Entries template_f, template_q;
    std::shared_ptr<const JacobianLayout> layout;
    std::unique_ptr<CompiledPlan> compiled_;
public:
    explicit DevicePlan(const Circuit&);
    // For mixed transient integration only. After splitting, evaluate()
    // leaves constant storage out of q but retains the full dq. Add its
    // contribution to an increment or reconstruct the absolute charge.
    void split_storage();
    void add_storage(const Vec&, Vec& q) const;
#ifdef MIRCH_BSIM4
    long long bsim_predictions() const;
    // Uses the latest successful evaluation, before another stamp.
    void bsim_charge_scale(Vec&) const;
    void bsim_reversal(const Vec& x, const Vec& state, const Vec& dx,
                       const System& accepted, const System& trial, Vec& left, Vec& right) const;
#endif
#ifdef MIRCH_OSDI
    long long osdi_predictions() const;
    // Add private CMG 107 terminal charge operands before cancellation.
    void add_cmg107_charge_scale(Vec&, const System* trial = nullptr) const;
#endif
    ~DevicePlan();
    void evaluate(const Vec& x, double time, System& s, Vec* currents = nullptr) {
        evaluate(x,time,time,s,currents);
    }
    // A non-null predictor permits a local prediction of compact
    // devices from the previous physical stamp. Use only to form a
    // Newton correction. Re-evaluate without it before checking balance.
    // The base may be the output System itself.
    void evaluate(const Vec&, double source_time, double physics_time, System&, Vec* currents,
                  struct DCBalance* = nullptr, const System* predictor = nullptr);

    // Direct-to-CSC compiled SoA SIMD evaluation (zero triplet vectors, zero gather copy).
    CompiledPlan& compiled();
    void evaluate_direct(const Vec& x, double source_time, double physics_time,
                         System& sys, Vec* currents = nullptr, bool include_dq = true);
};

} // namespace mirch
