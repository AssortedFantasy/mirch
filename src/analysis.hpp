#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"
#include <functional>

namespace mirch {

using Sample = std::function<void(double, const Vec&)>;
// Accepted end time, unresolved state increments, and (when available)
// the SDIRK mean of the state over the complete interval.
using UnresolvedSample = std::function<void(double, const Vec&, const Vec&)>;

Results transfer(const Circuit&, Stats&);
Vec op(const Circuit&, Stats&); // DC operating point
// init=given consistent x(0). Impose IC constraints instead of solving for steady state.
struct InitialTangent;
Vec initial(const Circuit&, Stats&, InitialTangent* = nullptr);
void transient(const Circuit&, const Sample&, Stats&,
               const Sample& jump = {}, const UnresolvedSample& unresolved = {});
Vec line_op(const Circuit&, Stats&);
enum class LineMode { Auto, Trace, Generic };
void line(const Circuit&, const Sample&, Stats&, LineMode,
          const Sample& jump = {}, const UnresolvedSample& unresolved = {},
          class Switches* switches = nullptr);
void transient_stages(const Circuit&, const Sample&, Stats&,
                      const std::function<void(double,const Vec&,const Vec&)>&,
                      InitialTangent* = nullptr, const UnresolvedSample& unresolved = {},
                      const Sample& jump = {});
Results periodic(const Circuit&, Stats&);
Results ac(const Circuit&, Stats&, bool generic = false);

Results stage_charge(const Circuit&, Stats&);

// Specialized methods return false for unsupported circuits or requests.
bool polynomial_kcl(const Circuit&, Results&, Stats&);
bool ladder(const Circuit&, Results&, Stats&);
bool rc_pulse(const Circuit&, Results&, Stats&);
bool exact_rc(const Circuit&, Results&, Stats&);
bool logic(const Circuit&, Results&, Stats&);
bool analog(const Circuit&, Results&, Stats&);
namespace extraction { struct Samples; }
bool extracted(const Circuit&, Results&, Stats&, bool requested = false, extraction::Samples* = nullptr);
bool memory(const Circuit&, Results&, Stats&);
bool feed_reuse(const Circuit&, Results&, Stats&);
bool feed(const Circuit&, Results&, Stats&);
bool quotient(const Circuit&, Circuit& reduced);
bool repeated_voltages(const Circuit&, Circuit& reduced);
bool modal(const Circuit&, Results&, Stats&);
bool modes(const Query&, double constant, const Vec& coeff, const Vec& rate, Result&);

} // namespace mirch
