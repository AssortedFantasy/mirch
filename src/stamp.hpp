#pragma once
#include <functional>

#include "device.hpp"

namespace mirch {

struct Circuit;
enum class Analysis;
struct System;
struct DeviceOutput;
void prepare_physics(Circuit&);
// If requested, collect the sum of absolute terminal currents per node.
// This measures KCL against physical flows even when |J| |x| is enormous.
void stamp(const Circuit&, const Vec& x, double time, System&, Vec* currents = nullptr);
#ifdef MIRCH_BSIM4
void validate_bsim(const Model&);
void prepare_bsim(Circuit&);
void stamp_bsim(const Device&, const Vec&, DeviceOutput&, Vec* currents, const struct DCNodes* = nullptr);
#endif
#ifdef MIRCH_OSDI
// A host can run separate sessions with different descriptors. Exchange the
// active registry only while all solver workers are idle.
struct OsdiRegistry;
std::shared_ptr<OsdiRegistry> osdi_registry();
void swap_osdi(OsdiRegistry&) noexcept;
void load_osdi(const string& path);
void set_default_cmg(std::function<void()> load);
void validate_osdi(const Model&, Kind kind = Kind::NMOS);
void prepare_osdi(Circuit&);
bool osdi_local(const Device&, int);
bool cmg107_shift(const Device&, const Vec&, const Vec&);
void stamp_descriptor(const Device&, const Vec&, DeviceOutput&, Vec*, double time, Analysis);
vector<string> osdi_terminals(const Device&);
bool osdi_real_parameter(const Device&, const string&);
void stamp_osdi(const Device&, const Vec&, DeviceOutput&, Vec* currents, const struct DCNodes* = nullptr);
#endif

} // namespace mirch
