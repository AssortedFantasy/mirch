#pragma once

#include "device.hpp"
#include "error.hpp"

#include <cmath>
#include <type_traits>

namespace mirch {

// The ordinary Shockley junction has no self-heating or stored charge.
// Share the temperature law between scalar setup and the staged IR. The
// activation energy is expressed as a voltage (eV per elementary charge).
template<class T> struct DiodeData {
    T is, scale;
};

template<class T> T diode_scale(T n, T temp_k) {
    constexpr double kq = 1.380649e-23 / 1.602176634e-19;
    return n * (kq * temp_k);
}

template<class T>
T diode_shift(T n, T eg, T xti, T tnom, T temp_k) {
    T nominal_k = tnom + 273.15;
    T delta = (temp_k - nominal_k) / nominal_k;
    T log_ratio;
    if constexpr (std::is_same_v<T, double>) {
        if (delta == 0) return 0.;
        log_ratio = std::log1p(delta);
    } else {
        log_ratio = ir_log1p(delta);
    }
    return eg * delta / diode_scale(n,temp_k) + xti * log_ratio / n;
}

template<class T>
DiodeData<T> diode_data(T is, T n, T eg, T xti, T tnom, T temp_k) {
    T scale = diode_scale(n, temp_k);
    T shift = diode_shift(n,eg,xti,tnom,temp_k);
    // A multiplier outside the exponential range can still give a
    // representable final current. Preserve IS exactly at TNOM.
    if constexpr (std::is_same_v<T, double>) {
        return {std::abs(shift) < 700 ? is * std::exp(shift)
                                      : std::exp(std::log(is) + shift), scale};
    } else {
        return {ir_select(ir_abs(shift) < 700.0,
                          is * ir_exp(ir_clamp(shift, -700.0, 700.0)),
                          ir_exp(ir_log(is) + shift)), scale};
    }
}

inline DiodeData<double> diode_data(const Model& model, double celsius) {
    const auto& m = model.diode();
    return diode_data(m.is, m.n, m.eg, m.xti, m.tnom, celsius + 273.15);
}

inline double diode_current(double is, double z) {
    // expm1 preserves tiny biases. For strong forward bias, scale in
    // log space so a small IS can keep the result representable.
    return z < 700 ? is * std::expm1(z) : std::exp(z + std::log(is)) - is;
}

inline bool valid_diode(DiodeData<double> data) {
    auto [is, scale] = data;
    return is > 0 && std::isfinite(is) && scale > 0 && std::isfinite(scale) && std::isfinite(1 / scale);
}

inline void validate_diode(const Device& d, DiodeData<double> data) {
    if (!valid_diode(data))
        throw Error("E_RANGE", d.origin + " " + d.name +
                    " temperature-adjusted diode IS or N*kT/q is out of range");
}

inline void validate_diode(const Device& d, double celsius) {
    validate_diode(d, diode_data(d.model, celsius));
}

} // namespace mirch
