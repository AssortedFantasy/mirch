#include "error.hpp"
#include "ac_ports.hpp"

#include <complex>
#include <bit>
#include <cmath>

namespace mirch {
namespace {
using Complex = std::complex<long double>;
using Index = std::int64_t;

struct Port {
    // Keep both open-load gain t and its departure from unity. At small
    // frequencies the gain rounds to one long before t - 1 rounds to zero.
    Complex y, z, t = 1.0L, delta;
    long double resistance = 0;
};

Port section(long double r, long double c, long double omega) {
    Complex y{0, c*omega};
    const auto den = 1.0L + r*y;
    return {y/den, r/den, 1.0L / den, -r*y / den, r};
}

// Loading a by b and looking back at a through b gives both driving-point
// quantities. Re(a.z*b.y) >= 0 for passive RC, including mixed edits.
Port join(const Port& a, const Port& b) {
    const auto load = a.z * b.y;
    const auto scale = 1.0L / (1.0L + load);
    Complex t, delta;
    // Near unity use (1+da)(1+db)/(1+load) - 1 in expanded form.
    // Under strong attenuation work with t directly to avoid 1 + (-1).
    if (std::norm(a.delta) + std::norm(b.delta) + std::norm(load) < 0.25L) {
        delta = (a.delta + b.delta + a.delta*b.delta - load)*scale;
        t = 1.0L + delta;
    } else {
        t = a.t*b.t*scale;
        delta = t - 1.0L;
    }
    return {a.y + (a.t*a.t) * b.y * scale,
            b.z + (b.t*b.t) * a.z * scale,
            t, delta,
            a.resistance + b.resistance};
}

void reduce(const Cascade& chain, double omega, vector<Segment>& out) {
    vector<Port> powers;
    powers.reserve(std::bit_width(static_cast<std::uint64_t>(chain.sections)));
    powers.push_back(section(chain.r, chain.c, omega));
    for (auto n = chain.sections; n > 1; n >>= 1)
        powers.push_back(join(powers.back(), powers.back()));

    // The parser sorts both sets. An edit changes the two-port but
    // creates no new circuit unknown. Only a tap exposes another port.
    size_t edit = 0;
    int left = chain.left;
    Index position = 0;
    auto append = [&](Index end, int right) {
        Port port;
        auto run = [&](Index length) {
            for (auto n = static_cast<std::uint64_t>(length); n; n &= n-1)
                port = join(port, powers[std::countr_zero(n)]);
        };
        while (edit < chain.edits.size() && chain.edits[edit].index <= end) {
            const auto& e = chain.edits[edit++];
            run(e.index - position - 1);
            port = join(port, section(e.r, e.c, omega));
            position = e.index;
        }
        run(end - position);
        auto cast = [&](Complex value, const char* quantity) {
            const auto result = static_cast<Phasor>(value);
            if (!std::isfinite(result.real()) || !std::isfinite(result.imag()) ||
                std::abs(result) < std::numeric_limits<double>::min())
                throw Error("E_AC_RANGE", chain.origin + " " + chain.name + " section " +
                            std::to_string(end) + " has unrepresentable " + quantity);
            return result;
        };
        out.push_back({left, right, cast(port.y, "input admittance"), cast(port.z, "output impedance"),
                       cast(port.t, "open-load gain"), Phasor(port.delta), double(port.resistance)});
        position = end;
        left = right;
    };
    for (const auto& tap : chain.taps) append(tap.index, tap.node);
    append(chain.sections, chain.right);
}

} // namespace

vector<Segment> segments(const Circuit& c, double omega) {
    vector<Segment> out;
    for (const auto& chain : c.cascades) reduce(chain, omega, out);
    return out;
}

} // namespace mirch
