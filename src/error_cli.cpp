#include "cli.hpp"
#include "dc_failure.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>

namespace mirch {
namespace {
void write_check(std::ostream& out, const DCCheck& check) {
    // Even a finite balance can overflow when divided by its allowance.
    auto number = [&](double value) {
        if (std::isfinite(value)) out << value;
        else out << "null";
    };
    out << "{\"ratio\":";
    number(check.ratio);
    if (check.kind) {
        out << ",\"name\":" << json(check.name) << ",\"kind\":" << json(check.kind)
            << ",\"unit\":" << json(check.unit) << ",\"value\":";
        number(check.value);
        out << ",\"limit\":";
        if (check.limit > 0) number(check.limit);
        else out << "null"; // positive drive tolerance underflowed
    }
    out << '}';
}

void write_attempt(std::ostream& out, const DCFailure& dc, double time, bool previous = false) {
    out << "{\"code\":" << json(dc.code);
    if (time >= 0) out << ",\"phase\":\"event_projection\",\"time\":" << time;
    else out << ",\"phase\":\"" << (dc.given ? "initialization" : "bias") << '\"';
    out << ",\"stage\":" << json(dc.stage) << ",\"shunt\":" << dc.shunt
        << ",\"iterations\":" << dc.iterations;
    if (previous) out << ",\"message\":" << json(dc.message);
    if (!dc.pivot.empty()) out << ",\"pivot\":" << json(dc.pivot);
    if (!dc.equation.empty()) out << ",\"equation\":" << json(dc.equation);
    if (!dc.failed_test.empty()) {
        out << ",\"failed_test\":" << json(dc.failed_test) << ",\"residual\":";
        write_check(out,dc.residual);
        if (dc.update.kind) {
            out << ",\"update\":";
            write_check(out,dc.update);
            out << ",\"endpoint_residual\":";
            write_check(out,dc.endpoint_residual);
        }
    }
    if (dc.last_unshunted) {
        out << ",\"last_unshunted\":";
        write_attempt(out,*dc.last_unshunted,time,true);
    }
    out << '}';
}
} // namespace

string json_error(const Error& e) {
    std::ostringstream out;
    out << std::setprecision(17) << "{\"code\":" << json(e.code)
        << ",\"message\":" << json(e.what());
    if (e.dc) {
        out << ",\"dc\":";
        write_attempt(out,*e.dc,e.dc->projection_time);
    }
    out << '}';
    return out.str();
}
} // namespace mirch
