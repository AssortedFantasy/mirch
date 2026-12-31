#include "cli.hpp"
#include "utf8.hpp"
#include <iostream>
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

// An option error can occur before the parser reaches the output flag.
// Only consult this for diagnostics. The command parser still owns operands.
bool json_requested(int argc, char** argv) {
    for (int i=1; i<argc; ++i) {
        std::string_view arg = argv[i];
        if (arg == "--") break;
        if (arg == "--json") return true;
    }
    return false;
}

void cli_error(const Error& error, bool machine, bool solving, const string& prefix, const string& id) {
    // Replacement characters would let an invalid case alias a valid ID.
    bool valid = valid_utf8(id);
    if (!id.empty()) std::cerr << (valid ? id : json(id)) << ' ';
    std::cerr << error.code << ' ';
    if (valid_utf8(error.what())) std::cerr << error.what();
    else std::cerr << json(error.what());
    std::cerr << '\n';
    if (!machine) return;
    std::cout << '{' << prefix << "\"case\":";
    if (valid) std::cout << json(id.empty() ? "default" : id);
    else {
        constexpr char hex[] = "0123456789abcdef";
        std::cout << "null,\"case_hex\":\"";
        for (unsigned char c : id) std::cout << hex[c >> 4] << hex[c & 15];
        std::cout << '"';
    }
    std::cout << ",\"solve\":\"" << (solving ? "failed" : "not_run")
              << "\",\"status\":\"" << (solving ? "failed" : "invalid")
              << "\",\"error\":" << json_error(error) << "}\n";
}
} // namespace mirch
