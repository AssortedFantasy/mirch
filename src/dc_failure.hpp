#pragma once

#include <memory>
#include <string>

namespace mirch {
// Keep names and SI quantities after a failed solve releases the circuit.
// A zero residual has no single worst row.
struct DCCheck {
    std::string name;
    const char* kind = nullptr;
    const char* unit = nullptr;
    double value = 0, limit = 0, ratio = 0;
};

struct DCFailure {
    std::string code, message, pivot, equation;
    const char* stage = nullptr;
    bool given = false;
    double projection_time = -1;
    double shunt = 0;
    long long iterations = 0;
    std::string failed_test;
    DCCheck residual, update, endpoint_residual;
    std::shared_ptr<const DCFailure> last_unshunted;
};
} // namespace mirch
