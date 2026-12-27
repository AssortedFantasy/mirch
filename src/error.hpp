#pragma once

#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

namespace mirch {
struct DCFailure;
struct Error : std::runtime_error {
    std::string code;
    std::shared_ptr<DCFailure> dc;
    Error(std::string code, const std::string& msg, std::shared_ptr<DCFailure> dc = {})
        : std::runtime_error(msg), code(std::move(code)), dc(std::move(dc)) {}
};
} // namespace mirch
