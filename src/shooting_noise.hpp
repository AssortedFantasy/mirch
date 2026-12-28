#pragma once

#include "shooting.hpp"

namespace mirch {
// Terminal adjoint for the observed output, already closed around the
// periodic orbit. First n entries real, second n entries imaginary.
// Pass an empty vector for the matrix-free transpose solve.
void fold_white_noise(const Circuit&, const Shooting&, Orbit&, Vec terminal);
} // namespace mirch
