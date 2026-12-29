#pragma once

#include "shooting.hpp"

namespace mirch {
// Terminal adjoint for the observed output, already closed around the
// periodic orbit. First n entries real, second n entries imaginary.
// Pass an empty vector for the matrix-free transpose solve.
void fold_periodic_noise(const Circuit&, const Shooting&, Orbit&, Vec terminal);
// Spectral weighting can amplify numerical leakage into an almost
// canceled band. Check the complete spectrum on a finer grid in that case.
bool noise_refinement(const Orbit&, const vector<PeriodicNoise>& previous);
} // namespace mirch
