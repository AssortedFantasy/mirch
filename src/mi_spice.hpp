#pragma once
#include "mi_ast.hpp"

namespace mirch::mi {

// Translate structure once per imported section. The scalar expressions
// remain native SPICE and are rebound for each physical occurrence.
void index_wrappers(ModelImport&);
using ScalarLookup = std::function<double(const string&)>;
double spice_value(const Expr&, const ScalarLookup&);
Partials spice_partials(const Expr&, const ScalarLookup&);

} // namespace mirch::mi
