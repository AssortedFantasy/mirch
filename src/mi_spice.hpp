#pragma once
#include "mi_ast.hpp"

namespace mirch::mi {

// Translate structure once per imported section. The scalar expressions
// remain native SPICE and are rebound for each physical occurrence.
void index_wrappers(ModelImport&);
using ScalarLookup = std::function<double(const string&)>;
long double spice_derivative(const Expr&, const ModelLibrary&, const ScalarLookup&,
                             const std::map<string,long double>&);

} // namespace mirch::mi
