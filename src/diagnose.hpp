#pragma once

#include "error.hpp"
#include "system.hpp"
#include <iosfwd>

namespace mirch {

struct Circuit;
struct Device;
struct Cascade;

// Keep matrix coordinates typed until the caller can supply a circuit
// name. A pivot identifies a column, a residual identifies a row.
struct LinearFailure : Error {
    int index;
    LinearFailure(string code, const string& message, int index)
        : Error(std::move(code),message), index(index) {}
};

bool describe_node(const Circuit&, const string& name, std::ostream&);
void describe_node(const Circuit&, int index, std::ostream&); // -1 denotes ground

namespace diagnostic {
bool touches(const Device&, int node);
bool touches(const Cascade&, int node);
string constraints(const Circuit&, bool given, const Device&, double required,
                   double imposed, bool conflict);
string isolated(const Circuit&, bool given, int node, const vector<bool>& island);
string unresolved(const Circuit&, bool given, const LinearFailure&, const Entries&,
                  const Vec& x, const vector<const Device*>& initial_caps, double shunt);
string connected(const Circuit&, int row, int limit = 3);
string quantity(double value, const char* unit);
} // namespace diagnostic
} // namespace mirch
