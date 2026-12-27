#pragma once

#include "circuit.hpp"
#include "result.hpp"
#include "stats.hpp"

namespace mirch {

// One compact port response per session. It is valid only while the session
// can account for every changing field in the original Circuit.
class SessionPorts {
    struct Response;
    std::unique_ptr<Response> saved;
public:
    static constexpr size_t max_edits = 8;
    SessionPorts();
    ~SessionPorts();
    void reset();
    bool measure(const Circuit&, const vector<size_t>& edits, Results&, Stats&);
};

} // namespace mirch
