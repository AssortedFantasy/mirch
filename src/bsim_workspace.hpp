#pragma once

#include "circuit.hpp"
#include <cstdint>

namespace mirch {

// A single deck snapshot owns a bounded set of serial device contexts.
// Retain card ownership, never a Circuit, its node numbers or solver state.
struct BsimWorkspace {
    using Fields = vector<std::pair<string,double>>;
    using Instance = vector<std::pair<string,std::uint64_t>>;
    using Scalars = std::array<std::uint64_t,8>;
    struct Saved {
        Scalars scalars;
        std::shared_ptr<const Fields> card;
        Instance instance;
        std::shared_ptr<MirchBsim4> handle;
    };
    vector<Saved> saved;
    size_t next = 0;
};

void prepare_bsim(Circuit&, BsimWorkspace*);

} // namespace mirch
