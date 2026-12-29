#pragma once

namespace mirch {

// Zero selects automatic scheduling. Set once at process startup, before
// preparing lane-private handles or starting any compact model workers.
inline unsigned compact_threads = 0;

} // namespace mirch
