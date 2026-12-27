#pragma once

#include <functional>
#include <string>

namespace mirch {
// These views belong to the reader. Do not repair paths or reopen them.
// Call in read order, including repeated declarations and the root.
using InputVisitor = std::function<void(const std::string& path, const std::string& bytes)>;
} // namespace mirch
