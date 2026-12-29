#pragma once

#include <filesystem>
#include <string>
#include <string_view>

namespace mirch {
inline constexpr char release_version[] = "0.1.0";
// Locate the installation independently of cwd and argv[0].
std::filesystem::path executable_path(std::error_code& ec);
// Lowercase SHA-256 of the exact bytes. Throw Error("E_HASH", ...) on failure.
std::string sha256(std::string_view content);
std::string sha256_file(const std::string& path);
std::string version_json();
int version_cli(int argc, char** argv);
} // namespace mirch
