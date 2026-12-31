#pragma once

#include "error.hpp"
#include <cstdlib>
#include <filesystem>
#include <process.h>
#include <sstream>
#include <vector>

namespace mirch {

// _wspawnv joins its arguments without quoting them. Quote for the CRT
// parser, doubling backslashes only before a quote or the closing delimiter.
inline std::wstring windows_argument(const std::wstring& text) {
    std::wstring result = L"\"";
    size_t slashes = 0;
    for (auto c : text) {
        if (c == L'\\') { ++slashes; continue; }
        if (c == L'"') slashes = 2*slashes + 1;
        result.append(slashes, L'\\');
        result += c;
        slashes = 0;
    }
    return result.append(2*slashes, L'\\') + L'"';
}

inline int windows_python(const std::vector<std::string>& args) {
    namespace fs = std::filesystem;
    fs::path python;
    if (auto explicit_path = _wgetenv(L"MIRCH_PYTHON")) {
        python = explicit_path;
    } else if (auto path = _wgetenv(L"PATH")) {
        // Search only absolute PATH entries. In particular, do not search
        // the working directory first as spawnvp does on Windows.
        std::wistringstream paths(path);
        for (std::wstring part; std::getline(paths,part,L';');) {
            fs::path candidate = fs::path(part) / L"python.exe";
            std::error_code ec;
            if (candidate.is_absolute() && fs::is_regular_file(candidate,ec)) {
                python = candidate;
                break;
            }
        }
    }
    if (!python.is_absolute())
        throw Error("E_TOOL","Install Python 3.10+ or set MIRCH_PYTHON to the full path of python.exe.");
    std::vector<std::wstring> quoted{windows_argument(python.native())};
    for (size_t i = 1; i < args.size(); ++i)
        quoted.push_back(windows_argument(fs::path(std::u8string(args[i].begin(),args[i].end())).native()));
    std::vector<const wchar_t*> pointers;
    for (const auto& s : quoted) pointers.push_back(s.c_str());
    pointers.push_back(nullptr);
    auto status = _wspawnv(_P_WAIT,python.c_str(),pointers.data());
    if (status == -1) throw Error("E_TOOL","Could not start Python. Check MIRCH_PYTHON.");
    return static_cast<int>(status);
}
} // namespace mirch
