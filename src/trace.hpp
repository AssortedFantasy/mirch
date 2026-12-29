#pragma once

#include "types.hpp"
#include <cstdio>
#include <memory>

namespace mirch {
struct Circuit;
struct Request;

enum class TraceFormat { Csv, Raw, Npy };
TraceFormat trace_format(const string& path);

// Binary plots store their final sample count in the header. Write once,
// patch the count and publish only after a successful close.
class TraceFile {
    const Circuit& circuit;
    const Request& request;
    TraceFormat format;
    struct Temporary {
        string path;
        ~Temporary() { if (!path.empty()) std::remove(path.c_str()); }
    } temporary;
    struct Close { void operator()(std::FILE* f) const { std::fclose(f); } };
    std::unique_ptr<std::FILE, Close> file;
    long count_position = 0;
    size_t count = 0;
    Vec buffer;
public:
    TraceFile(const Circuit&, const Request&);
    explicit operator bool() const { return bool(file); }
    void row(double t, const Vec& x);
    void finish();
};
} // namespace mirch
