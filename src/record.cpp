#include "record.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "cli.hpp"
#include "version.hpp"
#include "trace.hpp"
#include <iomanip>
#include <sstream>
#ifdef MIRCH_OSDI
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <filesystem>
#else
#include <fcntl.h>
#include <unistd.h>
#endif
#endif

namespace mirch {

void RunRecord::observe(InputSpec& spec) {
    spec.visit = [this](const string& path, const string& bytes) {
        files.push_back("{\"path\":" + json(path) + ",\"bytes\":" + std::to_string(bytes.size()) +
                        ",\"sha256\":" + json(sha256(bytes)) + "}");
    };
}

string RunRecord::inputs() const {
    if (files.empty()) throw Error("E_SNAPSHOT","Source data was unavailable.");
    std::ostringstream out;
    out << '[';
    for (size_t i=0; i<files.size(); ++i) out << (i ? "," : "") << files[i];
    out << ']';
    return out.str();
}

string RunRecord::encode(const InputSpec& spec, const BoundCase& bound, const Request& request,
                         const string& module, const vector<string>& race_names,
                         const vector<string>& analysis) const {
    static constexpr const char* strategies[] = {"auto","generic","fold","feed","logic","memory","extract","stage-charge"};
    std::ostringstream out;
    out << std::setprecision(17) << std::boolalpha;
    out << "{\"schema\":\"mirch.record.v1\",\"build\":" << version_json();
    if (!module.empty()) out << ",\"osdi\":" << module;
    out << ",\"inputs\":" << inputs();
    out << ",\"request\":{\"path\":" << json(spec.path)
        << ",\"dialect\":" << json(bound.typed() ? "mi" : spec.legacy ? "legacy" : "native")
        << ",\"experiment\":" << json(spec.experiment)
        << ",\"strategy\":" << json(strategies[int(request.strategy)])
        << ",\"reuse\":" << request.reuse << ",\"trace\":" << json(request.trace);
    if (!request.trace.empty()) {
        const auto format = trace_format(request.trace);
        out << ",\"trace_format\":" << json(format == TraceFormat::Raw ? "raw" :
                                           format == TraceFormat::Npy ? "npy" : "csv");
    }
    auto array = [&](const char* name, const vector<string>& a) {
        out << ",\"" << name << "\":[";
        for (size_t i=0; i<a.size(); ++i) out << (i ? "," : "") << json(a[i]);
        out << ']';
    };
    if (spec.seed || !spec.sampling.empty())
        out << ",\"sampling\":" << json(spec.sampling.empty() ? "native" : spec.sampling);
    if (spec.seed) out << ",\"seed\":" << *spec.seed;
    array("races",race_names);
    if (!analysis.empty()) array("analysis",analysis);
    if (request.profile) out << ",\"profile\":true";
    if (!request.trace_probes.empty()) {
        vector<string> probes;
        for (int i : request.trace_probes) probes.push_back(bound.circuit().queries.at(i).name);
        array("trace_probes",probes);
    }
    if (request.trace_points) out << ",\"trace_points\":" << request.trace_points;
    if (request.trace_to != infinity)
        out << ",\"trace_window\":[" << request.trace_from << ',' << request.trace_to << ']';
    array("asks",spec.asks);
    vector<string> overrides;
    for (const auto& [key,value] : spec.overrides) overrides.push_back(key+"="+value);
    array("overrides",overrides);
    out << "},\"experiment\":";
    inspect_experiment(bound.circuit(),out,bound.design());
    out << '}';
    record_model_bindings(bound.circuit(),out);
    out << '}';
    return out.str();
}

#ifdef MIRCH_OSDI
// Pin the inode for both operations. A later atomic replacement of the
// pathname, even between stream rows, must not relabel the mapped model.
namespace {
struct File {
#ifdef _WIN32
    HANDLE handle = INVALID_HANDLE_VALUE;
    ~File() { if (handle != INVALID_HANDLE_VALUE) CloseHandle(handle); }
#else
    int fd = -1;
    ~File() { if (fd >= 0) close(fd); }
#endif
};
string record_module(File& file, const string& path, const string& expected) {
#ifdef _WIN32
    if (path.find_first_of("/\\") == string::npos)
        throw Error("E_OSDI","Use an explicit trusted file path for --osdi, e.g. .\\bsimcmg.osdi");
    // Resolve links first, then deny writes and replacement while hashing
    // and mapping the exact same canonical module.
    std::error_code ec;
    auto target = std::filesystem::canonical(path,ec);
    if (!ec) file.handle = CreateFileW(target.c_str(),GENERIC_READ,FILE_SHARE_READ,
                                      nullptr,OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);
    if (file.handle == INVALID_HANDLE_VALUE)
        throw Error("E_OSDI","Cannot open trusted module " + path);
    const string held = target.string();
#else
    if (path.find('/') == string::npos)
        throw Error("E_OSDI","Use an explicit trusted file path for --osdi, e.g. ./bsimcmg.osdi");
    file.fd = open(path.c_str(),O_RDONLY | O_CLOEXEC);
    if (file.fd < 0) throw Error("E_OSDI","Cannot open trusted module " + path);
    const string held = "/proc/self/fd/" + std::to_string(file.fd);
#endif
    auto hash = sha256_file(held);
    if (!expected.empty() && hash != expected)
        throw Error("E_OSDI", "Unexpected installed module SHA-256 at " + path +
                    ". Rebuild with python3 tools/models.py --rebuild or supply --osdi FILE.");
    load_osdi(held);
    return "{\"path\":" + json(path) + ",\"sha256\":" + json(hash) + "}";
}
} // namespace

string load_recorded_module(const string& path, const string& expected) {
    File file;
    return record_module(file,path,expected);
}

string load_recorded_modules(const vector<string>& paths) {
    if (paths.empty()) return {};
    if (paths.size() == 1) return load_recorded_module(paths.front());
    // dlopen may return the first handle if a /proc/self/fd/N name is
    // reused. Keep distinct descriptors open until the last load.
    vector<File> files(paths.size());
    string result = "[";
    for (size_t i = 0; i < paths.size(); ++i) {
        if (i) result += ',';
        result += record_module(files[i],paths[i],{});
    }
    return result + "]";
}
#endif
} // namespace mirch
