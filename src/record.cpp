#include "record.hpp"
#include "error.hpp"
#include "stamp.hpp"
#include "cli.hpp"
#include "version.hpp"
#include <iomanip>
#include <sstream>
#ifdef MIRCH_OSDI
#include <fcntl.h>
#include <unistd.h>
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
    auto array = [&](const char* name, const vector<string>& a) {
        out << ",\"" << name << "\":[";
        for (size_t i=0; i<a.size(); ++i) out << (i ? "," : "") << json(a[i]);
        out << ']';
    };
    array("races",race_names);
    if (!analysis.empty()) array("analysis",analysis);
    if (request.profile) out << ",\"profile\":true";
    if (!request.trace_probes.empty()) {
        vector<string> probes;
        for (int i : request.trace_probes) probes.push_back(bound.circuit().queries.at(i).name);
        array("trace_probes",probes);
    }
    if (request.trace_to != infinity)
        out << ",\"trace_window\":[" << request.trace_from << ',' << request.trace_to << ']';
    array("asks",spec.asks);
    vector<string> overrides;
    for (const auto& [key,value] : spec.overrides) overrides.push_back(key+"="+value);
    array("overrides",overrides);
    out << "},\"experiment\":";
    inspect_experiment(bound.circuit(),out,bound.design());
    out << "}}";
    return out.str();
}

#ifdef MIRCH_OSDI
// Pin the inode for both operations. A later atomic replacement of the
// pathname, even between stream rows, must not relabel the mapped model.
string load_recorded_module(const string& path, const string& expected) {
    struct File {
        int fd;
        ~File() { if (fd >= 0) close(fd); }
    } file{open(path.c_str(),O_RDONLY | O_CLOEXEC)};
    if (file.fd < 0) throw Error("E_OSDI","Cannot open trusted module " + path);
    const string held = "/proc/self/fd/" + std::to_string(file.fd);
    auto hash = sha256_file(held);
    if (!expected.empty() && hash != expected)
        throw Error("E_OSDI", "Unexpected installed module SHA-256 at " + path +
                    ". Rebuild with python3 tools/models.py --rebuild or supply --osdi FILE.");
    load_osdi(held);
    return "{\"path\":" + json(path) + ",\"sha256\":" + json(hash) + "}";
}
#endif
} // namespace mirch
