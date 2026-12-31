#include "trace.hpp"
#include "simulate.hpp"
#include "physics_models.hpp"
#include "error.hpp"
#include <algorithm>
#include <bit>
#include <cerrno>
#include <cctype>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <ctime>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <process.h>
#include <atomic>
#endif
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_set>

namespace mirch {
namespace {
constexpr int width = 20; // decimal digits for an unsigned 64-bit count

string lowercase(string s) {
    for (char& ch : s) ch = char(std::tolower(static_cast<unsigned char>(ch)));
    return s;
}

string csv_field(const string& name) {
    if (name.find_first_of(",\"\r\n") == string::npos) return name;
    string s = "\"";
    for (auto ch : name) {
        if (ch == '"') s += ch;
        s += ch;
    }
    return s + '"';
}

string numpy_field(const string& name) {
    string s = "('";
    for (unsigned char ch : name) {
        if (ch < 32 || ch == 127) throw Error("E_TRACE","Control character in NumPy field name.");
        if (ch == '\'' || ch == '\\') s += '\\';
        s += char(ch);
    }
    return s + (std::endian::native == std::endian::little ? "', '<f8'), " : "', '>f8'), ");
}

// Emit an unaligned structured record, one double per field. The header
// length is always little endian even when the payload is big endian.
string numpy_header(string fields, long& position) {
    bool utf8 = std::ranges::any_of(fields,[](unsigned char c){ return c >= 128; });
    string h = "{'descr': [" + fields + "], 'fortran_order': False, 'shape': (";
    const auto offset = h.size();
    h += string(width,' ') + ",), }";
    const int version = utf8 ? 3 : h.size()+64 > 65535 ? 2 : 1;
    const int bytes = version == 1 ? 2 : 4;
    position = 8 + bytes + offset;
    h += string(63 - (8 + bytes + h.size()) % 64, ' ') + '\n';
    if (h.size() > 0xffffffffu) throw Error("E_TRACE","NumPy header too large. Select fewer probes.");
    string prefix = "\x93NUMPY";
    prefix += char(version);
    prefix += '\0';
    for (int i=0; i<bytes; ++i) prefix += char(h.size() >> (8*i));
    return prefix + h;
}

string raw_header(const string& fields, size_t columns, long& position) {
    auto now = std::time(nullptr);
    std::tm utc{};
    char date[64]{};
#ifdef _WIN32
    if (gmtime_s(&utc,&now)==0) std::strftime(date,sizeof(date),"%a %b %d %H:%M:%S %Y",&utc);
#else
    if (gmtime_r(&now,&utc)) std::strftime(date,sizeof(date),"%a %b %e %T %Y",&utc);
#endif
    string h = string("Title: Mirch transient\nDate: ") + date +
               "\nPlotname: Transient Analysis\nFlags: real\nNo. Variables: " +
               std::to_string(columns) + "\nNo. Points: ";
    position = h.size();
    return h + string(width,' ') + "\nVariables:\n" + fields + "Binary:\n";
}

string header(const Circuit& c, const Request& req, TraceFormat format, long& position) {
    string fields;
    std::unordered_set<string> names;
    size_t columns = 0;
    auto add = [&](const string& name, const string& raw, const char* type) {
        if (format == TraceFormat::Csv) {
            if (columns) fields += ',';
            fields += csv_field(name);
        } else {
            if (!names.insert(format == TraceFormat::Raw ? lowercase(raw) : name).second)
                throw Error("E_TRACE","Duplicate trace column " + name + ". Select distinct probes.");
            if (format == TraceFormat::Npy) fields += numpy_field(name);
            else {
                string line = "\t" + std::to_string(columns) + "\t" + raw + "\t" + type + "\n";
                // ngspice reads variable descriptions through a 512-byte line buffer.
                if (line.size() >= 512 || raw.find_first_of(" \t\n\r\v\f") != string::npos)
                    throw Error("E_TRACE","Invalid SPICE raw variable " + raw + ". Use a short probe name or .npy.");
                fields += line;
            }
        }
        ++columns;
    };
    add("time","time","time");
    if (req.trace_probes.empty()) {
        vector<bool> temperature;
        if (format == TraceFormat::Raw) {
            temperature.resize(c.nodes);
            for (const auto& d : c.devices) if (d.physics_start >= 0 && thermal_sink_pin(d) >= 0)
                temperature.at(d.physics_start) = true;
        }
        for (int i=0; i<c.size(); ++i) {
            const auto& name = c.names.at(i);
            if (i >= c.nodes) add(name,name,"current");
            else if (!temperature.empty() && temperature[i])
                add(name,"delta_t(" + name + ")","temperature");
            else {
                string v = "v(" + name + ")";
                add(v,v,"voltage");
            }
        }
    } else {
        for (int i : req.trace_probes) {
            const auto& q = c.queries.at(i);
            string label = q.name + "[" + q.signal_unit() + "]";
            if (q.power) add(label,"p(" + q.name + ")","power");
            else if (q.current) add(label,"i(" + q.name + ")","current");
            else if (q.thermal) add(label,"delta_t(" + q.name + ")","temperature");
            else add(label,"v(" + q.name + ")","voltage");
        }
    }
    if (format == TraceFormat::Npy) return numpy_header(std::move(fields),position);
    if (format == TraceFormat::Raw) return raw_header(fields,columns,position);
    return fields + '\n';
}
} // namespace

TraceFormat trace_format(const string& path) {
    const auto ext = path.size() >= 4 ? lowercase(path.substr(path.size()-4)) : "";
    if (ext == ".raw") return TraceFormat::Raw;
    if (ext == ".npy") return TraceFormat::Npy;
    return TraceFormat::Csv;
}

TraceFile::TraceFile(const Circuit& c, const Request& req)
    : circuit(c), request(req), format(trace_format(req.trace)) {
    const auto& path = req.trace;
    const size_t columns = req.trace_probes.empty() ? c.names.size() : req.trace_probes.size();
    if (req.trace_sink) {
        if (!req.trace_probes.empty() || !c.voltage_origin.empty()) buffer.resize(columns);
        return;
    }
    if (path.empty()) return;
#ifdef _WIN32
    // MSVCRT does not implement fopen("wx"). _O_EXCL protects both CSV
    // and scratch creation, and CRT rename will never replace a target.
    auto create = [&](const string& name) {
        return _open(name.c_str(), _O_WRONLY | _O_BINARY | _O_CREAT | _O_EXCL | _O_NOINHERIT,
                     _S_IREAD | _S_IWRITE);
    };
    int fd = -1;
    if (format == TraceFormat::Csv) fd = create(path);
    else {
        if (!_access(path.c_str(),0)) throw Error("E_IO",path + " already exists");
        static std::atomic<unsigned> serial{};
        auto prefix = path.substr(0,path.find_last_of("/\\")+1) +
                      ".mirch-trace-" + std::to_string(_getpid()) + "-";
        for (int i=0; i<128; ++i) {
            string name = prefix + std::to_string(serial++);
            fd = create(name);
            if (fd >= 0) { temporary.path.swap(name); break; }
            if (errno != EEXIST) break;
        }
        buffer.resize(1 + columns);
    }
    if (fd >= 0) {
        file.reset(_fdopen(fd,"wb"));
        if (!file) _close(fd);
    }
#else
    if (format == TraceFormat::Csv) file.reset(std::fopen(path.c_str(),"wx"));
    else {
        static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
        // Fail early if the target exists, including a dangling symlink.
        // link() at commit is the definitive, race-free no-clobber check.
        struct stat info{};
        if (!lstat(path.c_str(),&info)) throw Error("E_IO",path + " already exists");
        string pattern = path.substr(0,path.find_last_of('/')+1) + ".mirch-trace-XXXXXX";
        int fd = mkstemp(pattern.data());
        if (fd >= 0) {
            temporary.path.swap(pattern);
            file.reset(fdopen(fd,"wb"));
            if (!file) close(fd);
        }
        buffer.resize(1 + columns);
    }
#endif
    if (!file) throw Error("E_IO",path + " " + std::strerror(errno));
    const auto h = header(c,req,format,count_position);
    if (std::fwrite(h.data(),1,h.size(),file.get()) != h.size() || std::ferror(file.get()))
        throw Error("E_IO","Writing " + path + " failed");
}

void TraceFile::row(double t, const Vec& x) {
    if (t < request.trace_from || t > request.trace_to) return;
    auto f = file.get();
    if (request.trace_sink && buffer.empty()) {
        request.trace_sink(t,x);
        return;
    }
    if (f && format == TraceFormat::Csv) {
        std::fprintf(f,"%.17g",t);
        if (request.trace_probes.empty()) {
            for (int i=0; i<int(x.size()); ++i) std::fprintf(f,",%.17g",x[i]+circuit.offset(i));
        } else {
            for (int i : request.trace_probes) std::fprintf(f,",%.17g",x[i]);
        }
        std::fputc('\n',f);
        if (!std::ferror(f)) return;
    } else {
        if (format == TraceFormat::Raw && count == INT_MAX)
            throw Error("E_TRACE","SPICE raw point count exceeded. Use .npy or --trace-window.");
        size_t j = 0;
        if (f) buffer[j++] = t;
        if (request.trace_probes.empty()) {
            if (buffer.size() != x.size()+j) throw Error("E_TRACE","Trace state size changed.");
            for (int i=0; i<int(x.size()); ++i) buffer[j++] = x[i]+circuit.offset(i);
        } else {
            for (int i : request.trace_probes) buffer[j++] = x[i];
        }
        if (request.trace_sink) {
            request.trace_sink(t,buffer);
            return;
        }
        ++count;
        if (std::fwrite(buffer.data(),sizeof(double),buffer.size(),f) == buffer.size() && !std::ferror(f)) return;
    }
    throw Error("E_IO","Writing " + request.trace + " failed");
}

void TraceFile::finish() {
    if (!file) return;
    const auto& path = request.trace;
    if (format != TraceFormat::Csv &&
        (std::fseek(file.get(),count_position,SEEK_SET) ||
         std::fprintf(file.get(),"%*zu",width,count) != width || std::ferror(file.get())))
        throw Error("E_IO","Finalizing " + path + " failed");
    if (std::fclose(file.release())) throw Error("E_IO","Closing " + path + " failed");
    if (temporary.path.empty()) return;
#ifdef _WIN32
    if (std::rename(temporary.path.c_str(),path.c_str()) == 0) {
        temporary.path.clear();
        return;
    }
#else
    if (link(temporary.path.c_str(),path.c_str()) == 0) return;
#endif
    throw Error("E_IO","Publishing " + path + " failed, " + std::strerror(errno));
}
} // namespace mirch
