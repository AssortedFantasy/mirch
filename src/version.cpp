#include "version.hpp"
#include "error.hpp"
#include "cli.hpp"

#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#include <mach-o/dyld.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <bcrypt.h>
#else
#include <dlfcn.h>
#endif
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>

struct evp_md_ctx_st;
struct evp_md_st;

namespace mirch {
std::filesystem::path executable_path(std::error_code& ec) {
#ifdef __APPLE__
    uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    string name(size, '\0');
    if (!size || _NSGetExecutablePath(name.data(), &size) != 0) {
        ec = std::make_error_code(std::errc::no_such_file_or_directory);
        return {};
    }
    return std::filesystem::canonical(name.c_str(), ec);
#elif defined(_WIN32)
    std::wstring path(32768, L'\0');
    DWORD size = GetModuleFileNameW(nullptr, path.data(), static_cast<DWORD>(path.size()));
    if (!size || size == path.size()) {
        ec = std::error_code(GetLastError(), std::system_category());
        return {};
    }
    ec.clear();
    path.resize(size);
    return path;
#else
    return std::filesystem::read_symlink("/proc/self/exe", ec);
#endif
}

namespace {
string hex_digest(const unsigned char (&bytes)[32]) {
    constexpr char hex[] = "0123456789abcdef";
    string result;
    result.reserve(2 * sizeof bytes);
    for (unsigned char c : bytes) {
        result += hex[c >> 4];
        result += hex[c & 15];
    }
    return result;
}

#ifdef __APPLE__
struct Digest {
    CC_SHA256_CTX context;
    Digest() {
        if (CC_SHA256_Init(&context) != 1)
            throw Error("E_HASH", "Cannot initialize SHA-256.");
    }
    void update(std::string_view bytes) {
        while (!bytes.empty()) {
            auto chunk = bytes.substr(0, 65536);
            if (CC_SHA256_Update(&context,chunk.data(),chunk.size()) != 1)
                throw Error("E_HASH", "Cannot update SHA-256.");
            bytes.remove_prefix(chunk.size());
        }
    }
    string finish() {
        unsigned char bytes[CC_SHA256_DIGEST_LENGTH];
        if (CC_SHA256_Final(bytes,&context) != 1)
            throw Error("E_HASH", "Cannot finish SHA-256.");
        return hex_digest(bytes);
    }
};
#elif defined(_WIN32)
struct Digest {
    BCRYPT_ALG_HANDLE algorithm{};
    BCRYPT_HASH_HANDLE hash{};
    Digest() {
        if (BCryptOpenAlgorithmProvider(&algorithm, BCRYPT_SHA256_ALGORITHM, nullptr, 0) < 0)
            throw Error("E_HASH", "Cannot open SHA-256.");
        if (BCryptCreateHash(algorithm, &hash, nullptr, 0, nullptr, 0, 0) < 0) {
            BCryptCloseAlgorithmProvider(algorithm, 0);
            throw Error("E_HASH", "Cannot initialize SHA-256.");
        }
    }
    Digest(const Digest&) = delete;
    Digest& operator=(const Digest&) = delete;
    ~Digest() {
        BCryptDestroyHash(hash);
        BCryptCloseAlgorithmProvider(algorithm, 0);
    }
    void update(std::string_view bytes) {
        while (!bytes.empty()) {
            auto n = static_cast<ULONG>(std::min<size_t>(bytes.size(), 65536));
            auto data = reinterpret_cast<PUCHAR>(const_cast<char*>(bytes.data()));
            if (BCryptHashData(hash, data, n, 0) < 0)
                throw Error("E_HASH", "Cannot update SHA-256.");
            bytes.remove_prefix(n);
        }
    }
    string finish() {
        unsigned char bytes[32];
        if (BCryptFinishHash(hash, bytes, sizeof bytes, 0) < 0)
            throw Error("E_HASH", "Cannot finish SHA-256.");
        return hex_digest(bytes);
    }
};
#else
// Resolve the opaque OpenSSL 3 EVP interface only on a request for a hash.
// A normal solve needs neither libcrypto nor its development headers.
struct Crypto {
    struct Close { void operator()(void* handle) const { dlclose(handle); } };
    std::unique_ptr<void, Close> library{dlopen("libcrypto.so.3", RTLD_NOW | RTLD_LOCAL)};

    template<class T>
    T symbol(const char* name) {
        if (!library) throw Error("E_HASH", "SHA-256 requires the OpenSSL 3 runtime (libcrypto.so.3).");
        auto* address = dlsym(library.get(), name);
        if (!address) throw Error("E_HASH", string("Missing libcrypto.so.3 symbol ") + name);
        return reinterpret_cast<T>(address);
    }

    using Context = evp_md_ctx_st;
    Context* (*create)() = symbol<decltype(create)>("EVP_MD_CTX_new");
    void (*destroy)(Context*) = symbol<decltype(destroy)>("EVP_MD_CTX_free");
    const evp_md_st* (*algorithm)() = symbol<decltype(algorithm)>("EVP_sha256");
    int (*init)(Context*, const evp_md_st*) = symbol<decltype(init)>("EVP_DigestInit");
    int (*update)(Context*, const void*, size_t) = symbol<decltype(update)>("EVP_DigestUpdate");
    int (*finish)(Context*, unsigned char*, unsigned*) = symbol<decltype(finish)>("EVP_DigestFinal_ex");
};

const Crypto& crypto() {
    static const Crypto api;
    return api;
}

struct Digest {
    const Crypto& api = crypto();
    std::unique_ptr<Crypto::Context, decltype(api.destroy)> context{api.create(), api.destroy};
    Digest() {
        if (!context || api.init(context.get(), api.algorithm()) != 1)
            throw Error("E_HASH", "Cannot initialize SHA-256.");
    }
    void update(std::string_view bytes) {
        if (!bytes.empty() && api.update(context.get(), bytes.data(), bytes.size()) != 1)
            throw Error("E_HASH", "Cannot update SHA-256.");
    }
    string finish() {
        unsigned char bytes[32];
        unsigned size;
        if (api.finish(context.get(), bytes, &size) != 1 || size != sizeof bytes)
            throw Error("E_HASH", "Cannot finish SHA-256.");
        return hex_digest(bytes);
    }
};
#endif

const string& executable_hash() {
#if defined(__APPLE__) || defined(_WIN32)
    static const string hash = [] {
        std::error_code ec;
        const auto path = executable_path(ec);
        if (ec) throw Error("E_HASH","Cannot locate this executable.");
        return sha256_file(path.string());
    }();
#else
    // Open the running image directly, even if its pathname has been replaced.
    static const string hash = sha256_file("/proc/self/exe");
#endif
    return hash;
}

#ifndef MIRCH_BUILD_PROFILE
#define MIRCH_BUILD_PROFILE "unknown"
#define MIRCH_COMPILE_ID ""
#endif

#ifdef MIRCH_BSIM4
constexpr bool bsim4 = true;
#else
constexpr bool bsim4 = false;
#endif
#ifdef MIRCH_OSDI
constexpr bool osdi = true;
#else
constexpr bool osdi = false;
#endif
#if defined(__clang__)
constexpr auto compiler = "Clang " __clang_version__;
#elif defined(__GNUC__)
constexpr auto compiler = "GCC " __VERSION__;
#else
constexpr auto compiler = "unknown";
#endif
} // namespace

string sha256(std::string_view content) {
    Digest digest;
    digest.update(content);
    return digest.finish();
}

string sha256_file(const string& path) {
    std::ifstream input(std::filesystem::path(path), std::ios::binary);
    if (!input) throw Error("E_HASH", "Cannot open " + path + " for SHA-256.");
    Digest digest;
    char block[65536];
    while (input.read(block, sizeof block) || input.gcount())
        digest.update({block, static_cast<size_t>(input.gcount())});
    if (input.bad() || !input.eof()) throw Error("E_HASH", "Cannot read " + path + " for SHA-256.");
    return digest.finish();
}

string version_json() {
    std::ostringstream out;
    out << R"({"schema":"mirch.version.v1","name":"Mirch","sha256":)" << json(executable_hash())
        << R"(,"version":)" << json(release_version)
        << R"(,"compiler":)" << json(compiler)
        << R"(,"profile":)" << json(MIRCH_BUILD_PROFILE)
        << R"(,"compile_sha256":)" << json(MIRCH_COMPILE_ID)
        << R"(,"features":["mi","op","dc","ac","tran","hb","stream","reuse","trace","trace_raw","trace_npy","sensitivity","record","bias",)"
        << R"("nodeset","prebias","coupled_inductors","sin","physics_ir","dc_grid","ac_band","stb","pss","pac",)"
        << R"("pnoise","phase_noise","crossing_noise","resistor_pnoise","idt","ddt","nonlinear_charge","nonlinear_flux",)"
        << R"("tf","four","step","global","ac_measure","bdf","trap","seed","mixed_model_imports","spice_components"])"
        << R"(,"models":{"diode":true,"bjt":true,"mos1":true,"bsim4":)" << std::boolalpha << bsim4
        << R"(,"osdi":)" << osdi << "}}";
    return out.str();
}

int version_cli(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--text") argc = 1;
    if (argc != 1 && !(argc == 2 && std::string_view(argv[1]) == "--json")) {
        throw Error("E_OPTION","Expected mirch --version [--json].");
    }
    try {
        if (argc == 2) std::cout << version_json() << '\n';
        else {
            const auto& hash = executable_hash();
            std::cout << "Mirch " << release_version << "  " << compiler << "  " << MIRCH_BUILD_PROFILE << "\nSHA-256  " << hash
                      << "\nModels  diode, BJT, MOS level 1"
                      << "\nBSIM4  " << (bsim4 ? "yes" : "no")
                      << "\nBSIM-CMG and PSP103 via OSDI  " << (osdi ? "yes" : "no") << '\n';
        }
        return std::cout.flush() ? 0 : 1;
    } catch (const Error& e) {
        cli_error(e,argc == 2);
        return 1;
    }
}
} // namespace mirch
