#include "version.hpp"
#include "mirch.hpp"
#include <cassert>

int main() {
    using namespace mirch;
    assert(sha256({}) == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    assert(sha256({"a\0b", 3}) == "59b271ae1bbcb1d31d41929817f4b16fb439eb4f31520b5ad1d5ce98920a7138");
    for (const auto* path : {"", "."}) {
        try {
            sha256_file(path);
            assert(false && "open or read error treated as a successful hash");
        } catch (const Error& e) {
            assert(e.code == "E_HASH");
        }
    }
}
