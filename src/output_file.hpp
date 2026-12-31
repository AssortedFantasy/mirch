#pragma once

#include <cstdio>
#include <string>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <sys/stat.h>
#endif

namespace mirch {

// The Windows CRT can ignore the 'x' mode in fopen("wx"). Never open
// an existing file for truncation, even if another writer wins a race.
inline std::FILE* create_output(const std::string& path) {
#ifdef _WIN32
    int fd = _open(path.c_str(), _O_WRONLY | _O_BINARY | _O_CREAT | _O_EXCL | _O_NOINHERIT,
                   _S_IREAD | _S_IWRITE);
    if (fd < 0) return nullptr;
    auto* file = _fdopen(fd,"wb");
    if (!file) {
        _close(fd);
        std::remove(path.c_str());
    }
    return file;
#else
    return std::fopen(path.c_str(),"wbx");
#endif
}

} // namespace mirch
