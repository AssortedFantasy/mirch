#pragma once

#include <string_view>

namespace mirch {
// Width of the first Unicode scalar in a nonempty byte string, or zero.
inline size_t utf8_width(std::string_view text) {
    unsigned char first = text.front();
    if (first < 0x80) return 1;
    if (first < 0xc2 || first > 0xf4) return 0;
    size_t n = first < 0xe0 ? 2 : first < 0xf0 ? 3 : 4;
    if (text.size() < n) return 0;
    for (size_t i = 1; i < n; ++i)
        if ((text[i] & 0xc0) != 0x80) return 0;
    // Exclude overlong encodings, surrogates and values above U+10FFFF.
    unsigned char second = text[1];
    if ((first == 0xe0 && second < 0xa0) || (first == 0xed && second >= 0xa0) ||
        (first == 0xf0 && second < 0x90) || (first == 0xf4 && second >= 0x90)) return 0;
    return n;
}

inline bool valid_utf8(std::string_view text) {
    while (!text.empty()) {
        auto n = utf8_width(text);
        if (!n) return false;
        text.remove_prefix(n);
    }
    return true;
}
} // namespace mirch
