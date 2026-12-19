// util.h - small shared helpers.
#pragma once
#include <algorithm>
#include <unistd.h>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

static inline int cpus(int fallback) {
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? int(n) : fallback;
}

static inline uint64_t mixhash64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

static inline uint8_t char2bit(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    case 'U': case 'u': return 3;
    default: return 0;
    }
}

static inline bool charIsN(char c) {
    return !(c == 'A' || c == 'a' || c == 'C' || c == 'c' || c == 'G' || c == 'g' || c == 'T' || c == 't' ||
             c == 'U' || c == 'u');
}

static inline char bit2char(uint8_t b) {
    static const char s[4] = {'A', 'C', 'G', 'T'};
    return s[b & 3];
}
