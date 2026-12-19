// sam.h - SAM text helpers shared by the paired and long-read writers.
#pragma once
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "sw.h"

// SAM stores both SEQ and QUAL in alignment orientation (FLAG 0x10).
static inline void appSamRead(std::string &out, const std::string &seq,
                              const std::string &qual, int flag) {
    if (!(flag & 0x10)) {
        out.append(seq);
        out.push_back('\t');
        out.append(qual);
        return;
    }
    static const std::string bases = "ACGTRYMKBDHVacgtrymkbdhv";
    static const std::string complements = "TGCAYRKMVHDBtgcayrkmvhdb";
    for (auto it = seq.rbegin(); it != seq.rend(); ++it) {
        const auto i = bases.find(*it);
        out.push_back(i == std::string::npos ? *it : complements[i]);
    }
    out.push_back('\t');
    out.append(qual.rbegin(), qual.rend());
}

static inline void appU(std::string &s, uint64_t v) {
    char buf[24];
    int n = 0;
    if (v == 0) buf[n++] = '0';
    else {
        char t[24];
        int m = 0;
        while (v) { t[m++] = char('0' + v % 10); v /= 10; }
        while (m) buf[n++] = t[--m];
    }
    s.append(buf, size_t(n));
}

static inline void appI(std::string &s, int64_t v) {
    if (v < 0) { s.push_back('-'); appU(s, uint64_t(-v)); }
    else appU(s, uint64_t(v));
}

static inline void appCigar(std::string &s, const std::vector<CigarOp> &cig, int flag) {
    char buf[24];
    // Both callers supply operations in input-read order, including soft clips.
    for (size_t i = 0; i < cig.size(); ++i) {
        const CigarOp &o = cig[(flag & 0x10) ? cig.size() - 1 - i : i];
        int n = snprintf(buf, sizeof(buf), "%u%c", o.len, o.op);
        s.append(buf, size_t(n));
    }
}
