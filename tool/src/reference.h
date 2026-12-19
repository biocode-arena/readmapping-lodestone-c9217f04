// reference.h - the reference genome: 2-bit packed sequence, contig table.
#pragma once
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

#include "util.h"

class Reference {
public:
    std::vector<std::string> names;
    std::vector<uint64_t> coff; // global start offset of each contig
    std::vector<uint64_t> clen; // length of each contig
    std::vector<uint8_t> seq_; // one base per byte: 0..3, or 4 for N
    uint64_t total = 0;
    int posbits = 24; // bits used for a position inside an index key

    bool load(const char *path);

    void seqGrow(size_t n) {
        if (seq_.size() < n) seq_.resize(n, 0);
    }
    void markRange(uint64_t start, const char *seq, size_t n) {
        for (size_t i = 0; i < n; i++)
            seq_[start + i] = charIsN(seq[i]) ? uint8_t(4) : char2bit(seq[i]);
    }
    // Copy `len` packed bases (4 for N) starting at a global position.
    void copyTo(uint64_t pos, uint64_t len, uint8_t *dst) const {
        std::memcpy(dst, seq_.data() + pos, size_t(len));
    }

    inline uint8_t base(uint64_t pos) const { return seq_[pos] & 3u; }
    inline bool isN(uint64_t pos) const { return seq_[pos] == 4; }
    inline int contigAt(uint64_t pos) const {
        auto it = std::upper_bound(coff.begin(), coff.end(), pos);
        return int(it - coff.begin()) - 1;
    }
    uint64_t contigStart(int c) const { return coff[c]; }
    uint64_t contigEnd(int c) const { return coff[c] + clen[c]; }
    int nContigs() const { return int(clen.size()); }


    void extractStr(uint64_t pos, uint64_t len, std::string &out) const {
        out.resize(len);
        for (uint64_t i = 0; i < len; i++) out[i] = isN(pos + i) ? 'N' : bit2char(base(pos + i));
    }
};
