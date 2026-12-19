// seedindex.h - minimizer index over the reference.
#pragma once
#include <cstdint>
#include <vector>

#include "reference.h"

// A selected minimizer: its offset in the sequence plus the hash keys of the
// forward and reverse-complement forms of the underlying k-mer.
struct SeedRec {
    uint64_t key; // canonical k-mer hash, already shifted into the high bits
    uint32_t off; // offset of the k-mer in the sequence
    uint32_t sb;  // 1 when the reverse complement was the canonical form
};

// Sampling of k-mer positions: w>0 selects minimizers over a window of w k-mers,
// w==0 selects every k-mer whose hash is 0 modulo `stride`.
void emitSeedRecs(const uint8_t *code, const uint8_t *isn, uint64_t n, int k, int w, int posbits,
                  std::vector<SeedRec> &out, int stride = 1);

class SeedIndex {
public:
    const Reference *ref = nullptr;
    int k = 20;
    int w = 11;   // 0 => modulo sampling with `stride`
    int stride = 1;
    int posbits = 24;
    int hashbits = 40;
    uint64_t posmask = 0;
    int bucketbits = 18;
    uint32_t maxhits = 1u << 30;
    std::vector<uint64_t> ent;   // sorted (key | pos)
    std::vector<uint32_t> bucket; // begin offset per bucket, size 2^bucketbits + 1
    uint64_t nseeds = 0;

    void build(const Reference &r, int kk, int ww, int threads, int stride = 1);

    // Entries whose high bits equal key: [lo,hi).
    inline void lookup(uint64_t key, uint32_t &lo, uint32_t &hi) const {
        uint64_t a = key << posbits;
        uint32_t b = uint32_t(a >> (64 - bucketbits));
        lo = bucket[b];
        hi = bucket[b + 1];
        const uint64_t *p = ent.data();
        uint32_t l = lo, r = hi;
        while (l < r) {
            uint32_t m = (l + r) >> 1;
            if (p[m] < a) l = m + 1; else r = m;
        }
        lo = l;
        uint64_t z = a + (1ull << posbits);
        r = hi;
        while (l < r) {
            uint32_t m = (l + r) >> 1;
            if (p[m] < z) l = m + 1; else r = m;
        }
        hi = l;
    }
    inline uint64_t posOf(uint64_t e) const { return (e & posmask) >> 1; }
    inline uint32_t sbOf(uint64_t e) const { return uint32_t(e & 1); }
};
