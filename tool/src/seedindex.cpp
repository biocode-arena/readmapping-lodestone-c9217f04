#include "seedindex.h"

#include <algorithm>
#include <atomic>
#include <cstring>
#include <thread>

#include "util.h"

namespace {
struct Deque {
    std::vector<uint64_t> val;
    std::vector<SeedRec> rec;
    uint32_t mask = 0;
    int head = 0, tail = 0;
    void init(int cap) {
        int n = 1;
        while (n < cap + 2) n <<= 1;
        val.assign(n, 0);
        rec.assign(n, SeedRec{});
        mask = uint32_t(n - 1);
        head = tail = 0;
    }
    bool empty() const { return head == tail; }
    void pushBack(uint64_t v, const SeedRec &r) {
        while (tail != head && val[(tail - 1) & mask] > v) tail = (tail - 1) & mask;
        val[tail & mask] = v;
        rec[tail & mask] = r;
        tail = (tail + 1) & mask;
    }
    void popBefore(uint32_t lo) {
        while (tail != head && rec[head & mask].off < lo) head = (head + 1) & mask;
    }
    uint64_t frontVal() const { return val[head & mask]; }
    const SeedRec &frontRec() const { return rec[head & mask]; }
};
} // namespace

void emitSeedRecs(const uint8_t *code, const uint8_t *isn, uint64_t n, int k, int w, int posbits,
                  std::vector<SeedRec> &out, int stride) {
    if (n < uint64_t(k) || k > 32 || k < 5) return;
    if (w > 1 && n < uint64_t(w)) return;
    const uint64_t kmask = (k >= 32) ? ~0ull : ((1ull << (2 * k)) - 1);
    const int shift = 2 * (k - 1);
    uint64_t fwd = 0, rev = 0;
    int nrun = 0;
    Deque dq;
    dq.init(w > 0 ? w : 2);
    uint64_t lastEmitted = ~0ull;
    for (uint64_t i = 0; i < n; i++) {
        uint8_t b = code[i];
        fwd = ((fwd << 2) | b) & kmask;
        rev = (rev >> 2) | (uint64_t(3 - b) << shift);
        if (isn && isn[i]) nrun++;
        if (i >= uint64_t(k) && isn && isn[i - k]) nrun--;
        if (i + 1 >= uint64_t(k)) {
            uint32_t s = uint32_t(i - k + 1);
            if (nrun != 0) continue;
            SeedRec r;
            uint64_t cf = fwd <= rev ? fwd : rev;
            r.key = mixhash64(cf) >> posbits;
            r.sb = fwd <= rev ? 0u : 1u;
            r.off = s;
            if (w <= 0) {
                if ((r.key & uint64_t(stride - 1)) == 0) {
                    out.push_back(r);
                    lastEmitted = s;
                }
                continue;
            }
            dq.pushBack(r.key, r);
            if (s >= uint32_t(w - 1)) {
                dq.popBefore(s - uint32_t(w - 1));
                if (!dq.empty()) {
                    const SeedRec &fr = dq.frontRec();
                    if (fr.off != lastEmitted) {
                        out.push_back(fr);
                        lastEmitted = fr.off;
                    }
                }
            }
        }
    }
}

void SeedIndex::build(const Reference &r, int kk, int ww, int threads, int stride) {
    ref = &r;
    k = kk;
    w = ww;
    this->stride = stride > 0 ? stride : 1;
    posbits = r.posbits;
    hashbits = 64 - posbits;
    posmask = (1ull << posbits) - 1;
    bucketbits = 18;
    if (bucketbits > hashbits) bucketbits = hashbits;
    const uint32_t nb = 1u << bucketbits;

    struct Chunk { uint64_t lo, hi; };
    std::vector<Chunk> chunks;
    {
        uint64_t target = std::max<uint64_t>(1000000, r.total / (uint64_t(threads) * 16) + 1);
        for (int c = 0; c < r.nContigs(); c++) {
            uint64_t s = r.coff[c], e = s + r.clen[c];
            for (uint64_t p = s; p < e; p += target) chunks.push_back(Chunk{p, std::min(e, p + target)});
        }
    }
    std::vector<std::vector<uint64_t>> parts;
    parts.resize(size_t(threads));
    std::atomic<uint64_t> nextChunk{0};
    const uint64_t pad = uint64_t(k) + uint64_t(w) + 8;

    auto worker = [&](int tid) {
        std::vector<uint8_t> codes, isn;
        std::vector<SeedRec> rs;
        auto &P = parts[tid];
        for (;;) {
            size_t ci = size_t(nextChunk.fetch_add(1));
            if (ci >= chunks.size()) break;
            uint64_t lo = chunks[ci].lo, hi = chunks[ci].hi;
            int c = ref->contigAt(lo);
            uint64_t cs = ref->coff[c], ce = cs + ref->clen[c];
            uint64_t a = std::max(cs, lo > pad ? lo - pad : cs);
            uint64_t b = std::min(ce, hi + pad);
            uint64_t len = b - a;
            codes.resize(len);
            isn.resize(len);
            ref->copyTo(a, len, codes.data());
            for (uint64_t i = 0; i < len; i++) isn[i] = codes[i] == 4 ? 1 : 0;
            rs.clear();
            emitSeedRecs(codes.data(), isn.data(), len, k, w, posbits, rs, this->stride);
            if (P.capacity() - P.size() < rs.size() + 8) {
                // grow geometrically: an exact reserve per chunk would copy the
                // whole per-thread vector once per chunk
                size_t want = std::max(P.size() + rs.size() + 8, P.capacity() * 2 + (1u << 20));
                P.reserve(want);
            }
            for (const SeedRec &sr : rs) {
                uint64_t p = a + sr.off;
                if (p < lo || p >= hi) continue;
                P.push_back((sr.key << posbits) | (p << 1) | sr.sb);
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++) th.emplace_back(worker, t);
    for (auto &x : th) x.join();

    uint64_t n = 0;
    for (auto &P : parts) n += P.size();
    nseeds = n;
    ent.resize(n);

    // Per-thread bucket histograms, then a stable two-level prefix sum so each
    // thread writes a disjoint slice of every bucket.
    std::vector<std::vector<uint32_t>> cntT;
    cntT.resize(size_t(threads));
    {
        std::vector<std::thread> tt;
        auto count = [&](int tid) {
            auto &C = cntT[size_t(tid)];
            C.assign(nb + 1, 0);
            for (uint64_t e : parts[size_t(tid)]) C[uint32_t(e >> (64 - bucketbits))]++;
        };
        for (int t = 0; t < threads; t++) tt.emplace_back(count, t);
        for (auto &x : tt) x.join();
    }
    bucket.assign(nb + 1, 0);
    {
        uint32_t run = 0;
        for (uint32_t b = 0; b < nb; b++) {
            bucket[b] = run;
            for (int t = 0; t < threads; t++) run += cntT[size_t(t)][b];
        }
        bucket[nb] = run;
    }

    {
        std::vector<std::thread> tt;
        auto gather = [&](int tid) {
            std::vector<uint32_t> cur(nb);
            for (uint32_t b = 0; b < nb; b++) {
                uint32_t s = bucket[b];
                for (int t = 0; t < tid; t++) s += cntT[size_t(t)][b];
                cur[b] = s;
            }
            auto &P = parts[size_t(tid)];
            for (uint64_t e : P) {
                uint32_t b = uint32_t(e >> (64 - bucketbits));
                ent[cur[b]++] = e;
            }
        };
        for (int t = 0; t < threads; t++) tt.emplace_back(gather, t);
        for (auto &x : tt) x.join();
    }
    {
        std::atomic<uint32_t> nextb{0};
        auto sortb = [&]() {
            for (;;) {
                uint32_t b = nextb.fetch_add(32);
                if (b >= nb) break;
                uint32_t e = std::min(nb, b + 32);
                for (uint32_t x = b; x < e; x++) {
                    uint32_t lo = bucket[x], hi = bucket[x + 1];
                    if (hi - lo > 1) std::sort(ent.begin() + lo, ent.begin() + hi);
                }
            }
        };
        std::vector<std::thread> tt;
        for (int t = 0; t < threads; t++) tt.emplace_back(sortb);
        for (auto &x : tt) x.join();
    }
    for (auto &P : parts) std::vector<uint64_t>().swap(P);
}
