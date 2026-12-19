#include "fastgz.h"

#include <cstring>

namespace fgz {

Inflate::Inflate()
    : f_(nullptr), bufn_(0), bufi_(0), npush_(0), bitbuf_(0), bitcnt_(0), eof_(false), bad_(false),
      sink_(nullptr), ctx_(nullptr) {
    push_[0] = 0;
    for (int i = 0; i < 32; i++) hist_[i] = 0;
    histi_ = 0;
}

bool Inflate::open(const char *path) {
    f_ = fopen(path, "rb");
    if (!f_) { bad_ = true; return false; }
    bufn_ = bufi_ = 0;
    npush_ = 0;
    eof_ = false;
    histi_ = 0;
    return true;
}

void Inflate::close() {
    if (f_) fclose(f_);
    f_ = nullptr;
}

int Inflate::getByte() {
    if (npush_ > 0) {
        int v = push_[--npush_];
        hist_[histi_ & 31] = uint8_t(v);
        histi_++;
        return v;
    }
    if (bufi_ >= bufn_) {
        if (eof_) return -1;
        bufn_ = fread(buf_, 1, sizeof(buf_), f_);
        bufi_ = 0;
        if (bufn_ == 0) { eof_ = true; return -1; }
    }
    int v = buf_[bufi_++];
    hist_[histi_ & 31] = uint8_t(v);
    histi_++;
    return v;
}

void Inflate::rewindBytes(int n) {
    // Push the last n fetched bytes back so they are read again, oldest first.
    for (int j = 0; j < n; j++) push_[npush_++] = hist_[uint64_t(histi_ - 1 - j) & 31];
}

int Inflate::bits(int need) {
    while (bitcnt_ < need) {
        int b = getByte();
        if (b < 0) { bad_ = true; return 0; }
        bitbuf_ |= uint32_t(b) << bitcnt_;
        bitcnt_ += 8;
    }
    uint32_t v = bitbuf_ & ((need == 32) ? 0xFFFFFFFFu : ((1u << need) - 1u));
    bitbuf_ >>= need;
    bitcnt_ -= need;
    return int(v);
}

bool Inflate::decodeSymbol(const Huff &h, uint32_t &sym) {
    int code = 0, first = 0;
    for (int len = 1; len <= 15; len++) {
        code = (code << 1) | bits(1);
        if (bad_) return false;
        uint32_t count = h.count[len];
        if (uint32_t(code) - uint32_t(first) < count) {
            sym = h.symbol[h.off[len] + (uint32_t(code) - uint32_t(first))];
            return true;
        }
        first = (first + int(count)) << 1;
    }
    bad_ = true;
    return false;
}

void Inflate::buildFixed() {
    uint16_t lens[288];
    for (int i = 0; i < 144; i++) lens[i] = 8;
    for (int i = 144; i < 256; i++) lens[i] = 9;
    for (int i = 256; i < 280; i++) lens[i] = 7;
    for (int i = 280; i < 288; i++) lens[i] = 8;
    uint32_t next[16] = {0};
    memset(&litlen_, 0, sizeof(litlen_));
    for (int i = 0; i < 288; i++) litlen_.count[lens[i]]++;
    uint32_t tot = 0;
    for (int len = 1; len <= 15; len++) { litlen_.off[len] = tot; tot += litlen_.count[len]; }
    for (int len = 1; len <= 15; len++) next[len] = litlen_.off[len];
    for (int i = 0; i < 288; i++) litlen_.symbol[next[lens[i]]++] = uint16_t(i);

    memset(&distlen_, 0, sizeof(distlen_));
    for (int i = 0; i < 30; i++) distlen_.count[5]++;
    tot = 0;
    for (int len = 1; len <= 15; len++) { distlen_.off[len] = tot; tot += distlen_.count[len]; }
    for (int len = 1; len <= 15; len++) next[len] = distlen_.off[len];
    for (int i = 0; i < 30; i++) distlen_.symbol[next[5]++] = uint16_t(i);
}

bool Inflate::buildDynamic() {
    static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    int hlit = bits(5) + 257;
    int hdist = bits(5) + 1;
    int hclen = bits(4) + 4;
    if (hlit > 288 || hdist > 32 || bad_) { bad_ = true; return false; }
    uint8_t clen[19] = {0};
    for (int i = 0; i < hclen; i++) clen[order[i]] = uint8_t(bits(3));
    Huff codeh{};
    for (int i = 0; i < 19; i++) codeh.count[clen[i]]++;
    codeh.count[0] = 0;
    uint32_t tot = 0;
    uint32_t next[16] = {0};
    for (int len = 1; len <= 15; len++) { codeh.off[len] = tot; tot += codeh.count[len]; }
    for (int len = 1; len <= 15; len++) next[len] = codeh.off[len];
    for (int i = 0; i < 19; i++) if (clen[i]) codeh.symbol[next[clen[i]]++] = uint16_t(i);

    static const int kMaxSym[3] = {16, 18, 19};
    uint16_t lens[288 + 32];
    int i = 0;
    int limit = hlit + hdist;
    while (i < limit) {
        uint32_t sym = 0;
        if (!decodeSymbol(codeh, sym)) return false;
        if (sym < 16) {
            lens[i++] = uint16_t(sym);
        } else if (sym == 16) {
            if (i == 0) { bad_ = true; return false; }
            int rep = 3 + bits(2);
            uint16_t prev = lens[i - 1];
            if (i + rep > limit) { bad_ = true; return false; }
            while (rep--) lens[i++] = prev;
        } else if (sym == 17) {
            int rep = 3 + bits(3);
            if (i + rep > limit) { bad_ = true; return false; }
            while (rep--) lens[i++] = 0;
        } else {
            int rep = 11 + bits(7);
            if (i + rep > limit) { bad_ = true; return false; }
            while (rep--) lens[i++] = 0;
        }
    }
    (void)kMaxSym;
    auto build = [&](const uint16_t *lp, int n, Huff &h) {
        memset(&h, 0, sizeof(h));
        for (int k = 0; k < n; k++) h.count[lp[k]]++;
        h.count[0] = 0;
        uint32_t t = 0;
        uint32_t nx[16] = {0};
        for (int len = 1; len <= 15; len++) { h.off[len] = t; t += h.count[len]; }
        for (int len = 1; len <= 15; len++) nx[len] = h.off[len];
        for (int k = 0; k < n; k++) if (lp[k]) h.symbol[nx[lp[k]]++] = uint16_t(k);
    };
    build(lens, hlit, litlen_);
    build(lens + hlit, hdist, distlen_);
    if (litlen_.count[0] == uint32_t(hlit)) { bad_ = true; return false; } // incomplete code
    return true;
}

static const uint16_t LEN_BASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
                                      35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t LEN_EXTRA[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
                                      3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const uint16_t DIST_BASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
                                       257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145,
                                       8193, 12289, 16385, 24577};
static const uint8_t DIST_EXTRA[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
                                       7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

bool Inflate::emit(size_t keep) {
    if (window_.size() <= keep) return true;
    size_t n = window_.size() - keep;
    if (!sink_(window_.data(), n, ctx_)) return false;
    std::memmove(window_.data(), window_.data() + n, keep);
    window_.resize(keep);
    return true;
}

bool Inflate::block(const Huff &lit, const Huff &dist) {
    for (;;) {
        uint32_t sym = 0;
        if (!decodeSymbol(lit, sym)) return false;
        if (sym < 256) {
            window_.push_back(char(sym));
            if (window_.size() >= 65536 + 288) {
                if (!emit(32768)) return false;
            }
        } else if (sym == 256) {
            return true;
        } else {
            sym -= 257;
            if (sym >= 29) { bad_ = true; return false; }
            uint32_t len = uint32_t(LEN_BASE[sym]) + uint32_t(bits(LEN_EXTRA[sym]));
            uint32_t dsym = 0;
            if (!decodeSymbol(dist, dsym)) return false;
            if (dsym >= 30) { bad_ = true; return false; }
            uint32_t d = uint32_t(DIST_BASE[dsym]) + uint32_t(bits(DIST_EXTRA[dsym]));
            if (d > window_.size()) { bad_ = true; return false; }
            if (window_.size() + len > 65536 + 288 && !emit(32768)) return false;
            if (d > window_.size()) { bad_ = true; return false; }
            size_t from = window_.size() - d;
            size_t base = window_.size();
            window_.resize(base + len);
            char *dst = window_.data() + base;
            const char *src = window_.data() + from;
            if (d >= len) {
                std::memcpy(dst, src, len);
            } else {
                for (uint32_t k = 0; k < len; k++) dst[k] = src[k];
            }
        }
    }
}

bool Inflate::inflateMember() {
    for (;;) {
        int fin = bits(1);
        int type = bits(2);
        if (bad_) return false;
        if (type == 0) {
            bitbuf_ = 0;
            bitcnt_ = 0;
            int lo = getByte(), hi = getByte(), llo = getByte(), lhi = getByte();
            if ((lo | hi | llo | lhi) < 0) { bad_ = true; return false; }
            uint32_t l = uint32_t(lo) | (uint32_t(hi) << 8);
            uint32_t c = uint32_t(llo) | (uint32_t(lhi) << 8);
            if ((l ^ c) != 0xFFFFu) { bad_ = true; return false; }
            for (uint32_t i = 0; i < l; i++) {
                int b = getByte();
                if (b < 0) { bad_ = true; return false; }
                window_.push_back(char(b));
                if (window_.size() >= 65536 + 288 && !emit(32768)) return false;
            }
        } else if (type == 1) {
            buildFixed();
            if (!block(litlen_, distlen_)) return false;
        } else if (type == 2) {
            if (!buildDynamic()) return false;
            if (!block(litlen_, distlen_)) return false;
        } else {
            bad_ = true;
            return false;
        }
        if (fin) break;
    }
    return true;
}

bool Inflate::skipGzipHeader() {
    int i0 = getByte();
    if (i0 < 0) return false; // clean end of file
    int i1 = getByte();
    if (i0 != 0x1f || i1 != 0x8b) { bad_ = true; return false; }
    int cm = getByte(), flg = getByte();
    for (int k = 0; k < 6; k++) getByte(); // MTIME, XFL, OS
    if ((cm & 0x0f) != 8) { bad_ = true; return false; }
    if (flg & 0x04) { // FEXTRA
        int lo = getByte(), hi = getByte();
        int x = lo | (hi << 8);
        for (int k = 0; k < x; k++) getByte();
    }
    auto zstr = [&]() {
        int b;
        while ((b = getByte()) > 0) {}
    };
    if (flg & 0x08) zstr(); // FNAME
    if (flg & 0x10) zstr(); // FCOMMENT
    if (flg & 0x02) { getByte(); getByte(); } // FHCRC
    return !bad_;
}

bool Inflate::file(const char *path, Sink sink, void *ctx) {
    bad_ = false;
    sink_ = sink;
    ctx_ = ctx;
    bitbuf_ = 0;
    bitcnt_ = 0;
    window_.clear();
    window_.reserve(65536 + 512);
    if (!open(path)) return false;
    int first = getByte();
    if (first < 0) { close(); return true; } // empty file
    int second = getByte();
    rewindBytes(2);
    bool gzip = (first == 0x1f && second == 0x8b);
    bool zlibh = !gzip && second >= 0 && (first & 0x0f) == 0x08 && (((first << 8) | second) % 31) == 0;
    // Plain (uncompressed) FASTA/FASTQ: pass the bytes straight through.  A
    // sequence line or header cannot start with a gzip or zlib magic byte pair.
    bool plain = !gzip && !zlibh && (first == '@' || first == '>' || first == '+' ||
                                     first == 'A' || first == 'C' || first == 'G' ||
                                     first == 'T' || first == 'U' || first == 'N' ||
                                     first == 'a' || first == 'c' || first == 'g' ||
                                     first == 't' || first == 'n');
    if (plain) {
        if (fseek(f_, 0, SEEK_SET) != 0) { fclose(f_); f_ = nullptr; bad_ = true; return false; }
        npush_ = 0;
        char buf[1 << 16];
        size_t got;
        while ((got = fread(buf, 1, sizeof(buf), f_)) > 0) {
            if (!sink(buf, got, ctx)) break;
        }
        fclose(f_);
        f_ = nullptr;
        return true;
    }
    bool ok = true;
    long members = 0;
    for (;;) {
        if (gzip) {
            if (!skipGzipHeader()) { ok = (members > 0) && !bad_; break; }
        } else if (zlibh) {
            bits(8);
            bits(8);
            zlibh = false;
        }
        bitbuf_ = 0;
        bitcnt_ = 0;
        if (!inflateMember()) { ok = false; break; }
        members++;
        // Give back whole bytes that were fetched but not consumed.
        int spare = bitcnt_ >> 3;
        bitcnt_ &= 7;
        bitbuf_ &= (1u << bitcnt_) - 1u;
        if (spare > 0) rewindBytes(spare);
        if (!emit(0)) { ok = false; break; }
        if (!gzip) break;
        for (int k = 0; k < 8; k++) { // CRC32 + ISIZE
            if (getByte() < 0) break;
        }
        if (bad_) { ok = false; break; }
        int p3 = getByte();
        if (p3 < 0) break;
        int p4 = getByte();
        rewindBytes(2);
        if (p3 == 0x1f && p4 == 0x8b) continue;
        break;
    }
    close();
    return ok;
}

bool readFile(const char *path, std::string &out) {
    FILE *f = fopen(path, "rb");
    if (!f) return false;
    char buf[1 << 20];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) out.append(buf, got);
    fclose(f);
    return true;
}

} // namespace fgz
