// fastgz.h - DEFLATE (RFC 1951) / gzip (RFC 1952) / zlib (RFC 1950) decoder.
//
// Original implementation: canonical Huffman decoding with per-length code
// ranges and a bit-by-bit walk, a 32 KiB retained match history and a streaming
// sink.  Supports concatenated gzip members so that bgzip-style input works too.
#pragma once
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace fgz {

using Sink = bool (*)(const char *data, size_t n, void *ctx);

class Inflate {
public:
    Inflate();

    // Decompress a gzip/zlib/raw-deflate file, streaming decoded bytes to sink.
    // Returns false when the stream is truncated or malformed.
    bool file(const char *path, Sink sink, void *ctx);

    bool bad() const { return bad_; }

private:
    struct Huff {
        uint32_t count[16] = {0};
        uint32_t off[16] = {0};
        uint16_t symbol[320] = {0};
    };

    bool open(const char *path);
    void close();
    int getByte();
    void rewindBytes(int n);
    int bits(int need);
    bool decodeSymbol(const Huff &h, uint32_t &sym);
    bool buildDynamic();
    void buildFixed();
    bool block(const Huff &lit, const Huff &dist);
    bool emit(size_t keep);
    bool inflateMember();
    bool skipGzipHeader();

    FILE *f_;
    uint8_t buf_[1 << 16];
    size_t bufn_, bufi_;
    uint8_t push_[32];
    int npush_;
    uint8_t hist_[32];
    uint64_t histi_;
    uint32_t bitbuf_;
    int bitcnt_;
    bool eof_;
    bool bad_;
    Sink sink_;
    void *ctx_;
    std::vector<char> window_;
    Huff litlen_, distlen_;
};

bool readFile(const char *path, std::string &out);

} // namespace fgz
