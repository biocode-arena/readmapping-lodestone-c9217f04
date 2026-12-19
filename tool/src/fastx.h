// fastx.h - FASTA and FASTQ readers on top of the inflate stream.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "fastgz.h"

// Streaming FASTQ parser: bytes go in, records come out.
class FastqParser {
public:
    struct Record {
        std::string name; // without the leading '@'
        std::string seq;
        std::string qual;
    };

    void push(const char *data, size_t n);

    bool ready() const { return out_ < recs_.size(); }
    const Record &front() const { return recs_[out_]; }
    void pop() { out_++; }
    // Move the next record out and reclaim storage when the queue drains.
    bool next(Record &r);
    void maybeCompact() {
        if (out_ > 4096 && out_ * 2 >= recs_.size()) {
            recs_.erase(recs_.begin(), recs_.begin() + out_);
            out_ = 0;
        }
    }
    uint64_t nRecords() const { return total_; }

private:
    std::string buf_;
    std::vector<Record> recs_;
    size_t out_ = 0;
    uint64_t total_ = 0;
    bool parseOne();
};

bool readFastqFile(const char *path, FastqParser &parser, bool &ok);

// Reads the whole (optionally gzipped) FASTA into a callback per record.
bool fastaEach(const char *path, void (*fn)(const char *name, const char *seq, size_t n, void *ctx),
               void *ctx);
