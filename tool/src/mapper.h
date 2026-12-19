// mapper.h - shared per-read state and the mapping routines.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "reference.h"
#include "seedindex.h"
#include "sw.h"

struct Read {
    uint32_t id = 0;   // numeric part of r<N>
    uint8_t mate = 0;  // 0 for long reads, 1/2 for pairs
    std::string name;
    std::string seq;
    std::string qual;
};

struct AlnHit {
    int score = 0;
    int64_t rstart = -1;       // 0-based global reference start
    int32_t rlen = 0;          // reference bases of the alignment body
    int32_t qstart = 0, qend = 0; // stored-read bases covered
    int32_t contig = -1;
    uint8_t strand = 0;        // 1 => SEQ matches the reverse complement (FLAG 0x10)
    int32_t votes = 0;
    uint32_t ncomp = 0;        // competing loci with (almost) the same score
    std::vector<CigarOp> cig;  // stored-read coordinates, no clipping
    std::vector<uint8_t> mism; // per stored-read base: 1 when the base mismatches

    int64_t rend() const { return rstart + rlen; }
};
