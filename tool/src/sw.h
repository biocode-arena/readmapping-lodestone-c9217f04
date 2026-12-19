// sw.h - banded Smith-Waterman with affine gaps.
#pragma once
#include <cstdint>
#include <vector>

struct Scoring {
    int16_t match = 3;
    int16_t mismatch = -8;
    int16_t go = -11; // gap open (already includes the first extension)
    int16_t ge = -3;  // gap extension
    int16_t npen = -12;
};

struct CigarOp {
    uint32_t len;
    char op;
};

struct Aln {
    int score = 0;
    int x0 = 0, x1 = 0; // reference window coords, [x0,x1)
    int y0 = 0, y1 = 0; // query coords, [y0,y1)
    std::vector<CigarOp> cig;
    std::vector<uint8_t> mism; // 1 where the query base mismatches; size = query length
    bool edge = false;         // the alignment path touched the band edge
};

struct SwScratch {
    std::vector<int16_t> m, x, y;
    std::vector<CigarOp> rev;
    std::vector<int16_t> row2; // rolling rows for the score-only pass
    void ensure(size_t cells, size_t r) {
        if (m.size() < cells) {
            m.resize(cells);
            x.resize(cells);
            y.resize(cells);
        }
        (void)r;
    }
    void ensureRows(size_t w) {
        if (row2.size() < 6 * w) row2.assign(6 * w, 0);
    }
};

// rb: window of reference bases packed 0..3 with 4 for N.  q: query codes.
// The band follows reference position = query position + diag with half width
// `band`.  Local alignment unless qglobal, which forces every query base into
// the alignment.  `target` enables an early bail-out when the score cannot
// reach it (a score of 0 is then returned).  `out` may be null for score only.
int bandedSw(const uint8_t *rb, int R, const uint8_t *q, int L, int diag, int band,
             const Scoring &sc, SwScratch &scratch, Aln *out, const int16_t *mmpen = nullptr,
             bool qglobal = false, int target = 0);

// Extend an alignment over its clipped read ends: walk the diagonal outward
// while the accumulated gain stays non-negative, growing the leading/trailing
// M run of `cig` and updating the endpoints and mismatch flags.
void endSweep(std::vector<CigarOp> &cig, const uint8_t *rb, int R, const uint8_t *q, int L,
              int &x0, int &x1, int &y0, int &y1, const Scoring &sc, const int16_t *mmpen,
              std::vector<uint8_t> *mism, int qtrim);

// Score only (no traceback), rolling two rows of memory.  Returns the best score
// at the last query row, or 0 when it provably cannot reach `target`.
int bandedSwScore(const uint8_t *rb, int R, const uint8_t *q, int L, int diag, int band,
                  const Scoring &sc, SwScratch &scratch, int target);
