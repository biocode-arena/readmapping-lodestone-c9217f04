// engine.h - the mapping engine.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "mapper.h"
#include "reference.h"
#include "seedindex.h"
#include "sw.h"

struct Params {
    int seedk = 17;
    int seedw = 0; // 0 => modulo sampling
    int stride = 2;
    int band = 24;          // SW half band for short reads
    int band2 = 5;          // narrow band for secondary candidate loci
    int qtrim = 25;         // >0: sweep clipped read ends outward while the gain holds
    int bandpad = 8;        // band slack added on top of the projection spread
    bool adaptband = true;  // size the leader's band from its seed spread
    int cluswin = 24;       // projection clustering window
    int maxhits = 60;       // per-seed frequency cap
    int maxhitsread = 1500; // per-read hit cap
    int maxloci = 30;       // SW extensions per read
    double votefrac = 0.40; // skip loci whose seed vote is far below the best
    int minvotes = 1;       // votes needed to try a locus
    int minscorefrac = 40;  // % of the perfect score required to call mapped
    Scoring sc;
};

struct Locus {
    int64_t proj = 0; // projected reference start (global)
    int spread = 0;   // spread of the seed projections in this cluster
    int contig = -1;
    uint8_t strand = 0;
    int votes = 0;
    int score = -1;
    bool edge = false;
    bool wide = false;
    int x0 = 0, x1 = 0;
    int y0 = 0, y1 = 0;
    std::vector<CigarOp> cig;
    std::vector<uint8_t> mism;
    bool aligned = false;
};

struct ShortReadState {
    std::vector<uint8_t> code;
    std::vector<uint8_t> rcode;
    std::vector<int16_t> mmpen;  // per base, forward orientation
    std::vector<int16_t> rmmpen; // per base, reverse-complement orientation
    std::vector<SeedRec> seeds;
    std::vector<std::pair<int64_t, uint32_t>> hits[2]; // (proj, off) per strand
    std::vector<Locus> loci;
    std::vector<int16_t> offcnt;
    struct Peak { int64_t proj; int distinct; int spread; };
    std::vector<Peak> peaks;
    int nzero = 0, ncap = 0;
};

class Engine {
public:
    const Reference *ref = nullptr;
    const SeedIndex *idx = nullptr;
    Params P;

    // Map one short read; fills `alts` sorted by score (best first).
    void mapShort(ShortReadState &st, const Read &rd, std::vector<AlnHit> &alts, int &ntrunc);

    // Best alignment of the read inside a reference window, ignoring the global
    // frequency cap.  Used to place a mate that no seed could map on its own.
    void rescueWindow(ShortReadState &st, const Read &rd, int contig, int64_t lo, int64_t hi,
                      std::vector<AlnHit> &alts);

private:
    SwScratch scratch_;
    std::vector<uint8_t> wcode_;
    void collectHits(ShortReadState &st, int L, int contig, int64_t lo, int64_t hi, bool filter,
                     int &ntrunc);
    void clusterHits(ShortReadState &st, int L, int &ntrunc);
    void collectAlts(ShortReadState &st, int L, std::vector<AlnHit> &alts);
    void alignLocus(ShortReadState &st, Locus &lo, int band, bool wide);
    void runSw(ShortReadState &st, Locus &lo, int band, bool wide);
};

// Quality-aware mismatch penalties: the expected divergence and the score
// points per decade of likelihood control the substitution model.
extern bool GCOUNT; // instrumented counters, off unless LODESTONE_VERBOSE
extern double GSNP;
extern double GAVGPEN; // mean mismatch penalty of the current quality table
extern double GPPDSC;
void packRead(const Read &rd, ShortReadState &st);

void initLongParams(int binw, int merge, int maxhits, int maxcand, double minfrac, int band,
                    int chunk, int flank, double theta, double covfrac, int maxdrift,
                    int maxband);
