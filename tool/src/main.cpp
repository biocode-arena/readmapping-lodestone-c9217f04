// main.cpp - Lodestone read mapper: CLI, pipeline, pairing, SAM output.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include <unistd.h>

#include "engine.h"
#include "fastx.h"
#include "mapper.h"
#include "sam.h"
#include "reference.h"
#include "seedindex.h"
#include "util.h"

extern std::atomic<uint64_t> Gstat[8];
std::atomic<uint64_t> Gstat2[4]; // rescue attempts, rescued, long reads, long mapped
void mapLongRead(Engine &eng, const Reference &ref, const Read &rd, std::string &out);

// ---------------------------------------------------------------------------
// options

struct Opts {
    std::string ref, manifest, out;
    int threads = 4;
    std::string tech = "illumina";
    std::vector<std::string> files;
    int verbose = 0;
};

static Opts GO;
static Reference GREF;
static SeedIndex GIDX;
static Params GP;
static bool GLong = false;
static bool GInterleaved = false; // paired tech but a single read file
static int GADAPTIVEK = 17; // short-read seed length implied by the observed read length

static int envInt(const char *name, int dflt) {
    const char *v = getenv(name);
    if (!v || !*v) return dflt;
    return atoi(v);
}
static double envD(const char *name, double dflt) {
    const char *v = getenv(name);
    if (!v || !*v) return dflt;
    return atof(v);
}
static bool fileExists(const std::string &p) {
    FILE *f = fopen(p.c_str(), "rb");
    if (f) { fclose(f); return true; }
    return false;
}

static bool parseManifest(Opts &o) {
    std::string raw;
    if (!fgz::readFile(o.manifest.c_str(), raw)) {
        // the manifest may be compressed; fall back to the streaming decoder
        struct C { std::string *d; };
        C c{&raw};
        auto sink = [](const char *d, size_t n, void *v) -> bool {
            static_cast<C *>(v)->d->append(d, n);
            return true;
        };
        fgz::Inflate inf;
        if (!inf.file(o.manifest.c_str(), sink, &c) || raw.empty()) return false;
    }
    std::string dir;
    size_t sl = o.manifest.find_last_of('/');
    if (sl != std::string::npos) dir = o.manifest.substr(0, sl + 1);
    size_t p = raw.find('\n');
    if (p == std::string::npos) return false;
    while (p + 1 < raw.size() && raw[p + 1] == '\n') p++; // skip blank lines
    std::string line = raw.substr(p + 1);
    size_t q = line.find('\n');
    if (q != std::string::npos) line = line.substr(0, q);
    std::vector<std::string> f;
    size_t s = 0;
    while (true) {
        size_t t = line.find('\t', s);
        if (t == std::string::npos) { f.push_back(line.substr(s)); break; }
        f.push_back(line.substr(s, t - s));
        s = t + 1;
    }
    if (f.size() < 3) return false;
    o.tech = f[1];
    while (!o.tech.empty() && (o.tech.back() == '\r' || o.tech.back() == ' ')) o.tech.pop_back();
    std::string files = f.size() > 2 ? f[2] : "";
    if (files.empty() && f.size() > 1) files = f[f.size() - 1];
    size_t u = 0;
    while (u < files.size()) {
        size_t c = files.find(',', u);
        if (c == std::string::npos) c = files.size();
        std::string path = files.substr(u, c - u);
        size_t b = path.find_first_not_of(" \t\r");
        if (b == std::string::npos) { u = c + 1; continue; }
        path = path.substr(b);
        while (!path.empty() && (path.back() == '\r' || path.back() == ' ')) path.pop_back();
        if (!fileExists(path)) path = dir + path;
        o.files.push_back(path);
        u = c + 1;
    }
    return !o.files.empty();
}

// ---------------------------------------------------------------------------
// read queues fed by the decompressor threads

struct ReadQueue {
    std::mutex m;
    std::condition_variable cv;
    std::deque<Read> q;
    bool done = false;
    size_t limit = 16384;
    void push(Read &&r) {
        std::unique_lock<std::mutex> lk(m);
        cv.wait(lk, [&] { return q.size() < limit; });
        q.push_back(std::move(r));
        lk.unlock();
        cv.notify_one();
    }
    bool pop(Read &r) {
        std::unique_lock<std::mutex> lk(m);
        cv.wait(lk, [&] { return !q.empty() || done; });
        if (q.empty()) return false;
        r = std::move(q.front());
        q.pop_front();
        lk.unlock();
        cv.notify_one();
        return true;
    }
    void finish() {
        std::lock_guard<std::mutex> lk(m);
        done = true;
        cv.notify_all();
    }
};

struct ParserCtx {
    ReadQueue *rq;
    uint8_t mate;
    FastqParser parser;
};

static bool fqSink(const char *data, size_t n, void *ctx) {
    ParserCtx *c = static_cast<ParserCtx *>(ctx);
    c->parser.push(data, n);
    FastqParser::Record r;
    while (c->parser.next(r)) {
        Read rd;
        rd.name = std::move(r.name);
        rd.seq = std::move(r.seq);
        rd.qual = std::move(r.qual);
        size_t i = 0;
        if (i < rd.name.size() && rd.name[i] == 'r') i++;
        uint64_t v = 0;
        while (i < rd.name.size() && rd.name[i] >= '0' && rd.name[i] <= '9') {
            v = v * 10 + uint64_t(rd.name[i] - '0');
            i++;
        }
        rd.id = uint32_t(v);
        rd.mate = c->mate;
        if (i + 1 < rd.name.size() && rd.name[i] == '/' && rd.name[i + 1] >= '1' &&
            rd.name[i + 1] <= '9')
            rd.mate = uint8_t(rd.name[i + 1] - '0');
        c->rq->push(std::move(rd));
    }
    return true;
}

static void producerMain(std::string path, ReadQueue *rq, uint8_t mate) {
    ParserCtx ctx;
    ctx.rq = rq;
    ctx.mate = mate;
    fgz::Inflate inf;
    inf.file(path.c_str(), fqSink, &ctx);
    rq->finish();
}

// ---------------------------------------------------------------------------
// MAPQ

static double GTHETA = 18.0; // score points per e-fold of likelihood ratio
static double GLOW = 30.0;   // spread for the uncertain range
static double GQCAP = 60.0;

// Probability that `best` beats every alternative in `others` under a logistic
// model with scale GTHETA, reported as Phred-like confidence.
// Cap for an alignment whose own deficit (mismatch and gap penalty) is far
// beyond what the online divergence model predicts: such reads are frequently
// misplaced onto a neighbouring paralogue that simply was not among the
// candidates.  z is the deficit excess in units of its standard deviation.
static double GZCAP = 0.0; // off by default: see NOTES (Limits)
static double GZSLOPE = 12.0;

static int deficitCap(int score, int readlen, int match) {
    if (GZCAP <= 0) return 60; // measured to cost f1 on data whose SNPs are clustered
    extern double GSNP, GAVGPEN;
    double L = double(readlen);
    double pen = GAVGPEN > 1 ? GAVGPEN : 13.0;
    double e = GSNP * L * pen;
    double sd = pen * std::sqrt(L * GSNP * (1.0 - GSNP));
    if (sd < pen) sd = pen;
    double deficit = double(match) * L - double(score);
    double z = (deficit - e) / sd;
    if (z <= GZCAP) return 60;
    int cap = int(60.0 - GZSLOPE * (z - GZCAP) + 0.5);
    if (cap < 0) cap = 0;
    return cap;
}

static int mapqFrom(double best, const std::vector<double> &others) {
    double sum = 0.0;
    for (double s : others) {
        double d = (best - s) / GTHETA;
        if (d > 40) continue;
        sum += std::exp(-d);
    }
    if (sum <= 1e-12) return int(GQCAP);
    double p = 1.0 / (1.0 + sum);
    double q = -10.0 * std::log10(1.0 - p);
    double lin = GLOW * p - 2.0;
    if (lin > q) q = lin;
    if (q < 0) q = 0;
    if (q > GQCAP) q = GQCAP;
    return int(q + 0.5);
}

// ---------------------------------------------------------------------------
// insert size model

struct InsertModel {
    std::atomic<uint64_t> n{0};
    std::atomic<uint64_t> sum{0};
    std::atomic<uint64_t> sumsq{0};
    double mean = 300, sd = 100;
    uint64_t seen = 0;
    void observe(double d) {
        if (!(d > 0 && d < 5000)) return;
        sum.fetch_add(uint64_t(d));
        sumsq.fetch_add(uint64_t(d * d));
        n.fetch_add(1);
    }
    void refresh() {
        uint64_t c = n.load();
        if (c < 200 || c == seen) return;
        seen = c;
        double m = double(sum.load()) / double(c);
        double v = double(sumsq.load()) / double(c) - m * m;
        if (!(v > 1)) v = 1;
        mean = m;
        sd = std::sqrt(v);
        if (sd < 10) sd = 10;
    }
};
static InsertModel GIM;
bool GFIXSNP2 = false;

// Running estimate of the mismatch rate between reads and reference (donor
// variants plus sequencing errors), which sets the substitution model.
struct DivModel {
    std::atomic<uint64_t> nm{0}, len{0};
    uint64_t seen = 0;
    double rate = -1.0;
    void observe(int mism, int L) {
        nm.fetch_add(uint64_t(mism));
        len.fetch_add(uint64_t(L));
    }
    void refresh() {
        uint64_t l = len.load();
        if (l < 200000 || l == seen) return;
        seen = l;
        double r = double(nm.load()) / double(l);
        if (r < 0.001) r = 0.001;
        if (r > 0.2) r = 0.2;
        rate = r;
        if (!GFIXSNP2) GSNP = r;
    }
};
static DivModel GDIV;

// Fragment geometry evidence in alignment score units: 0 for a textbook FR pair
// at the expected insert size, negative as the geometry gets less plausible.
static double GPPD = 7.9;      // score points per decade of likelihood
static double GBONFLOOR = -300; // penalty for an impossible geometry
static int GTRCAP = 3;         // MAPQ cap when candidate loci were truncated
static int GRESCUE = 45;       // MAPQ cap for a mate-rescued placement
static double GPROPER = 58.0;  // geometry penalty still counted as a proper pair

static inline double pairBonus(int64_t s1, int64_t e1, uint8_t st1, int64_t s2, int64_t e2,
                               uint8_t st2, int c1, int c2) {
    if (c1 != c2 || c1 < 0) return GBONFLOOR;
    if (st1 == st2) return GBONFLOOR;
    int64_t left = std::min(s1, s2), right = std::max(e1, e2);
    int64_t d = right - left;
    if (d <= 0) return GBONFLOOR;
    bool fr = (s1 <= s2) ? (st1 == 0 && st2 == 1) : (st1 == 1 && st2 == 0);
    if (!fr) return GBONFLOOR;
    double z = (double(d) - GIM.mean) / GIM.sd;
    double b = -0.2171472 * z * z * GPPD; // -0.5 z^2 / ln 10 decades
    if (b < GBONFLOOR) b = GBONFLOOR;
    return b;
}

// ---------------------------------------------------------------------------
// SAM record output

static bool gtags = false;

static void emitRecord(std::string &o, const Read &rd, const AlnHit *h, const AlnHit *mate,
                       bool first, int mapq, bool proper, int sub, int64_t extra) {
    int flag = 1 | (first ? 0x40 : 0x80);
    bool unmapped = (h == nullptr);
    if (unmapped) flag |= 4;
    else if (h->strand) flag |= 0x10;
    if (mate == nullptr) flag |= 8;
    else if (mate->strand) flag |= 0x20;
    if (proper) flag |= 2;
    o.append(rd.name);
    if (rd.name.size() < 2 || rd.name[rd.name.size() - 2] != '/') {
        o.push_back('/');
        o.push_back(char('0' + (first ? 1 : 2)));
    }
    o.push_back('\t');
    appU(o, uint32_t(flag));
    o.push_back('\t');
    if (unmapped) {
        o.append("*\t0");
    } else {
        o.append(GREF.names[size_t(h->contig)]);
        o.push_back('\t');
        appU(o, uint64_t(h->rstart - int64_t(GREF.coff[size_t(h->contig)]) + 1));
    }
    o.push_back('\t');
    appU(o, uint32_t(unmapped ? 0 : mapq));
    o.push_back('\t');
    int rl = 0;
    if (unmapped) {
        o.push_back('*');
    } else {
        int rb = 0;
        for (const CigarOp &c : h->cig) {
            if (c.op == 'M' || c.op == 'I' || c.op == 'S' || c.op == '=' || c.op == 'X') rb += int(c.len);
            if (c.op == 'M' || c.op == 'D' || c.op == 'N' || c.op == '=' || c.op == 'X') rl += int(c.len);
        }
        const int L = int(rd.seq.size());
        int lead = std::min(L - rb, std::max(0, h->qstart));
        int trail = L - lead - rb;
        std::vector<CigarOp> cig;
        if (lead > 0) cig.push_back(CigarOp{uint32_t(lead), 'S'});
        for (const CigarOp &c : h->cig) {
            if (!cig.empty() && cig.back().op == c.op) cig.back().len += c.len;
            else cig.push_back(c);
        }
        if (trail > 0) cig.push_back(CigarOp{uint32_t(trail), 'S'});
        if (cig.empty()) cig.push_back(CigarOp{uint32_t(rd.seq.size()), 'S'});
        appCigar(o, cig, flag);
    }
    o.push_back('\t');
    if (mate == nullptr) o.push_back('=');
    else if (!unmapped && mate->contig == h->contig) o.push_back('=');
    else o.append(GREF.names[size_t(mate->contig)]);
    o.push_back('\t');
    if (mate != nullptr) appU(o, uint64_t(mate->rstart - int64_t(GREF.coff[size_t(mate->contig)]) + 1));
    else o.push_back('0');
    o.push_back('\t');
    if (!unmapped && mate != nullptr && mate->contig == h->contig) {
        int64_t mrl = 0;
        for (const CigarOp &c : mate->cig)
            if (c.op == 'M' || c.op == 'D' || c.op == 'N' || c.op == '=' || c.op == 'X') mrl += int(c.len);
        int64_t left = std::min(h->rstart, mate->rstart);
        int64_t right = std::max(h->rstart + rl, mate->rstart + mrl);
        int64_t tlen = right - left;
        if (h->rstart > mate->rstart) tlen = -tlen;
        appI(o, tlen);
    } else {
        o.push_back('0');
    }
    o.push_back('\t');
    appSamRead(o, rd.seq, rd.qual, flag);
    if (gtags && !unmapped) {
        char tb[160];
        int nm = 0;
        for (size_t i = 0; i < h->mism.size(); i++) nm += h->mism[i] ? 1 : 0;
        snprintf(tb, sizeof tb, "\tNM:i:%d\tXV:i:%d\tXC:i:%d\tXN:i:%u\tXS:i:%d\tXT:i:%d\tXM:i:%d\tXE:%.0f",
                 nm, h->votes, int(h->strand), h->ncomp, h->score, sub, int(mapq), double(extra));
        o.append(tb);
    }
    o.push_back('\n');
}

// ---------------------------------------------------------------------------
// pairing of one fragment

struct ThreadState {
    Engine eng;
    ShortReadState s1, s2;
    std::vector<AlnHit> a1, a2;
    std::vector<AlnHit> ra; // rescued candidates
};

static void mapPair(ThreadState &ts, const Read &r1, const Read &r2, std::string &out) {
    packRead(r1, ts.s1);
    packRead(r2, ts.s2);
    int tr1 = 0, tr2 = 0;
    ts.eng.mapShort(ts.s1, r1, ts.a1, tr1);
    ts.eng.mapShort(ts.s2, r2, ts.a2, tr2);
    std::vector<AlnHit> &A = ts.a1;
    std::vector<AlnHit> &B = ts.a2;
    const AlnHit *p1 = nullptr, *p2 = nullptr;
    int mq1 = 0, mq2 = 0, sub1 = -1, sub2 = -1;
    bool proper = false;
    int64_t ex1 = 0, ex2 = 0;
    const int MAXJ = 8;

    auto bonusIJ = [&](size_t i, size_t j) {
        return pairBonus(A[i].rstart, A[i].rend(), A[i].strand, B[j].rstart, B[j].rend(), B[j].strand,
                         A[i].contig, B[j].contig);
    };

    if (!A.empty() && !B.empty()) {
        size_t ma = std::min(A.size(), size_t(MAXJ)), mb = std::min(B.size(), size_t(MAXJ));
        double bj = -1e18;
        size_t bi = 0, bk = 0;
        for (size_t i = 0; i < ma; i++)
            for (size_t j = 0; j < mb; j++) {
                double v = double(A[i].score) + double(B[j].score) + bonusIJ(i, j);
                if (v > bj) { bj = v; bi = i; bk = j; }
            }
        p1 = &A[bi];
        p2 = &B[bk];
        sub1 = A.size() > 1 ? A[1].score : -1;
        sub2 = B.size() > 1 ? B[1].score : -1;
        double gb = bonusIJ(bi, bk);
        proper = gb > GBONFLOOR + 1.0 && std::abs(gb) < GPROPER;
        auto mateBest1 = [&](size_t i) {
            double best = 0.0;
            for (size_t j = 0; j < B.size(); j++) best = std::max(best, bonusIJ(i, j));
            return best;
        };
        auto mateBest2 = [&](size_t j) {
            double best = 0.0;
            for (size_t i = 0; i < A.size(); i++) best = std::max(best, bonusIJ(i, j));
            return best;
        };
        double e1 = double(A[bi].score) + mateBest1(bi);
        double e2 = double(B[bk].score) + mateBest2(bk);
        std::vector<double> o1, o2;
        for (size_t i = 0; i < A.size(); i++)
            if (i != bi) o1.push_back(double(A[i].score) + mateBest1(i));
        for (size_t j = 0; j < B.size(); j++)
            if (j != bk) o2.push_back(double(B[j].score) + mateBest2(j));
        mq1 = mapqFrom(e1, o1);
        mq2 = mapqFrom(e2, o2);
        if (tr1) mq1 = std::min(mq1, GTRCAP);
        if (tr2) mq2 = std::min(mq2, GTRCAP);
        if (proper) {
            double d = double(std::max(p1->rend(), p2->rend()) - std::min(p1->rstart, p2->rstart));
            GIM.observe(d);
        }
    } else if (!A.empty() || !B.empty()) {
        bool firsthas = !A.empty();
        std::vector<AlnHit> &S = firsthas ? A : B;
        std::vector<double> o;
        for (size_t i = 1; i < S.size(); i++) o.push_back(double(S[i].score));
        int q = mapqFrom(double(S[0].score), o);
        if (tr1 || tr2) q = std::min(q, GTRCAP);
        if (firsthas) { p1 = &S[0]; mq1 = q; sub1 = S.size() > 1 ? S[1].score : -1; }
        else { p2 = &S[0]; mq2 = q; sub2 = S.size() > 1 ? S[1].score : -1; }
    }

    // Mate rescue: place an unplaced mate inside the window the anchor implies.
    if (envInt("LS_NORESCUE", 0) == 0) {
        if (p1 == nullptr && p2 != nullptr && mq2 >= envInt("LS_ANCHOR", 20)) {
            int c = p2->contig;
            int64_t cs = int64_t(GREF.coff[c]), ce = int64_t(GREF.contigEnd(c));
            int64_t pad = int64_t(GIM.mean + 6.0 * GIM.sd) + 2 * int64_t(r1.seq.size()) + 200;
            int64_t lo = std::max(cs, p2->rstart - pad), hi = std::min(ce, p2->rend() + pad);
            Gstat2[0].fetch_add(1, std::memory_order_relaxed);
            ts.eng.rescueWindow(ts.s1, r1, c, lo, hi, ts.ra);
            if (!ts.ra.empty()) {
                Gstat2[1].fetch_add(1, std::memory_order_relaxed);
                p1 = &ts.ra[0];
                sub1 = ts.ra.size() > 1 ? ts.ra[1].score : -1;
                std::vector<double> o;
                for (size_t i = 1; i < ts.ra.size(); i++) o.push_back(double(ts.ra[i].score));
                int q = mapqFrom(double(ts.ra[0].score), o);
                mq1 = std::min({q, GRESCUE, mq2});
                ex1 = 1;
                double gb = pairBonus(p1->rstart, p1->rend(), p1->strand, p2->rstart, p2->rend(),
                                      p2->strand, p1->contig, p2->contig);
                if (gb > GBONFLOOR + 1.0 && std::abs(gb) < GPROPER) proper = true;
            }
        } else if (p2 == nullptr && p1 != nullptr && mq1 >= envInt("LS_ANCHOR", 20)) {
            int c = p1->contig;
            int64_t cs = int64_t(GREF.coff[c]), ce = int64_t(GREF.contigEnd(c));
            int64_t pad = int64_t(GIM.mean + 6.0 * GIM.sd) + 2 * int64_t(r2.seq.size()) + 200;
            int64_t lo = std::max(cs, p1->rstart - pad), hi = std::min(ce, p1->rend() + pad);
            Gstat2[0].fetch_add(1, std::memory_order_relaxed);
            ts.eng.rescueWindow(ts.s2, r2, c, lo, hi, ts.ra);
            if (!ts.ra.empty()) {
                Gstat2[1].fetch_add(1, std::memory_order_relaxed);
                p2 = &ts.ra[0];
                sub2 = ts.ra.size() > 1 ? ts.ra[1].score : -1;
                std::vector<double> o;
                for (size_t i = 1; i < ts.ra.size(); i++) o.push_back(double(ts.ra[i].score));
                int q = mapqFrom(double(ts.ra[0].score), o);
                mq2 = std::min({q, GRESCUE, mq1});
                ex2 = 1;
                double gb = pairBonus(p1->rstart, p1->rend(), p1->strand, p2->rstart, p2->rend(),
                                      p2->strand, p1->contig, p2->contig);
                if (gb > GBONFLOOR + 1.0 && std::abs(gb) < GPROPER) proper = true;
            }
        }
    }
    if (GO.verbose > 1) {}
    {
        int nm1 = 0, nm2 = 0;
        if (p1) for (size_t i = 0; i < p1->mism.size(); i++) nm1 += p1->mism[i] ? 1 : 0;
        if (p2) for (size_t i = 0; i < p2->mism.size(); i++) nm2 += p2->mism[i] ? 1 : 0;
        if (p1 && mq1 >= 20) GDIV.observe(nm1, int(r1.seq.size()));
        if (p2 && mq2 >= 20) GDIV.observe(nm2, int(r2.seq.size()));
    }
    if (p1) mq1 = std::min(mq1, deficitCap(p1->score, int(r1.seq.size()), int(GP.sc.match)));
    if (p2) mq2 = std::min(mq2, deficitCap(p2->score, int(r2.seq.size()), int(GP.sc.match)));
    emitRecord(out, r1, p1, p2, true, mq1, proper, sub1, ex1);
    emitRecord(out, r2, p2, p1, false, mq2, proper, sub2, ex2);
}

// ---------------------------------------------------------------------------
// pipeline

struct Batch {
    std::vector<Read> r1, r2;
    std::string text;
    int index = 0;
};

static std::mutex gqmtx;
static std::condition_variable gqcv;
static std::deque<Batch *> gq;
static bool gfeedDone = false;
static int gMaxInflight = 48;

static Batch *takeBatch() {
    std::unique_lock<std::mutex> lk(gqmtx);
    gqcv.wait(lk, [] { return !gq.empty() || gfeedDone; });
    if (gq.empty()) return nullptr;
    Batch *b = gq.front();
    gq.pop_front();
    lk.unlock();
    gqcv.notify_one();
    return b;
}

static size_t gnfed = 0;

static void feedBatch(Batch *b) {
    b->index = int(gnfed++);
    std::unique_lock<std::mutex> lk(gqmtx);
    gqcv.wait(lk, [&] { return gq.size() < size_t(gMaxInflight); });
    gq.push_back(b);
    lk.unlock();
    gqcv.notify_one();
}

static std::mutex gomtx;
static std::condition_variable gocv;
static std::unordered_map<size_t, Batch *> gcomp;
static size_t gnextIdx = 0;
static size_t gsubmitted = 0;

// Look at the first few hundred records of the first read file to learn the
// read length: short reads need shorter seeds at a given divergence, and the
// seed length has to be fixed before the index is built.
struct LenCtx {
    FastqParser parser;
    std::vector<int> lens;
};
static bool lenSink(const char *data, size_t n, void *ctx) {
    LenCtx *c = static_cast<LenCtx *>(ctx);
    c->parser.push(data, n);
    FastqParser::Record r;
    while (c->parser.next(r)) {
        c->lens.push_back(int(r.seq.size()));
        if (c->lens.size() >= 400) return false;
    }
    return true;
}

static int sampleReadLength(const std::string &path) {
    LenCtx c;
    fgz::Inflate inf;
    inf.file(path.c_str(), lenSink, &c); // a short read of the file stops early
    if (c.lens.empty()) return 0;
    std::sort(c.lens.begin(), c.lens.end());
    return c.lens[c.lens.size() / 2];
}

static long tnow() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000L + ts.tv_nsec / 1000000L;
}

// ---------------------------------------------------------------------------

static void applyEnv() {
    if (!GLong) {
        GP.seedk = envInt("LS_ILLUM_K", GADAPTIVEK);
        GP.seedw = envInt("LS_ILLUM_W", GP.seedw);
        GP.stride = envInt("LS_ILLUM_S", GP.stride);
    }
    GP.band = envInt("LS_BAND", GP.band);
    GP.band2 = envInt("LS_BAND2", GP.band2);
    GP.bandpad = envInt("LS_BANDPAD", GP.bandpad);
    GP.adaptband = envInt("LS_ADAPTBAND", GP.adaptband ? 1 : 0) != 0;
    GP.qtrim = envInt("LS_QTRIM", GP.qtrim);
    GP.cluswin = envInt("LS_CLUSWIN", GP.cluswin);
    GP.maxhits = envInt("LS_MAXHITS", GP.maxhits);
    GP.maxloci = envInt("LS_MAXLOCI", GP.maxloci);
    GP.votefrac = envD("LS_VOTEFRAC", GP.votefrac);

    GP.minscorefrac = envInt("LS_MINSCORE", GP.minscorefrac);
    if (GLong) {
        GP.seedk = envInt("LS_LONG_K", GP.seedk);
        GP.seedw = envInt("LS_LONG_W", GP.seedw);
        GP.stride = envInt("LS_LONG_S", GP.stride);
        GP.band = envInt("LS_LONG_BAND", GP.band);
    }
    GP.sc.match = int16_t(envInt("LS_MATCH", GP.sc.match));
    GP.sc.mismatch = int16_t(-envInt("LS_MISM", -GP.sc.mismatch));
    GP.sc.go = int16_t(-envInt("LS_GO", -GP.sc.go));
    GP.sc.ge = int16_t(-envInt("LS_GE", -GP.sc.ge));
    GLOW = envD("LS_LOW", GLOW);
    GPPD = envD("LS_PPD", GPPD);
    GTHETA = envD("LS_THETA", 12.0);
    GBONFLOOR = envD("LS_BONFLOOR", GBONFLOOR);
    GTRCAP = envInt("LS_TRCAP", GTRCAP);
    GRESCUE = envInt("LS_RESCUE", GRESCUE);
    GQCAP = envD("LS_QCAP", GQCAP);
    GPROPER = envD("LS_PROPER", GPROPER);
    GZCAP = envD("LS_ZCAP", GZCAP);
    GZSLOPE = envD("LS_ZSLOPE", GZSLOPE);
    initLongParams(envInt("LS_LBIN", 24), envInt("LS_LMERGE", 6), envInt("LS_LMAXHITS", 150),
                   envInt("LS_LMAXCAND", 6), envD("LS_LMINFRAC", 0.2), GP.band,
                   envInt("LS_LCHUNK", 1500), envInt("LS_LFLANK", 300),
                   envD("LS_LTHETA", 0.012), envD("LS_LCOVFRAC", 0.55),
                   envInt("LS_LMAXDRIFT", 5000), envInt("LS_LMAXBAND", 600));


    extern double GSNP, GPPDSC;
    GSNP = envD("LS_SNP", GSNP);
    extern bool GFIXSNP2;
    GFIXSNP2 = GSNP >= 0;
    GPPDSC = envD("LS_PPDSC", GPPDSC);
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: lodestone ref.fa manifest.tsv out.sam threads\n");
        return 2;
    }
    GO.ref = argv[1];
    GO.manifest = argv[2];
    GO.out = argv[3];
    GO.threads = atoi(argv[4]);
    if (GO.threads < 1) GO.threads = 1;
    GO.verbose = envInt("LODESTONE_VERBOSE", 0);
    GCOUNT = GO.verbose != 0;
    gtags = envInt("LS_TAGS", 0) != 0;
    if (!parseManifest(GO)) {
        fprintf(stderr, "lodestone: cannot parse manifest %s\n", GO.manifest.c_str());
        return 1;
    }
    GLong = (GO.tech == "ont" || GO.tech == "hifi" || GO.tech == "pb" || GO.tech == "nanopore");
    if (!GLong && GO.files.size() > 2) GO.files.resize(2); // only the first two mates
    GInterleaved = (!GLong && GO.files.size() == 1);

    long t0 = tnow();
    if (!GREF.load(GO.ref.c_str())) {
        fprintf(stderr, "lodestone: cannot read reference %s\n", GO.ref.c_str());
        return 1;
    }
    long t1 = tnow();

    GP = Params();
    int rl = GLong ? 0 : sampleReadLength(GO.files[0]);
    GADAPTIVEK = rl > 0 ? (rl <= 110 ? 15 : (rl <= 170 ? 17 : 19)) : 17;
    if (GO.verbose) fprintf(stderr, "lodestone: tech %s read length %d seed k %d\n",
                            GO.tech.c_str(), rl, GADAPTIVEK);
    if (GLong) {
        if (GO.tech == "hifi") { GP.seedk = 21; GP.seedw = 11; GP.band = 30; }
        else { GP.seedk = 17; GP.seedw = 8; GP.band = 40; }
        GP.stride = 1;
    }
    applyEnv();

    GIDX.build(GREF, GP.seedk, GP.seedw, GO.threads, GP.stride);
    long t2 = tnow();
    if (GO.verbose)
        fprintf(stderr, "lodestone: ref %.2fs index %.2fs entries %llu k=%d w=%d s=%d\n",
                (t1 - t0) / 1000.0, (t2 - t1) / 1000.0, (unsigned long long)GIDX.nseeds, GP.seedk,
                GP.seedw, GP.stride);

    FILE *out = fopen(GO.out.c_str(), "wb");
    if (!out) { fprintf(stderr, "lodestone: cannot write %s\n", GO.out.c_str()); return 1; }
    {
        std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
        for (size_t i = 0; i < GREF.names.size(); i++) {
            hdr += "@SQ\tSN:" + GREF.names[i] + "\tLN:";
            appU(hdr, GREF.clen[i]);
            hdr += "\n";
        }
        hdr += "@PG\tID:lodestone\tPN:lodestone\tVN:0.1.0\n";
        fwrite(hdr.data(), 1, hdr.size(), out);
    }

    std::thread writer([&] {
        std::unique_lock<std::mutex> lk(gomtx);
        for (;;) {
            gocv.wait(lk, [&] {
                return gcomp.count(gnextIdx) != 0 || (gfeedDone && gnextIdx >= gsubmitted);
            });
            if (gcomp.count(gnextIdx) == 0) break;
            Batch *b = gcomp[gnextIdx];
            gcomp.erase(gnextIdx);
            gnextIdx++;
            lk.unlock();
            if (!b->text.empty()) fwrite(b->text.data(), 1, b->text.size(), out);
            delete b;
            lk.lock();
        }
        lk.unlock();
        fflush(out);
    });

    auto worker = [&](int /*tid*/) {
        ThreadState ts;
        ts.eng.ref = &GREF;
        ts.eng.idx = &GIDX;
        ts.eng.P = GP;
        for (;;) {
            Batch *b = takeBatch();
            if (!b) break;
            if (GLong) {
                for (size_t i = 0; i < b->r1.size(); i++) mapLongRead(ts.eng, GREF, b->r1[i], b->text);
            } else {
                for (size_t i = 0; i < b->r1.size(); i++) mapPair(ts, b->r1[i], b->r2[i], b->text);
            }
            {
                std::lock_guard<std::mutex> lk(gomtx);
                gcomp[size_t(b->index)] = b;
                gocv.notify_one();
            }
        }
    };

    std::vector<std::thread> workers;
    int nw = GLong ? std::max(1, GO.threads - 1) : GO.threads;
    for (int t = 0; t < nw; t++) workers.emplace_back(worker, t);

    std::vector<ReadQueue> rqs(GLong || GInterleaved ? 1 : 2);
    std::vector<std::thread> prods;
    if (GLong) {
        prods.emplace_back(producerMain, GO.files[0], &rqs[0], 0);
    } else if (GInterleaved) {
        prods.emplace_back(producerMain, GO.files[0], &rqs[0], 0);
    } else {
        prods.emplace_back(producerMain, GO.files[0], &rqs[0], 1);
        prods.emplace_back(producerMain, GO.files[1], &rqs[1], 2);
    }

    const size_t BSIZE = GLong ? size_t(envInt("LS_LONGBATCH", 8)) : size_t(envInt("LS_BATCH", 1024));
    if (GLong) {
        Batch *b = new Batch();
        Read rd;
        while (rqs[0].pop(rd)) {
            b->r1.push_back(std::move(rd));
            if (b->r1.size() >= BSIZE) { feedBatch(b); b = new Batch(); }
        }
        if (!b->r1.empty()) feedBatch(b);
        else delete b;
    } else {
        Batch *b = new Batch();
        Read a, bb;
        while (rqs[0].pop(a)) {
            if (GInterleaved) {
                if (a.mate == 0 && a.name.size() > 1 && a.name[a.name.size() - 2] == '/')
                    a.mate = uint8_t(a.name[a.name.size() - 1] - '0');
                if (!rqs[0].pop(bb)) break;
                if (bb.mate == 0 && bb.name.size() > 1 && bb.name[bb.name.size() - 2] == '/')
                    bb.mate = uint8_t(bb.name[bb.name.size() - 1] - '0');
                if (a.mate == 2 && bb.mate == 1) std::swap(a, bb); // interleaved order
            } else if (!rqs[1].pop(bb)) {
                break;
            }
            if (a.id != bb.id && GO.verbose)
                fprintf(stderr, "lodestone: pair mismatch %u %u\n", a.id, bb.id);
            b->r1.push_back(std::move(a));
            b->r2.push_back(std::move(bb));
            if (b->r1.size() >= BSIZE) {
                feedBatch(b);
                GIM.refresh();
                GDIV.refresh();
                b = new Batch();
            }
        }
        if (!b->r1.empty()) feedBatch(b);
        else delete b;
    }
    {
        std::lock_guard<std::mutex> lk(gomtx);
        gsubmitted = gnfed;
    }
    gfeedDone = true;
    gqcv.notify_all();
    gocv.notify_all();
    for (auto &t : prods) t.join();
    for (auto &t : workers) t.join();
    {
        std::lock_guard<std::mutex> lk(gomtx);
        gocv.notify_all();
    }
    writer.join();
    fclose(out);
    if (GO.verbose) {
        static const char *nm[8] = {"reads", "no-seed", "no-hit", "no-locus", "below-min", "mapped",
                                    "nohit-capped", "nohit-absent"};
        std::string t;
        for (int i = 0; i < 8; i++)
            t += std::string(nm[i]) + "=" + std::to_string(Gstat[i].load()) + " ";
        t += "rescue=" + std::to_string(Gstat2[0].load()) + " rescued=" + std::to_string(Gstat2[1].load());
        extern std::atomic<uint64_t> GCnt[6];
        static const char *cn[6] = {"r", "sw", "loci", "hits", "seeds", "cells"};
        for (int i = 0; i < 6; i++) t += std::string(cn[i]) + "=" + std::to_string(GCnt[i].load()) + " ";
        extern std::atomic<uint64_t> GLstat[8];
        static const char *lm[8] = {"total", "noseed", "nohit", "noregion", "lowcov", "mapped",
                                    "cappedx", "capseed"};
        std::string lt;
        for (int i = 0; i < 8; i++) lt += std::string(lm[i]) + "=" + std::to_string(GLstat[i].load()) + " ";
        t += std::string("\nlong: ") + lt;
        fprintf(stderr, "lodestone: map %.2fs total %.2fs %s\n", (tnow() - t2) / 1000.0,
                (tnow() - t0) / 1000.0, t.c_str());
    }
    return 0;
}
