// longmap.cpp - long-read (ONT / PacBio HiFi) mapping.
//
// Seeds are looked up in the minimizer index; exact hits are grouped into
// diagonal bins, adjacent bins are merged into candidate loci, each candidate
// is reduced to a collinear anchor set (longest increasing subsequence) and then
// realigned with query-global banded Smith-Waterman.  The alignment score ranks
// candidates, so near-identical paralogues are separated by their base-level
// differences, and the best two distinct candidates set MAPQ.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "engine.h"
#include "mapper.h"
#include "reference.h"
#include "sam.h"
#include "seedindex.h"
#include "sw.h"
#include "util.h"

std::atomic<uint64_t> GLstat[8]; // total, noseed, nohit, nocand, lowcov, mapped, hits, cappedseed

namespace {

struct LHit {
    uint32_t q;
    uint64_t r;
    int32_t bin;
};

struct LongParams {
    int bin = 24;          // diagonal bin width (bases)
    int merge = 6;         // gap in bins allowed inside one locus
    int maxhits = 150;     // per-seed frequency cap
    int maxall = 40000;    // per-read hit cap
    int maxcand = 4;       // candidates realigned per read
    double minfrac = 0.2;  // a candidate must cover this fraction of the read
    int band = 70;         // SW half band per chunk
    int chunk = 3000;      // SW chunk length in query bases
    int flank = 300;       // query bases of end extension
    int maxlis = 6000;
    int maxdrift = 5000;  // largest diagonal span of one candidate locus (bases)
    int maxband = 600;    // hard cap on the SW half band of one chunk
    double theta = 0.012; // MAPQ scale as a fraction of match*L
    double covfrac = 0.55; // candidate must cover this fraction of the best one
} LP;

struct State {
    std::vector<uint8_t> code, rcode, wcode;
    std::vector<SeedRec> seeds;
    std::vector<LHit> hits[2];
    std::vector<LHit> work;
    std::vector<uint32_t> sel, tail;
    std::vector<int32_t> prev;
    std::vector<CigarOp> cig, bestcig;
    SwScratch scratch;
    Aln al;
};

static void addGap2(std::vector<CigarOp> &cig, int64_t dq, int64_t dr) {
    auto push = [&](char op, int64_t n) {
        if (n <= 0) return;
        if (!cig.empty() && cig.back().op == op) cig.back().len += uint32_t(n);
        else cig.push_back(CigarOp{uint32_t(n), op});
    };
    if (dq < 0) dq = 0;
    if (dr < 0) dr = 0;
    int64_t m = std::min(dq, dr);
    push('M', m);
    if (dr > dq) push('D', dr - dq);
    else if (dq > dr) push('I', dq - dr);
}

// Longest increasing subsequence on hit.r with hits already sorted by q.
static void lisR(const std::vector<LHit> &h, std::vector<uint32_t> &tailidx,
                 std::vector<int32_t> &prevv, std::vector<uint32_t> &out) {
    const size_t n = h.size();
    tailidx.clear();
    tailidx.reserve(256);
    prevv.assign(n, -1);
    for (size_t i = 0; i < n; i++) {
        uint64_t r = h[i].r;
        auto it = std::lower_bound(tailidx.begin(), tailidx.end(), r,
                                   [&](uint32_t a, uint64_t v) { return h[a].r < v; });
        size_t pos = size_t(it - tailidx.begin());
        if (pos > 0) prevv[i] = int32_t(tailidx[pos - 1]);
        if (it == tailidx.end()) tailidx.push_back(uint32_t(i));
        else *it = uint32_t(i);
    }
    out.clear();
    if (tailidx.empty()) return;
    int32_t cur = int32_t(tailidx.back());
    while (cur >= 0) {
        out.push_back(uint32_t(cur));
        cur = prevv[size_t(cur)];
    }
    std::reverse(out.begin(), out.end());
}

// Query bases covered by a set of seed intervals.
static double coverLen(const std::vector<LHit> &h, const std::vector<uint32_t> &sel, int k) {
    double cov = 0;
    int64_t cur = -1;
    for (uint32_t i : sel) {
        int64_t s = int64_t(h[i].q), e = s + k;
        if (cur < 0) {
            cov += double(e - s);
            cur = e;
        } else if (s > cur) {
            cov += double(e - s);
            cur = e;
        } else if (e > cur) {
            cov += double(e - cur);
            cur = e;
        }
    }
    return cov;
}

// Result of aligning one candidate locus.
struct AlnResult {
    bool ok = false;
    int score = 0;
    int frame = 0;
    int contig = -1;
    int64_t r0 = 0, r1 = 0, q0 = 0, q1 = 0;
    std::vector<CigarOp> cig;
    double cov = 0;
};

// Align a chain of anchors: tile the query into chunks and run query-global
// banded SW on each.  `cig` is produced in frame coordinates.
static void alignChain(State &st, const Reference &ref, const SeedIndex &idx, const Engine &eng,
                       const std::vector<LHit> &A, const std::vector<uint32_t> &S, int L, int k,
                       int frame, AlnResult &ar, bool full, int target) {
    const uint8_t *qc = frame ? st.rcode.data() : st.code.data();
    const int64_t flank = LP.flank;
    int64_t qlo = std::max<int64_t>(0, int64_t(A[S[0]].q) - flank);
    int64_t qhi = std::min<int64_t>(L, int64_t(A[S.back()].q) + k + flank);
    ar.q0 = qlo;
    ar.q1 = qhi;
    std::vector<int64_t> qb;
    qb.push_back(qlo);
    {
        size_t t = 0;
        while (t < S.size()) {
            int64_t base = int64_t(A[S[t]].q);
            size_t u = t;
            while (u + 1 < S.size() && int64_t(A[S[u + 1]].q) < base + LP.chunk) u++;
            int64_t nxt =
                (u + 1 < S.size()) ? (int64_t(A[S[u]].q) + int64_t(A[S[u + 1]].q) + 1) / 2 : qhi;
            nxt = std::min<int64_t>(qhi, std::max<int64_t>(qb.back() + 1, nxt));
            qb.push_back(nxt);
            t = u + 1;
        }
    }
    int64_t prevEnd = -1, prevDiag = 0;
    int64_t r0 = -1, r1 = -1;
    std::vector<CigarOp> &cig = ar.cig;
    cig.clear();
    int total = 0;
    for (size_t ci = 0; ci + 1 < qb.size(); ci++) {
        int64_t qs = qb[ci], qe = qb[ci + 1];
        if (qe <= qs) continue;
        int64_t lo = INT64_MAX, hi = -INT64_MAX;
        int contig = -1;
        for (size_t t = 0; t < S.size(); t++) {
            int64_t aq = int64_t(A[S[t]].q);
            if (aq + k <= qs || aq >= qe) continue;
            int64_t d0 = int64_t(A[S[t]].r) - aq;
            lo = std::min(lo, d0);
            hi = std::max(hi, d0);
            if (contig < 0) contig = ref.contigAt(A[S[t]].r);
        }
        if (contig < 0) {
            lo = hi = prevDiag;
            if (prevEnd >= 0) contig = ref.contigAt(uint64_t(prevEnd));
            else continue;
        }
        int64_t cs = int64_t(ref.coff[contig]), ce = int64_t(ref.contigEnd(contig));
        int64_t mid = (lo + hi) / 2;
        int64_t half = (hi - lo) / 2 + LP.band + 2;
        if (half > LP.maxband) half = LP.maxband;
        int64_t wlo = std::max(cs, qs + mid - half);
        if (prevEnd >= 0 && prevEnd > wlo) wlo = prevEnd;
        int64_t capw = int64_t(qe - qs) + 4 * half + 64;
        int64_t whi = std::min(ce, std::min(qe + mid + half, wlo + capw));
        if (whi <= wlo) whi = std::min(ce, wlo + 2);
        int R = int(whi - wlo);
        int QL = int(qe - qs);
        if (R < 2 || QL < 1) continue;
        int band = int(std::min<int64_t>(R, half));
        st.wcode.resize(size_t(R));
        ref.copyTo(uint64_t(wlo), uint64_t(R), st.wcode.data());
        int diag = int(std::max<int64_t>(1, std::min<int64_t>(R - 1, qs + mid - wlo)));
        st.al.mism.clear();
        if (full) {
            int sc2 = bandedSw(st.wcode.data(), R, qc + qs, QL, diag, band, eng.P.sc, st.scratch,
                               &st.al, nullptr, true, 0);
            if (st.al.cig.empty()) continue;
            for (auto &o : st.al.cig) {
                if (!cig.empty() && cig.back().op == o.op) cig.back().len += o.len;
                else cig.push_back(o);
            }
            if (r0 < 0) r0 = wlo + st.al.x0;
            r1 = wlo + st.al.x1;
            prevEnd = r1;
            prevDiag = r1 - qe;
            total += (sc2 > 0 ? sc2 : st.al.score);
        } else {
            int rem = int(std::max<int64_t>(0, qhi - qe)) + int(std::max<int64_t>(0, qs - qlo));
            int ct = target > 0 ? target - total - int(eng.P.sc.match) * rem : 0;
            int sc2 = bandedSwScore(st.wcode.data(), R, qc + qs, QL, diag, band, eng.P.sc,
                                    st.scratch, ct > 0 ? ct : 0);
            if (sc2 <= 0 && ct > 0) {
                ar.score = -1;
                return;
            }
            prevEnd = qe + mid;
            prevDiag = mid;
            total += sc2;
        }
    }
    if (!full) {
        ar.ok = true;
        ar.score = total;
        ar.r0 = ar.r1 = 0;
        return;
    }
    if (r0 < 0 || cig.empty() || r1 <= r0) {
        ar.ok = false;
        return;
    }
    ar.ok = true;
    ar.score = total;
    ar.r0 = r0;
    ar.r1 = r1;
}

} // namespace

void initLongParams(int binw, int merge, int maxhits, int maxcand, double minfrac, int band,
                    int chunk, int flank, double theta, double covfrac, int maxdrift,
                    int maxband) {
    LP.bin = binw;
    LP.merge = merge;
    LP.maxhits = maxhits;
    LP.maxcand = maxcand;
    LP.minfrac = minfrac;
    LP.band = band;
    LP.chunk = chunk;
    LP.flank = flank;
    LP.theta = theta;
    LP.covfrac = covfrac;
    LP.maxdrift = maxdrift;
    LP.maxband = maxband;
}

void mapLongRead(Engine &eng, const Reference &ref, const Read &rd, std::string &out) {
    static thread_local State st;
    const SeedIndex &idx = *eng.idx;
    const int k = idx.k;
    const int L = int(rd.seq.size());
    if (GCOUNT) GLstat[0].fetch_add(1, std::memory_order_relaxed);
    auto emitUnmapped = [&]() {
        out.append(rd.name);
        out.append("\t4\t*\t0\t0\t*\t*\t0\t0\t");
        out.append(rd.seq);
        out.push_back('\t');
        out.append(rd.qual);
        out.push_back('\n');
    };
    if (L < k + 4) {
        emitUnmapped();
        return;
    }
    st.code.resize(size_t(L));
    st.rcode.resize(size_t(L));
    for (int i = 0; i < L; i++) {
        uint8_t b = char2bit(rd.seq[size_t(i)]);
        st.code[size_t(i)] = b;
        st.rcode[size_t(L - 1 - i)] = uint8_t(3 - b);
    }
    st.seeds.clear();
    emitSeedRecs(st.code.data(), nullptr, uint64_t(L), k, idx.w, idx.posbits, st.seeds, idx.stride);
    if (st.seeds.empty()) {
        if (GCOUNT) GLstat[1].fetch_add(1, std::memory_order_relaxed);
        emitUnmapped();
        return;
    }
    st.hits[0].clear();
    st.hits[1].clear();
    size_t nall = 0;
    int quota = 0;
    for (int attempt = 0; attempt < 2; attempt++) {
    nall = 0;
    st.hits[0].clear();
    st.hits[1].clear();
    bool overflow = false;
    for (const SeedRec &s : st.seeds) {
        uint32_t a, b;
        idx.lookup(s.key, a, b);
        uint32_t n = b - a;
        if (n == 0) continue;
        if (int(n) > LP.maxhits) {
            if (GCOUNT) GLstat[7].fetch_add(1, std::memory_order_relaxed);
            continue;
        }
        uint32_t step = 1;
        if (quota > 0 && int(n) > quota) step = (n + uint32_t(quota) - 1) / uint32_t(quota);
        nall += n / step;
        for (uint32_t i = a; i < b; i += step) {
            uint64_t p = idx.posOf(idx.ent[i]);
            int frame = idx.sbOf(idx.ent[i]) == s.sb ? 0 : 1;
            int64_t q = frame ? int64_t(L) - k - int64_t(s.off) : int64_t(s.off);
            if (q < 0 || q >= L) continue;
            LHit h;
            h.q = uint32_t(q);
            h.r = p;
            h.bin = int32_t(floor((double(p) - double(q)) / LP.bin));
            st.hits[frame].push_back(h);
        }
        if (nall > size_t(LP.maxall)) { overflow = true; break; }
    }
    if (!overflow || attempt == 1) break;
    quota = std::max(4, LP.maxall / std::max(1, int(st.seeds.size())));
    }
    if (GCOUNT) GLstat[6].fetch_add(uint64_t(nall), std::memory_order_relaxed);
    if (nall < 2) {
        if (GCOUNT) GLstat[2].fetch_add(1, std::memory_order_relaxed);
        emitUnmapped();
        return;
    }

    double mincov = LP.minfrac * double(L);
    const double LTHETA = LP.theta; // fraction of the perfect score per e-fold
    int ltarget = 1;
    struct Cand {
        double cov;
        AlnResult ar;
    };
    std::vector<Cand> cands;
    double topcov = 0;

    for (int frame = 0; frame < 2; frame++) {
        auto &H = st.hits[frame];
        if (H.size() < 2) continue;
        std::sort(H.begin(), H.end(), [](const LHit &a, const LHit &b) {
            return a.bin < b.bin || (a.bin == b.bin && a.q < b.q);
        });
        struct Reg {
            int32_t lo, hi;
            double score;
            size_t a, b;
        };
        std::vector<Reg> regs;
        {
            size_t i = 0;
            int32_t runstart = 0, runend = 0;
            double runscore = 0;
            size_t runa = 0;
            while (i < H.size()) {
                size_t j = i;
                int32_t bin = H[i].bin;
                while (j < H.size() && H[j].bin == bin) j++;
                double sc = double(std::min(size_t(24), j - i));
                if (i > 0 && bin - runend <= LP.merge &&
                    (bin - runstart) * LP.bin <= LP.maxdrift) {
                    runend = bin;
                    runscore += sc;
                } else {
                    if (i > 0) regs.push_back(Reg{runstart, runend, runscore, runa, i});
                    runstart = runend = bin;
                    runscore = sc;
                    runa = i;
                }
                i = j;
            }
            if (!H.empty()) regs.push_back(Reg{runstart, runend, runscore, runa, H.size()});
        }
        std::sort(regs.begin(), regs.end(),
                  [](const Reg &a, const Reg &b) { return a.score > b.score; });
        for (auto &rg : regs) {
            if (int(cands.size()) >= 3 * LP.maxcand) break;
            if (rg.score < 0.4 * regs[0].score) break;
            st.work.assign(H.begin() + long(rg.a), H.begin() + long(rg.b));
            if (st.work.size() > size_t(LP.maxlis)) {
                size_t step = (st.work.size() + size_t(LP.maxlis) - 1) / size_t(LP.maxlis);
                std::vector<LHit> tmp;
                tmp.reserve(st.work.size() / step + 2);
                for (size_t t = 0; t < st.work.size(); t += step) tmp.push_back(st.work[t]);
                st.work.swap(tmp);
            }
            std::sort(st.work.begin(), st.work.end(), [](const LHit &a, const LHit &b) {
                return a.q < b.q || (a.q == b.q && a.r < b.r);
            });
            lisR(st.work, st.tail, st.prev, st.sel);
            double cov = coverLen(st.work, st.sel, k);
            if (cov < mincov) continue;
            topcov = std::max(topcov, cov);
            if (topcov > 0 && rg.score < 0.35 * regs[0].score) break;
            if (int(cands.size()) >= LP.maxcand && cov < 0.6 * topcov) continue;
            Cand cd;
            cd.cov = cov;
            cd.ar.frame = frame;
            cd.ar.cov = cov;
            const bool first = cands.empty();
            alignChain(st, ref, idx, eng, st.work, st.sel, L, k, frame, cd.ar, first,
                       first ? 0 : ltarget);
            if (cd.ar.score < 0) {
                cd.ar.ok = true; // aborted: the true score is below the target
                cd.ar.score = ltarget;
                cd.ar.cig.clear();
            }
            if (!first && cd.ar.score > 0 && (cands.empty() || cd.ar.score > cands[0].ar.score)) {
                // beats the current leader: realign with traceback
                alignChain(st, ref, idx, eng, st.work, st.sel, L, k, frame, cd.ar, true, 0);
                if (!cd.ar.ok) continue;
            }
            if (!cd.ar.ok) continue;
            cands.push_back(std::move(cd));
            std::sort(cands.begin(), cands.end(), [](const Cand &a, const Cand &b) {
                return a.ar.score > b.ar.score;
            });
            if (!cands.empty())
                ltarget = cands[0].ar.score - int(LTHETA * double(eng.P.sc.match) * double(L) * 13.8);
            if (ltarget < 1) ltarget = 1;
        }
    }
    AlnResult bestar, secondar;
    double bestcov = 0, secondcov = 0;
    std::sort(cands.begin(), cands.end(), [](const Cand &a, const Cand &b) {
        return a.ar.score > b.ar.score || (a.ar.score == b.ar.score && a.cov > b.cov);
    });
    if (!cands.empty()) {
        bestar = std::move(cands[0].ar);
        bestcov = cands[0].cov;
        for (size_t t = 1; t < cands.size(); t++) {
            AlnResult &o = cands[t].ar;
            if (o.frame == bestar.frame) {
                int64_t ov = std::min(int64_t(o.r1), int64_t(bestar.r1)) -
                             std::max(int64_t(o.r0), int64_t(bestar.r0));
                if (ov > (bestar.r1 - bestar.r0) / 2) continue; // same locus
            }
            secondar = std::move(o);
            secondcov = cands[t].cov;
            break;
        }
    }
    if (!bestar.ok) {
        if (GCOUNT) GLstat[3].fetch_add(1, std::memory_order_relaxed);
        emitUnmapped();
        return;
    }
    // Ranking by alignment score, falling back to coverage when the score is
    // unavailable (anchor-path mode).
    double b1 = bestar.score > 0 ? double(bestar.score) : bestcov * double(eng.P.sc.match);
    double b2 = 0;
    if (secondar.ok) b2 = secondar.score > 0 ? double(secondar.score) : secondcov * double(eng.P.sc.match);
    int mapq;
    {
        double d = b1 - b2;
        double th = LP.theta * double(eng.P.sc.match) * double(L);
        if (th < 30) th = 30;
        mapq = d >= th * 13.8 ? 60 : int(4.343 * d / th);
        if (mapq > 60) mapq = 60;
        if (mapq < 0) mapq = 0;
        if (!secondar.ok) mapq = 60;
    }

    // Clip amounts in frame coordinates, then flip for the stored read.
    int64_t leadF = std::max<int64_t>(0, bestar.q0);
    int64_t trailF = std::max<int64_t>(0, int64_t(L) - bestar.q1);
    std::vector<CigarOp> full;
    auto pushop = [&](char op, int64_t n) {
        if (n <= 0) return;
        if (!full.empty() && full.back().op == op) full.back().len += uint32_t(n);
        else full.push_back(CigarOp{uint32_t(n), op});
    };
    if (bestar.frame) {
        pushop('S', trailF);
        for (auto it = bestar.cig.rbegin(); it != bestar.cig.rend(); ++it) pushop(it->op, it->len);
        pushop('S', leadF);
        // reference span of the stored record is the same interval
        if (trailF + leadF > 0) {
        }
    } else {
        pushop('S', leadF);
        for (auto &o : bestar.cig) pushop(o.op, o.len);
        pushop('S', trailF);
    }
    // Make the CIGAR consume exactly L query bases.
    for (int guard = 0; guard < 6; guard++) {
        int64_t ql = 0, rl = 0;
        for (auto &o : full) {
            if (o.op == 'M' || o.op == 'I' || o.op == 'S') ql += o.len;
            if (o.op == 'M' || o.op == 'D' || o.op == 'N') rl += o.len;
        }
        int64_t d = int64_t(L) - ql;
        if (d == 0) break;
        if (d > 0) {
            if (!full.empty() && full.back().op == 'S') full.back().len += uint32_t(d);
            else if (!full.empty() && full.front().op == 'S') full.front().len += uint32_t(d);
            else full.insert(full.begin(), CigarOp{uint32_t(d), 'S'});
        } else {
            int64_t need = -d;
            for (int t = int(full.size()) - 1; t >= 0 && need > 0; t--) {
                if (full[size_t(t)].op == 'S') {
                    int64_t cut = std::min<int64_t>(need, full[size_t(t)].len);
                    full[size_t(t)].len -= uint32_t(cut);
                    need -= cut;
                }
            }
            while (!full.empty() && full.back().len == 0) full.pop_back();
            while (!full.empty() && full.front().len == 0) full.erase(full.begin());
        }
    }
    int64_t rl = 0, ql = 0;
    for (auto &o : full) {
        if (o.op == 'M' || o.op == 'D' || o.op == 'N') rl += o.len;
        if (o.op == 'M' || o.op == 'I' || o.op == 'S') ql += o.len;
    }
    if (rl <= 0 || ql != L) {
        emitUnmapped();
        return;
    }
    int contig = ref.contigAt(uint64_t(bestar.r0));
    if (contig < 0) {
        emitUnmapped();
        return;
    }
    int64_t pos = bestar.r0 - int64_t(ref.coff[size_t(contig)]);
    if (pos < 0) pos = 0;
    int flag = bestar.frame ? 0x10 : 0;
    out.append(rd.name);
    out.push_back('\t');
    appU(out, uint32_t(flag));
    out.push_back('\t');
    out.append(ref.names[size_t(contig)]);
    out.push_back('\t');
    appU(out, uint64_t(pos + 1));
    out.push_back('\t');
    appU(out, uint32_t(mapq));
    out.push_back('\t');
    appCigar(out, full, flag);
    out.append("\t*\t0\t0\t");
    appSamRead(out, rd.seq, rd.qual, flag);
    if (getenv("LS_TAGS")) {
        char tb[96];
        snprintf(tb, sizeof tb, "\tCS:Z:c%d_s%d_q%d", int(bestcov), int(secondcov), int(b2));
        out.append(tb);
    }
    out.push_back('\n');
    if (GCOUNT) GLstat[5].fetch_add(1, std::memory_order_relaxed);
}
