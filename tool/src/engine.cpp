#include "engine.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "util.h"

std::atomic<uint64_t> Gstat[8];
std::atomic<uint64_t> GCnt[6]; // reads, sw calls, loci, hits, seeds, dp cells
bool GCOUNT = false;           // the counters are only wanted under LODESTONE_VERBOSE
double GSNP = 0.02;
double GAVGPEN = 13.0;
double GPPDSC = 7.9;
// 0 reads, 1 no seeds, 2 no hits, 3 no loci, 4 no aligned hit above threshold, 5 mapped,
// 6 no-hit because every seed was frequency capped, 7 no-hit because no seed occurred

// Mismatch penalty by base quality, recomputed only when the divergence
// estimate changes (pow/log per base would otherwise dominate read packing).
namespace {
struct PenTable {
    int16_t v[64];
    double pi = -1.0;
    int ppd_key = -1;
    void build(double pi_, double ppd) {
        pi = pi_;
        ppd_key = int(ppd * 100);
        for (int Q = 0; Q < 64; Q++) {
            int qq = Q < 2 ? 2 : (Q > 45 ? 45 : Q);
            double e = std::pow(10.0, -0.1 * qq);
            double pm = pi + e * (1.0 - pi);
            double pk = (1.0 - pi) * (1.0 - e);
            double pen = ppd * (std::log10(pk) - std::log10(pm));
            if (pen < 2.0) pen = 2.0;
            if (pen > 40.0) pen = 40.0;
            v[Q] = int16_t(pen + 0.5);
        }
    }
};
PenTable GPEN;
} // namespace

void packRead(const Read &rd, ShortReadState &st) {
    if (GPEN.pi != GSNP || GPEN.ppd_key != int(GPPDSC * 100)) {
        GPEN.build(GSNP, GPPDSC);
        double sum = 0;
        for (int Q = 2; Q <= 45; Q++) sum += GPEN.v[Q];
        GAVGPEN = sum / 44.0;
    }
    const int L = int(rd.seq.size());
    st.code.resize(size_t(L));
    st.rcode.resize(size_t(L));
    if (st.mmpen.size() < size_t(L)) {
        st.mmpen.resize(size_t(L));
        st.rmmpen.resize(size_t(L));
    }
    for (int i = 0; i < L; i++) {
        uint8_t b = char2bit(rd.seq[size_t(i)]);
        st.code[size_t(i)] = b;
        st.rcode[size_t(L - 1 - i)] = uint8_t(3 - b);
        int Q = int(rd.qual[size_t(i)]) - 33;
        if (Q < 0) Q = 0;
        if (Q > 63) Q = 63;
        st.mmpen[size_t(i)] = GPEN.v[Q];
        st.rmmpen[size_t(L - 1 - i)] = st.mmpen[size_t(i)];
    }
}

// Reverse the op order for the opposite read orientation; column kinds are
// unchanged because a query-only column stays query-only.
static void reverseCigar(const std::vector<CigarOp> &in, std::vector<CigarOp> &out) {
    out.clear();
    out.reserve(in.size());
    for (auto it = in.rbegin(); it != in.rend(); ++it) {
        if (!out.empty() && out.back().op == it->op) out.back().len += it->len;
        else out.push_back(CigarOp{it->len, it->op});
    }
}

static inline bool sameLocus(const Locus &a, const Locus &b) {
    if (a.contig != b.contig || a.strand != b.strand) return false;
    // identical alignment body => the same placement
    int64_t s1 = a.x0, e1 = a.x1, s2 = b.x0, e2 = b.x1;
    int64_t ov = std::min(e1, e2) - std::max(s1, s2);
    if (ov <= 0) return false;
    return 2 * ov >= (e1 - s1) + (e2 - s2) - ov;
}

void Engine::collectHits(ShortReadState &st, int L, int contig, int64_t lo, int64_t hi, bool filter,
                         int &ntrunc) {
    const int k = idx->k;
    st.hits[0].clear();
    st.hits[1].clear();
    st.nzero = st.ncap = 0;
    int quota = 0; // 0 keeps every hit of every seed
    for (int attempt = 0; attempt < 2; attempt++) {
        bool overflow = false;
        for (const SeedRec &s : st.seeds) {
            uint32_t a, b;
            idx->lookup(s.key, a, b);
            uint32_t n = b - a;
            if (n == 0) { if (!filter) st.nzero++; continue; }
            if (!filter && int(n) > P.maxhits) { st.ncap++; continue; }
            int o = idx->sbOf(idx->ent[a]) == s.sb ? 0 : 1;
            (void)o;
            uint32_t step = 1;
            if (quota > 0 && int(n) > quota) step = (n + uint32_t(quota) - 1) / uint32_t(quota);
            for (uint32_t i = a; i < b; i += step) {
                uint64_t p = idx->posOf(idx->ent[i]);
                if (filter) {
                    if (int(ref->contigAt(p)) != contig) continue;
                    if (int64_t(p) < lo || int64_t(p) > hi) continue;
                }
                int fr = idx->sbOf(idx->ent[i]) == s.sb ? 0 : 1;
                int64_t proj = fr ? int64_t(p) + k - L + int64_t(s.off) : int64_t(p) - int64_t(s.off);
                st.hits[fr].push_back({proj, s.off});
            }
            if (!filter && st.hits[0].size() + st.hits[1].size() > size_t(P.maxhitsread)) {
                overflow = true;
                break;
            }
        }
        if (!overflow || attempt == 1 || filter) {
            if (overflow) ntrunc = 1;
            break;
        }
        // too many hits: restart and keep an even strided sample per seed
        quota = std::max(4, P.maxhitsread / std::max(1, int(st.seeds.size())));
        st.hits[0].clear();
        st.hits[1].clear();
    }
}

void Engine::clusterHits(ShortReadState &st, int L, int &ntrunc) {
    const int k = idx->k;
    st.loci.clear();
    for (int o = 0; o < 2; o++) {
        auto &H = st.hits[o];
        if (H.empty()) continue;
        std::sort(H.begin(), H.end());
        st.offcnt.assign(size_t(L) + 1, 0);
        st.peaks.clear();
        int distinct = 0;
        size_t j = 0;
        const size_t n = H.size();
        for (size_t i = 0; i < n; i++) {
            if (i > 0) {
                uint32_t off = H[i - 1].second;
                if (--st.offcnt[off] == 0) distinct--;
            }
            while (j < n && H[j].first - H[i].first <= P.cluswin) {
                if (st.offcnt[H[j].second]++ == 0) distinct++;
                j++;
            }
            st.peaks.push_back({H[i].first, distinct, int(j - i > 0 ? H[j - 1].first - H[i].first : 0)});
        }
        std::sort(st.peaks.begin(), st.peaks.end(),
                  [](const ShortReadState::Peak &a, const ShortReadState::Peak &b) {
                      return a.distinct > b.distinct || (a.distinct == b.distinct && a.proj < b.proj);
                  });
        for (auto &pk : st.peaks) {
            if (pk.distinct < P.minvotes) break;
            if (int(st.loci.size()) >= 3 * P.maxloci) { ntrunc = 1; break; }
            bool dup = false;
            for (auto &l : st.loci)
                if (l.strand == o && std::abs(l.proj - pk.proj) <= P.cluswin) { dup = true; break; }
            if (dup) continue;
            int64_t anchor = pk.proj + k;
            if (anchor < 0 || anchor >= int64_t(ref->total)) continue;
            Locus l;
            l.spread = pk.spread;
            l.proj = pk.proj;
            l.strand = uint8_t(o);
            l.votes = pk.distinct;
            l.contig = ref->contigAt(uint64_t(anchor));
            st.loci.push_back(std::move(l));
        }
    }
}

void Engine::alignLocus(ShortReadState &st, Locus &lo, int band, bool wide) {
    runSw(st, lo, band, wide);
    if (wide && lo.edge && band < P.band && P.adaptband) {
        // the band clipped the true alignment: redo it wider
        runSw(st, lo, std::min(P.band, band * 3), wide);
        if (lo.edge && band * 3 < P.band) runSw(st, lo, P.band, wide);
    }
}

void Engine::runSw(ShortReadState &st, Locus &lo, int band, bool wide) {
    const int L = int(st.code.size());
    lo.wide = wide;
    int c = lo.contig;
    if (c < 0) { lo.score = -1; lo.aligned = true; return; }
    int64_t cs = int64_t(ref->coff[c]), ce = cs + int64_t(ref->clen[c]);
    int64_t proj = std::max(cs, std::min(ce - 1, lo.proj));
    int64_t xlo = std::max(cs, proj - band);
    int64_t xhi = std::min(ce, proj + L + band);
    int R = int(xhi - xlo);
    if (R < 8) { lo.score = -1; lo.aligned = true; return; }
    wcode_.resize(size_t(R));
    ref->copyTo(uint64_t(xlo), uint64_t(R), wcode_.data());
    const uint8_t *q = lo.strand ? st.rcode.data() : st.code.data();
    int diag = int(proj - xlo);
    if (diag > R) diag = R;
    Aln a;
    a.mism.assign(size_t(L), 0);
    const int16_t *pen = lo.strand ? st.rmmpen.data() : st.mmpen.data();
    if (GCOUNT) {
        GCnt[1].fetch_add(1, std::memory_order_relaxed);
        GCnt[5].fetch_add(uint64_t(L) * uint64_t(2 * band + 1), std::memory_order_relaxed);
    }
    bandedSw(wcode_.data(), R, q, L, diag, band, P.sc, scratch_, &a, pen);
    lo.aligned = true;
    lo.score = a.score;
    lo.x0 = a.x0;
    lo.x1 = a.x1;
    lo.y0 = a.y0;
    lo.y1 = a.y1;
    lo.cig.swap(a.cig);
    lo.mism.swap(a.mism);
    lo.edge = a.edge;
    if (!lo.cig.empty() && (lo.y0 > 0 || lo.y1 < L) && P.qtrim > 0) {
        // extend the clipped ends inside the window, then shift to global coords
        endSweep(lo.cig, wcode_.data(), R, q, L, lo.x0, lo.x1, lo.y0, lo.y1, P.sc, pen, &lo.mism,
                 P.qtrim);
    }
    lo.x0 += int(xlo);
    lo.x1 += int(xlo);
}

void Engine::collectAlts(ShortReadState &st, int L, std::vector<AlnHit> &alts) {
    if (st.loci.empty()) return;
    std::sort(st.loci.begin(), st.loci.end(),
              [](const Locus &a, const Locus &b) { return a.votes > b.votes; });
    // Candidates are ordered by seed vote; each is aligned with the full band.
    // Once a candidate is clearly weaker than the leader (score bound from its
    // vote count) it is skipped, and remaining candidates only lower confidence.
    int nalign = 0;
    const int bestvotes = st.loci.empty() ? 0 : st.loci[0].votes;
    for (size_t i = 0; i < st.loci.size(); i++) {
        Locus &lo = st.loci[i];
        if (nalign >= 2 && lo.votes < P.votefrac * bestvotes) continue;
        if (nalign >= P.maxloci) {
            for (size_t t = i; t < st.loci.size(); t++)
                if (st.loci[t].votes >= 2) st.loci[t].votes = -1;
            break;
        }
        bool dup = false;
        for (int t = 0; t < nalign; t++)
            if (sameLocus(st.loci[t], lo)) { dup = true; break; }
        if (dup) continue;
        int b = P.band2;
        if (nalign < 2) {
            b = P.adaptband ? std::min(P.band, std::max(P.band2, lo.spread + P.bandpad)) : P.band;
        }
        alignLocus(st, lo, b, nalign < 2);
        nalign++;
    }
    // The winning placement must not come from a narrow band.
    {
        Locus *lead = nullptr;
        for (size_t i = 0; i < st.loci.size(); i++) {
            Locus &l = st.loci[i];
            if (!l.aligned || l.score <= 0) continue;
            if (!lead || l.score > lead->score) lead = &l;
        }
        if (lead && !lead->wide) alignLocus(st, *lead, P.band, true);
    }
    std::vector<Locus *> al;
    for (auto &l : st.loci)
        if (l.aligned && l.score > 0) al.push_back(&l);
    // Ties go to the locus with the stronger seed support, then to the lower
    // reference position, which matches how the vote is distributed in practice.
    std::sort(al.begin(), al.end(), [](Locus *a, Locus *b) {
        if (a->score != b->score) return a->score > b->score;
        if (a->votes != b->votes) return a->votes > b->votes;
        if (a->contig != b->contig) return a->contig < b->contig;
        return a->x0 < b->x0;
    });
    const int perfect = int(P.sc.match) * L;
    for (size_t i = 0; i < al.size(); i++) {
        Locus *l = al[i];
        if (l->score * 100 < perfect * P.minscorefrac) continue;
        AlnHit h;
        h.score = l->score;
        h.contig = l->contig;
        h.strand = l->strand;
        h.votes = l->votes;
        h.rstart = l->x0;
        h.rlen = l->x1 - l->x0;
        int qs, qe;
        if (l->strand) {
            qs = L - l->y1;
            qe = L - l->y0;
            reverseCigar(l->cig, h.cig);
            h.mism.assign(size_t(L), 0);
            for (int t = 0; t < L; t++) h.mism[size_t(t)] = l->mism[size_t(L - 1 - t)];
        } else {
            qs = l->y0;
            qe = l->y1;
            h.cig = l->cig;
            h.mism = l->mism;
        }
        h.qstart = qs;
        h.qend = qe;
        int rb = 0, rl2 = 0;
        for (const CigarOp &c : h.cig) {
            if (c.op == 'M' || c.op == 'I') rb += int(c.len);
            if (c.op == 'M' || c.op == 'D') rl2 += int(c.len);
        }
        h.qend = qs + rb;
        h.rlen = rl2;
        for (size_t t = 0; t < al.size(); t++) {
            if (t == i) continue;
            if (sameLocus(*al[t], *l)) continue;
            if (al[t]->score >= l->score - 1) h.ncomp++;
        }
        if (l->votes < 0) h.ncomp += 100; // unscored competitor
        alts.push_back(std::move(h));
    }
}

void Engine::mapShort(ShortReadState &st, const Read &rd, std::vector<AlnHit> &alts, int &ntrunc) {
    const int L = int(st.code.size());
    const int k = idx->k;
    alts.clear();
    ntrunc = 0;
    Gstat[0].fetch_add(1, std::memory_order_relaxed);
    if (L < k + 2) return;
    st.seeds.clear();
    emitSeedRecs(st.code.data(), nullptr, uint64_t(L), idx->k, idx->w, idx->posbits, st.seeds,
                 idx->stride);
    if (st.seeds.empty()) { Gstat[1].fetch_add(1, std::memory_order_relaxed); return; }
    GCnt[0].fetch_add(1, std::memory_order_relaxed);
    GCnt[4].fetch_add(uint64_t(st.seeds.size()), std::memory_order_relaxed);
    collectHits(st, L, -1, 0, 0, false, ntrunc);
    if (st.hits[0].empty() && st.hits[1].empty()) {
        if (GCOUNT) {
            Gstat[2].fetch_add(1, std::memory_order_relaxed);
            if (st.ncap > st.nzero) Gstat[6].fetch_add(1, std::memory_order_relaxed);
            else Gstat[7].fetch_add(1, std::memory_order_relaxed);
        }
        return;
    }
    clusterHits(st, L, ntrunc);
    if (GCOUNT) {
        GCnt[2].fetch_add(uint64_t(st.loci.size()), std::memory_order_relaxed);
        GCnt[3].fetch_add(uint64_t(st.hits[0].size() + st.hits[1].size()), std::memory_order_relaxed);
    }
    if (st.loci.empty()) {
        if (GCOUNT) Gstat[3].fetch_add(1, std::memory_order_relaxed);
        return;
    }
    collectAlts(st, L, alts);
    if (GCOUNT) {
        if (alts.empty()) Gstat[4].fetch_add(1, std::memory_order_relaxed);
        else Gstat[5].fetch_add(1, std::memory_order_relaxed);
    }
    (void)rd;
}

void Engine::rescueWindow(ShortReadState &st, const Read &rd, int contig, int64_t lo, int64_t hi,
                          std::vector<AlnHit> &alts) {
    const int L = int(st.code.size());
    alts.clear();
    if (st.seeds.empty()) {
        st.seeds.clear();
        emitSeedRecs(st.code.data(), nullptr, uint64_t(L), idx->k, idx->w, idx->posbits, st.seeds,
                     idx->stride);
        if (st.seeds.empty()) return;
    }
    int ntrunc = 0;
    collectHits(st, L, contig, lo, hi, true, ntrunc);
    if (st.hits[0].empty() && st.hits[1].empty()) return;
    clusterHits(st, L, ntrunc);
    collectAlts(st, L, alts);
}
