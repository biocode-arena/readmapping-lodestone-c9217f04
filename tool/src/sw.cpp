#include "sw.h"

#include <algorithm>
#include <cstring>

namespace {
constexpr int16_t NEGINF = -16000;
}

// Cell (j,i) holds an alignment score where query[0..j) is aligned against a
// substring of the reference window ending just before window coordinate
// x(j,i) = j + diag - band + i.  Columns whose reference base lies outside the
// window are pinned to -inf, so the inner loop needs no boundary test.
int bandedSw(const uint8_t *rb, int R, const uint8_t *q, int L, int diag, int band,
             const Scoring &sc, SwScratch &scratch, Aln *out, const int16_t *mmpen, bool qglobal,
             int target) {
    const int W = 2 * band + 1;
    const int S = W + 2; // one guard column on each side
    const size_t cells = size_t(L + 1) * size_t(S);
    scratch.ensure(cells, size_t(W));
    int16_t *M = scratch.m.data();
    int16_t *XI = scratch.x.data();
    int16_t *YI = scratch.y.data();
    const int16_t go = sc.go, ge = sc.ge;
    const int match = sc.match, npen = sc.npen;

    int16_t *r0m = M, *r0x = XI, *r0y = YI;
    for (int i = 0; i < S; i++) {
        r0m[i] = 0;
        r0x[i] = NEGINF;
        r0y[i] = NEGINF;
    }
    r0m[0] = r0m[W + 1] = NEGINF;
    int best = qglobal ? int(NEGINF) : 0, bj = L, bi = band, bt = 0;
    for (int j = 1; j <= L; j++) {
        const int off = j + diag - band; // window coordinate of column 0
        const int qb = q[j - 1];
        const int negpen = -(mmpen ? int(mmpen[size_t(j - 1)]) : int(-sc.mismatch));
        int ilo = 1 - off;
        if (ilo < 0) ilo = 0;
        int ihi = R + 1 - off;
        if (ihi > W) ihi = W;
        const int16_t *pm = M + size_t(j - 1) * S;
        const int16_t *px = XI + size_t(j - 1) * S;
        const int16_t *py = YI + size_t(j - 1) * S;
        int16_t *cm = M + size_t(j) * S;
        int16_t *cx = XI + size_t(j) * S;
        int16_t *cy = YI + size_t(j) * S;
        // Columns outside the window (and the two guard columns) are pinned to -inf.
        for (int i = 0; i <= ilo; i++) {
            cm[i] = NEGINF;
            cx[i] = NEGINF;
            cy[i] = NEGINF;
        }
        for (int i = ihi + 1; i < S; i++) {
            cm[i] = NEGINF;
            cx[i] = NEGINF;
            cy[i] = NEGINF;
        }
        int rowmax = NEGINF;
        const bool track = !qglobal || j == L;
        const uint8_t *rbp = rb + off - 1;
        // The recurrence along the row is kept in registers; only the previous
        // row and the current row's diagonal neighbours are loaded.
        int cm_prev = cm[ilo];
        int cx_prev = cx[ilo];
        int cy_prev = cy[ilo];
        for (int i = ilo; i < ihi; i++) {
            const int k = i + 1;
            const int r = rbp[i];
            const int sc_ = (r == qb) ? match : (r == 4 ? npen : negpen);
            int d = pm[k];
            if (px[k] > d) d = px[k];
            if (py[k] > d) d = py[k];
            if (d < 0 && !qglobal) d = 0;
            const int m = sc_ + d;
            int xv = px[k + 1] + ge;
            int yv = pm[k + 1] + go;
            if (py[k + 1] + go > yv) yv = py[k + 1] + go;
            if (yv > xv) xv = yv;
            int zv = cy_prev + ge;
            int w2 = cm_prev + go;
            if (cx_prev + go > w2) w2 = cx_prev + go;
            if (w2 > zv) zv = w2;
            cm[k] = int16_t(m);
            cx[k] = int16_t(xv);
            cy[k] = int16_t(zv);
            cm_prev = m;
            cx_prev = xv;
            cy_prev = zv;
            if (m > rowmax) rowmax = m;
            if (track) {
                if (m > best) { best = m; bj = j; bi = k; bt = 0; }
                if (xv > best) { best = xv; bj = j; bi = k; bt = 1; }
                if (zv > best) { best = zv; bj = j; bi = k; bt = 2; }
            }
        }
        if (rowmax == NEGINF) continue;
        if (target > 0 && !qglobal && rowmax + int(sc.match) * (L - j) < target) {
            if (out) out->score = 0;
            return 0;
        }
    }
    if (qglobal) best = std::max(best, 0);
    if (out) out->score = best;
    if (!out || (!qglobal && best <= 0)) return best;
    if (bj <= 0) {
        out->cig.clear();
        out->x0 = out->x1 = out->y0 = out->y1 = 0;
        return best;
    }

    // Traceback.
    std::vector<CigarOp> &rev = scratch.rev;
    int klo = bi, khi = bi;
    rev.clear();
    if (rev.capacity() < size_t(L + 2)) rev.reserve(size_t(L + 2));
    int j = bj, k = bi, t = bt;
    const int x1 = bj + diag - band + (bi - 1);
    const int y1 = bj;
    int guard = 0, gmax = 4 * (L + R) + 32;
    while (guard++ < gmax) {
        if (k < klo) klo = k;
        if (k > khi) khi = k;
        if (t == 0) {
            if (j <= 0) break;
            const int xs = j + diag - band + (k - 1) - 1;
            int s;
            if (xs < 0 || xs >= R) s = NEGINF;
            else if (rb[xs] == 4) s = npen;
            else s = (rb[xs] == q[j - 1]) ? match
                                          : -(mmpen ? int(mmpen[size_t(j - 1)]) : int(-sc.mismatch));
            if (!rev.empty() && rev.back().op == 'M') rev.back().len++;
            else rev.push_back(CigarOp{1, 'M'});
            if (out && !out->mism.empty()) out->mism[j - 1] = uint8_t(s < 0);
            int d = int(M[size_t(j) * S + k]) - s;
            j--;
            if (d <= 0 && !(qglobal && j > 0)) break;
            const size_t p = size_t(j) * S + k;
            if (int(M[p]) == d) t = 0;
            else if (int(XI[p]) == d) t = 1;
            else if (int(YI[p]) == d) t = 2;
            else break;
        } else if (t == 1) {
            if (j <= 0 || k + 1 >= S) break;
            if (!rev.empty() && rev.back().op == 'I') rev.back().len++;
            else rev.push_back(CigarOp{1, 'I'});
            const int cur = XI[size_t(j) * S + k];
            const size_t p = size_t(j - 1) * S + (k + 1);
            j--;
            k++;
            if (int(XI[p]) + ge == cur) t = 1;
            else if (int(M[p]) + go == cur) t = 0;
            else if (int(YI[p]) + go == cur) t = 2;
            else break;
        } else {
            if (k <= 0) break;
            if (!rev.empty() && rev.back().op == 'D') rev.back().len++;
            else rev.push_back(CigarOp{1, 'D'});
            const int cur = YI[size_t(j) * S + k];
            const size_t p = size_t(j) * S + (k - 1);
            k--;
            if (int(YI[p]) + ge == cur) t = 2;
            else if (int(M[p]) + go == cur) t = 0;
            else if (int(XI[p]) + go == cur) t = 1;
            else break;
        }
    }
    out->edge = (klo <= 1 || khi >= W); // path touched a band edge
    const int x0 = j + diag - band + (k - 1);
    const int y0 = j;
    out->cig.clear();
    for (auto it = rev.rbegin(); it != rev.rend(); ++it) {
        // rev holds run-length encoded ops in reverse order
        if (!out->cig.empty() && out->cig.back().op == it->op) out->cig.back().len += it->len;
        else out->cig.push_back(*it);
    }
    out->x0 = x0;
    out->x1 = x1;
    out->y0 = y0;
    out->y1 = y1;
    return best;
}


int bandedSwScore(const uint8_t *rb, int R, const uint8_t *q, int L, int diag, int band,
                  const Scoring &sc, SwScratch &scratch, int target) {
    const int W = 2 * band + 1;
    const int S = W + 2;
    scratch.ensureRows(size_t(S));
    int16_t *buf = scratch.row2.data();
    int16_t *pm = buf, *px = buf + S, *py = buf + 2 * S;
    int16_t *cm = buf + 3 * S, *cx = buf + 4 * S, *cy = buf + 5 * S;
    const int16_t go = sc.go, ge = sc.ge;
    const int match = sc.match, npen = sc.npen;
    for (int i = 0; i < S; i++) {
        pm[i] = (i == 0 || i == W + 1) ? NEGINF : 0;
        px[i] = NEGINF;
        py[i] = NEGINF;
    }
    int best = int(NEGINF);
    for (int j = 1; j <= L; j++) {
        const int off = j + diag - band;
        const int qb = q[j - 1];
        const int negpen = int(-sc.mismatch);
        int ilo = 1 - off;
        if (ilo < 0) ilo = 0;
        int ihi = R + 1 - off;
        if (ihi > W) ihi = W;
        for (int i = 0; i < S; i++) {
            cm[i] = NEGINF;
            cx[i] = NEGINF;
            cy[i] = NEGINF;
        }
        int rowmax = NEGINF;
        for (int i = ilo; i < ihi; i++) {
            const int x = off - 1 + i;
            const int k = i + 1;
            const int s = (rb[x] == qb) ? match : (rb[x] == 4 ? npen : negpen);
            int d = pm[k];
            if (px[k] > d) d = px[k];
            if (py[k] > d) d = py[k];
            const int m = s + (d < 0 ? 0 : d);
            int xv = px[k + 1] + ge;
            int yv = pm[k + 1] + go;
            if (py[k + 1] + go > yv) yv = py[k + 1] + go;
            if (yv > xv) xv = yv;
            int zv = cy[k - 1] + ge;
            int w2 = cm[k - 1] + go;
            if (cx[k - 1] + go > w2) w2 = cx[k - 1] + go;
            if (w2 > zv) zv = w2;
            cm[k] = int16_t(m);
            cx[k] = int16_t(xv);
            cy[k] = int16_t(zv);
            if (m > rowmax) rowmax = m;
        }
        if (rowmax == NEGINF) continue;
        if (target > 0 && rowmax + match * (L - j) < target) return 0;
        int16_t *t;
        t = pm; pm = cm; cm = t;
        t = px; px = cx; cx = t;
        t = py; py = cy; cy = t;
        best = rowmax;
    }
    if (best < 0) best = 0;
    return best;
}




void endSweep(std::vector<CigarOp> &cig, const uint8_t *rb, int R, const uint8_t *q, int L,
              int &x0, int &x1, int &y0, int &y1, const Scoring &sc, const int16_t *mmpen,
              std::vector<uint8_t> *mism, int qtrim) {
    (void)qtrim; // the gain criterion below already bounds the extension
    // 5' end
    int gain = 0, n = 0;
    while (y0 > 0 && x0 > 0) {
        const int r = rb[x0 - 1];
        const int qb = q[y0 - 1];
        const int mp = mmpen ? int(mmpen[size_t(y0 - 1)]) : int(-sc.mismatch);
        gain += (r == qb) ? int(sc.match) : ((r == 4) ? int(sc.npen) : -mp);
        if (gain < 0) break;
        x0--;
        y0--;
        if (mism && !mism->empty()) mism->at(size_t(y0)) = uint8_t(r == qb ? 0 : 1);
        n++;
    }
    if (n > 0) {
        if (!cig.empty() && cig.front().op == 'M') cig.front().len += uint32_t(n);
        else cig.insert(cig.begin(), CigarOp{uint32_t(n), 'M'});
    }
    // 3' end
    int gain3 = 0, n3 = 0;
    while (y1 < L && x1 < R) {
        const int r = rb[x1];
        const int qb = q[y1];
        const int mp = mmpen ? int(mmpen[size_t(y1)]) : int(-sc.mismatch);
        gain3 += (r == qb) ? int(sc.match) : ((r == 4) ? int(sc.npen) : -mp);
        if (gain3 < 0) break;
        if (mism && !mism->empty()) mism->at(size_t(y1)) = uint8_t(r == qb ? 0 : 1);
        x1++;
        y1++;
        n3++;
    }
    if (n3 > 0) {
        if (!cig.empty() && cig.back().op == 'M') cig.back().len += uint32_t(n3);
        else cig.push_back(CigarOp{uint32_t(n3), 'M'});
    }
}
