#include "reference.h"

#include <cstdio>

#include "fastx.h"

namespace {
struct Ctx {
    Reference *ref;
};

void addRecord(const char *name, const char *seq, size_t n, void *vctx) {
    Ctx *c = static_cast<Ctx *>(vctx);
    Reference &r = *c->ref;
    uint64_t start = r.total;
    r.names.emplace_back(name);
    r.coff.push_back(start);
    r.clen.push_back(n);
    r.total += n;
    r.seqGrow(size_t(r.total + 64));
    r.markRange(start, seq, n);
}
} // namespace

bool Reference::load(const char *path) {
    seq_.clear();
    total = 0;
    Ctx c{this};
    if (!fastaEach(path, addRecord, &c)) return false;
    if (names.empty()) return false;
    int bits = 1;
    while ((1ull << bits) < 2 * (total + (1ull << 20) + 4096)) bits++;
    if (bits < 20) bits = 20;
    if (bits > 40) bits = 40;
    posbits = bits;
    return true;
}
