#include "fastx.h"

#include <cstring>

#include "util.h"

void FastqParser::push(const char *data, size_t n) {
    buf_.append(data, n);
    while (parseOne()) {}
}

// A record is four lines: @name, seq, +, qual.  We only need the name up to the
// first whitespace, and the seq/qual lines verbatim.
bool FastqParser::parseOne() {
    size_t p = buf_.find('\n');
    if (p == std::string::npos) return false;
    if (buf_[0] != '@') {
        // Recover: scan forward for a line that starts with '@'.
        size_t q = buf_.find("\n@", p);
        if (q == std::string::npos) { buf_.clear(); return false; }
        buf_.erase(0, q + 1);
        p = buf_.find('\n');
        if (p == std::string::npos) return false;
    }
    // need four lines
    size_t l1 = p + 1;
    size_t l2 = buf_.find('\n', l1);
    if (l2 == std::string::npos) return false;
    size_t l3 = buf_.find('\n', l2 + 1);
    if (l3 == std::string::npos) return false;
    size_t l4 = buf_.find('\n', l3 + 1);
    if (l4 == std::string::npos) return false;
    Record r;
    size_t hs = 1;
    size_t he = hs;
    while (he < p && buf_[he] != ' ' && buf_[he] != '\t' && buf_[he] != '\r') he++;
    r.name.assign(buf_, hs, he - hs);
    size_t se = l2;
    if (se > l1 && buf_[se - 1] == '\r') se--;
    r.seq.assign(buf_, l1, se - l1);
    size_t qe = l4;
    if (qe > l3 + 1 && buf_[qe - 1] == '\r') qe--;
    r.qual.assign(buf_, l3 + 1, qe - (l3 + 1));
    total_++;
    recs_.push_back(std::move(r));
    buf_.erase(0, l4 + 1);
    out_ = out_; // keep index
    return true;
}

bool FastqParser::next(Record &r) {
    if (out_ >= recs_.size()) return false;
    r = std::move(recs_[out_]);
    recs_[out_] = Record{};
    out_++;
    if (out_ * 2 >= recs_.size() && out_ > 8192) {
        recs_.erase(recs_.begin(), recs_.begin() + out_);
        out_ = 0;
    }
    return true;
}

struct SinkCtx {
    FastqParser *parser;
};

static bool fqSink(const char *data, size_t n, void *ctx) {
    static_cast<SinkCtx *>(ctx)->parser->push(data, n);
    return true;
}

bool readFastqFile(const char *path, FastqParser &parser, bool &ok) {
    fgz::Inflate inf;
    SinkCtx ctx{&parser};
    ok = inf.file(path, fqSink, &ctx);
    return ok;
}

struct FastaCtx {
    void (*fn)(const char *, const char *, size_t, void *);
    void *user;
    std::string name;
    std::string seq;
};

static bool fastaSink(const char *data, size_t n, void *vctx) {
    FastaCtx *c = static_cast<FastaCtx *>(vctx);
    c->seq.append(data, n);
    return true;
}

// The reference is read whole; a callback emits each record.
bool fastaEach(const char *path, void (*fn)(const char *name, const char *seq, size_t n, void *ctx),
               void *ctx) {
    std::string raw;
    bool ok = true;
    if (fgz::readFile(path, raw)) {
        // plain text
    } else {
        return false;
    }
    FastaCtx c;
    c.fn = fn;
    c.user = ctx;
    size_t i = 0;
    while (i < raw.size()) {
        if (raw[i] != '>') { i++; continue; }
        size_t e = raw.find('\n', i);
        if (e == std::string::npos) e = raw.size();
        size_t hs = i + 1, he = hs;
        while (he < e && raw[he] != ' ' && raw[he] != '\t' && raw[he] != '\r' && raw[he] != '\n') he++;
        std::string name(raw, hs, he - hs);
        size_t s = e + 1;
        size_t t = raw.find("\n>", s);
        size_t endpos = (t == std::string::npos) ? raw.size() : t;
        std::string seq;
        seq.reserve(endpos - s);
        for (size_t k = s; k < endpos; k++) {
            char ch = raw[k];
            if (ch != '\n' && ch != '\r') seq.push_back(ch);
        }
        fn(name.c_str(), seq.c_str(), seq.size(), ctx);
        i = endpos;
        (void)c;
    }
    return ok;
}
