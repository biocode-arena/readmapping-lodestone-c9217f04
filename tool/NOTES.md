# Lodestone

Lodestone is a seed-and-extend read mapper for paired-end Illumina reads and
single-end long reads (Oxford Nanopore, PacBio HiFi).  One C++17 binary, CPU
only, no third-party libraries (standard library plus POSIX threads).  It takes
`ref.fa` and `manifest.tsv` and writes one plain-text SAM file; index
construction happens inside the timed run.

## Algorithm

### Reference representation

The reference FASTA (plain or gzip) is loaded once into a byte-per-base array
(codes 0..3, value 4 for `N`) plus a table of contig names, global start offsets
and lengths.  All internal coordinates are global offsets over the concatenation
of contigs; the contig owning a position is found by binary search in the start
table, so nothing is padded or joined between contigs and no seed ever straddles
a contig end.  Copying a reference window for alignment is a single `memcpy`.

### Seed index

A seed is a canonical k-mer: the 2-bit-lexicographic minimum of the forward and
reverse-complement code, hashed with a splitmix64 finaliser.  The index is one
sorted array of 64-bit words

```
entry   = (key << posbits) | (position << 1) | strandbit
key     = hash >> posbits                 (64 - posbits bits wide)
posbits = ceil(log2(2 * (genome size + margin)))
```

`strandbit` says whether the reverse complement was the canonical form, so a
single entry per seed serves both read orientations: comparing the read seed's
strand bit with the entry's gives the orientation of the match, and the position
field only has to spare one bit.  A second array gives the first index of each of
the 2^18 buckets defined by the top bits of the word; one lookup is a bucket read
plus two binary searches inside the bucket (a few hundred words for a mammal-sized
reference).

Sampling of k-mer positions is selected by the window parameter `w`:

* `w > 0` - **minimisers**: within every window of `w` consecutive k-mers the
  smallest canonical hash is stored (leftmost on ties, k-mers containing `N`
  excluded), density about `2/(w+1)`.  Used for long reads.
* `w = 0` - **modulo sampling**: a k-mer is stored when the low bits of its hash
  are zero (one position in `stride`).  Selection then depends on the k-mer alone,
  so a read seed is a database hit exactly when it matches the reference exactly.
  Used for short reads with `stride = 2`, and with `k` taken from the observed read
  length before the index is built: 15 for reads up to 110 bases, 17 up to 170 and
  19 above (median length of the first 400 records of the first read file).

Modulo sampling was chosen after measuring both samplers on the development data
with everything else identical: minimisers `k=20,w=11` give f1 0.9637 with 97.6% of
reads mapped and 2.4% of reads (14,685 of 600,000) finding no seed at all; modulo
sampling at the same `k` and stride 1 gives f1 0.9742 with 99.6% mapped (stride 2,
0.9732), and the shipped read-length-sized seed gives f1 0.9760 with 99.9% mapped.  The mechanism is that minimiser
selection couples neighbouring k-mers - one substitution re-selects the minimiser
over a `k+w` neighbourhood, and this donor is about 3.5% away from the reference -
so a read keeps far fewer usable seeds than the same `k` sampled by content alone.
Fewer seeds means weaker votes, more band-edge retries and less mate geometry
evidence, which is where the 0.012 f1 difference comes from.  Short reads therefore
use modulo sampling; long reads, which have thousands of seeds per read and benefit
from the flat hit distribution of minimisers, keep minimisers.


Build: padded chunks of the reference are grabbed by workers through an atomic
counter, each appending to its own geometrically growing vector; entries are then
distributed with a two-level counting sort (per-thread bucket histograms, then a
prefix sum over threads and buckets, so every thread writes a disjoint slice of
each bucket) and each bucket range is sorted in parallel.  Measured: 0.2 s for
`dev/mini` (12 Mb), 5 s for a 150 Mb reference at 8 threads with the densest
setting tried (150 M entries), and about half that with the shipped stride.

### Short reads: seeding, voting, extension

Each read is packed once into base codes and into per-base mismatch penalties.
Every sampled seed of the read is looked up once, producing hits in both
orientations.  Seeds occurring more often than `maxhits` (60) are dropped as
uninformative.  If the retained hits exceed `maxhitsread` (1500), collection is
repeated once keeping an evenly strided sample of *every* seed's hit list, so that
truncation cannot bias the vote toward the 5' end of the read (this happens inside
large transposable-element families).

Each hit projects the alignment start (`ref - readpos`, or
`ref + k - L + readpos` for reverse hits).  Projections are sorted and clustered
with a sliding window (`cluswin` = 24 bases) that counts distinct read offsets -
the vote of a candidate locus - and records the spread of the projections in the
cluster.  Candidates are processed in decreasing vote order: the first two get the
band sized from their own seed spread, later ones are aligned with a narrow band
and are skipped altogether unless their vote is at least `votefrac` (0.4) of the
best, and at most `maxloci` (30) are aligned.  Loci dropped because of that cap
still count as competitors when computing MAPQ.

Extension is a banded Smith-Waterman with affine gaps (open -11, extend -3).  The
band is a parallelogram in (query, reference) space: cell (j,i) aligns query base
`j-1` against reference base `x-1` with `x = j + diag - band + i`, so columns
outside the window are pinned to -inf, the inner loop has no boundary test, and the
row recurrence is carried in registers.  The alignment is local in both sequences,
so read ends that do not align become soft clips; those ends are then swept
outward base by base while the accumulated gain stays non-negative, which recovers
ends that a single terminal mismatch had clipped.

The band is sized from the evidence: for the leading candidates the half band is
`clamp(spread + bandpad, band2, band)` (8 + the observed projection spread, i.e.
usually 8-13 instead of 24), and secondary candidates use the narrow band
`band2` (5).  If the traceback of a wide alignment touches the band edge, or if a
narrow-band candidate outscores the leader, the alignment is redone at the full
width, so the reported placement never depends on a truncated band.  This halved
the running time on the repeat-heavy sets at a measured cost of 0.0000-0.0002 f1.

Substitution costs are quality aware.  For a read base with quality `Q` the
mismatch penalty is `PPD * (log10 P(agree) - log10 P(differ))`, where
`P(differ) = pi + e (1-pi)`, `P(agree) = (1-pi)(1-e)`, `e = 10^(-Q/10)`, and
`PPD = 7.9` alignment points per decade of likelihood.  `pi`, the expected
donor-versus-reference divergence, is estimated online from the mismatch rate of
confidently mapped reads (it settles near 3.5% on `dev/mini` and 1-2% on the
low-divergence synthetic sets), so the scoring adapts to the dataset without any
hint; the penalty table is rebuilt only when that estimate changes.  A mismatch on
a low-quality base is consequently cheap, which both improves placements and breaks
ties between paralogues that differ only where the read is noisy.

### Short reads: pairing and MAPQ

Both mates are aligned independently, and every alignment above 40% of the perfect
score is kept, sorted by score.  Fragment geometry is expressed in the same units
as the alignment score:

```
bonus = -0.5 z^2 / ln 10 * PPD        z = (observed insert - mean) / sd
```

for a same-contig FR pair, and a large fixed penalty (-300 points) for any other
geometry.  `mean` and `sd` are an online Gaussian fit over proper pairs.  The
reported pair of loci maximises `score1 + score2 + bonus`, which is what pulls a
mate inside a repeat to the copy that is compatible with a uniquely placed partner;
both records get the 0x2 flag when the chosen pair is FR within about 7 sd.

For a locus of mate 1 the effective score is its own alignment score plus the best
geometry it can achieve with the other mate's candidate list (0 if the partner
cannot be placed); MAPQ then treats the alternatives as hypotheses:

```
P     = 1 / (1 + sum_other exp((other - best) / theta))      theta = 12
MAPQ  = min(60, max(-10 log10(1 - P), 30 P - 2))
```

The logistic term is the usual Phred confidence; because it collapses to 0-3 in
exactly the ambiguous range where the scorer's threshold sweep decides the result,
a monotone linear term is combined with it so that reads with one, two, three or
ten competing loci get different values.  On `dev/mini` this ranking moves f1 from
0.967 (report every mapped read at one MAPQ) to 0.975, and the same ordering is
what keeps `wrong at MAPQ >= 30` at 1e-4.  When candidates were truncated MAPQ is
capped at 3.

Mate rescue: if one mate has no usable alignment and the other is placed with
MAPQ >= 20, the missing mate's seeds are looked up again restricted to the window
implied by the anchor and the insert model, ignoring the frequency cap, and the
best hit inside that window is aligned and reported (MAPQ capped by the anchor's
and by 45).  On `dev/mini` this fires for 1386 mates and places 162; the rest have
no exact seed anywhere in the window because their sequence is not in the
reference at all.

### Long reads (ONT, HiFi)

Seeds are minimisers: `k=17,w=8` for ONT and `k=21,w=11` for HiFi (both chosen by
sweeping on synthetic sets).  Hits are projected onto diagonals `ref - readpos` and
binned by `diag/24`.  Runs of populated bins whose gaps are at most 6 bins and
whose total diagonal span is at most 5 kb become candidate loci, scored by summing
`min(24, hits)` over their bins; candidates must be within 55% of the best locus
score, at most 6 per read and orientation are kept, and each must cover at least
20% of the read.

For each candidate the hits are sorted by read offset and reduced to a collinear
anchor set by a longest increasing subsequence on reference position, which
discards paralogous and out-of-order hits.  Seed coverage is only a filter, never
the ranking.  The query is tiled into chunks of at most 1500 bases whose boundaries
lie between anchors, and each chunk is aligned with a banded Smith-Waterman that is
**global in the query** and semi-global in the reference (free ends in the reference
only), so that a chunk consumes exactly its slice of the read, the concatenated
CIGAR consumes the whole aligned span, and consecutive chunks cannot claim
overlapping reference (each window starts where the previous alignment ended).  The
band follows the anchor drift (half width `band + drift/2`, 40 for ONT and 30 for
HiFi, capped at 600).  The first candidate is aligned with traceback; later
candidates use a two-row score-only recurrence with an early bail-out as soon as
the row maximum plus the best remaining gain can no longer reach the current
leader, so several candidates cost barely more than one.  Read ends outside a
300-base flank of the chain become soft clips; for a reverse-strand chain the CIGAR
is written walking the stored read 5'->3', i.e. the op order is reversed while each
column keeps its kind (a query-only column stays query-only).

MAPQ is the same logistic posterior applied to the alignment scores of the best
candidate and the best candidate at a *different* locus - two candidates are the
same locus when their reference intervals overlap by more than half - with scale
`0.012 * match * readlength`.

### I/O and threading

Input decompression is a self-contained DEFLATE decoder: canonical Huffman
decoding over per-length code ranges, fixed and dynamic blocks, stored blocks, a
32 KiB retained match history, and concatenated gzip members (so bgzip-style input
works), plus zlib and raw streams.  A file that is already plain text (FASTQ or
FASTA, recognised from its first byte) is streamed through untouched, and a
manifest is accepted with CRLF line endings, blank lines, spaces around the commas
and absolute or `./` paths.  The decoder reproduces Python's `gzip` output
byte-for-byte on the development FASTQ files at about 55 MB/s of decoded text on
one core.  The FASTQ parser is a streaming four-line reader fed directly from the
decompressor, so no full file is ever resident.

Two producer threads decompress and parse the read files into bounded queues, the
main thread pairs consecutive records into batches (1024 pairs, or 8 long reads)
and blocks once 48 batches are outstanding, worker threads take whole batches and
render their SAM text into a per-batch buffer, and a single writer thread flushes
finished batches in submission order, so the output order is deterministic while
decompression, alignment and writing overlap.

No GPU is used and no GPU code exists: this run class provides none.

## Workflow

Inputs: `ref.fa`, `manifest.tsv` (header `sample`, `tech`, `files` and one row,
`tech` in {`illumina`, `ont`, `hifi`}, `files` a comma-separated list of FASTQ
paths relative to the manifest).  Output: `out.sam`.

```
mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
```

`run.sh` resolves its own directory, invokes `mapper/build.sh` if
`mapper/bin/lodestone` is missing, and execs the binary with the four arguments.
`build.sh` compiles every source in place:

```
g++ -O3 -std=c++17 -pthread -DNDEBUG -fno-strict-aliasing -flto \
    -o bin/lodestone src/main.cpp src/engine.cpp src/seedindex.cpp src/sw.cpp \
    src/fastx.cpp src/fastgz.cpp src/reference.cpp src/longmap.cpp
```

and retries without `-flto` if the link fails.  It writes only inside `mapper/`,
needs no network, and takes 24 s on this machine.

Stages of one execution: manifest parsing and technology profile -> reference load
and packing (`src/reference.cpp`) -> parallel seed index build
(`src/seedindex.cpp`) -> decompress and parse reads (`src/fastgz.cpp`,
`src/fastx.cpp`) -> per fragment alignment (`src/engine.cpp`) or per long read
(`src/longmap.cpp`) -> pairing, MAPQ and SAM rendering (`src/main.cpp`,
`src/sam.h`) -> ordered write of `out.sam` with an `@HD`/`@SQ`/`@PG` header.

Files shipped (all inside `mapper/`): `run.sh`, `build.sh`, `tool.json`,
`NOTES.md`, `src/{main,engine,seedindex,sw,longmap,fastx,fastgz,reference}.cpp`,
`src/{mapper,engine,seedindex,sw,fastx,fastgz,reference,util,sam}.h`.
`mapper/bin/lodestone` is a build product, not shipped.

Development commands actually run (from `work/`; the tool is `work/mapper`, the
development set is `../dev/mini`):

```
sh mapper/build.sh
mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
python3 -c "import sys; sys.path.insert(0,'..'); import score; \
  print(score.score_run('../dev/mini','out.sam','../dev/mini',0))"
LS_TAGS=1 mapper/bin/lodestone ../dev/mini/ref.fa ../dev/mini/manifest.tsv devtag.sam 8
python3 tmp/analyze.py devtag.sam ../dev/mini/truth.tsv      # MAPQ sweep, error classes
bash tmp/tt.sh dev/mini 8                                    # wall time + peak RSS + f1
bash tmp/tt.sh tmp/B_illum 8                                 # same for synthetic sets
python3 tmp/sim2.py --out tmp/B_illum --size 150000000 --ncontig 1500 --tech illumina \
        --pairs 5000000 --readlen 150 --err 0.004 --snp 0.015 --indel 0.001 --seed 91 \
        --template ../dev/mini/ref.fa
python3 tmp/sim2.py --out tmp/Y_ont150 --size 150000000 --ncontig 1500 --tech ont \
        --depth 4 --err 0.04 --mean 12500 --seed 91 --template ../dev/mini/ref.fa
python3 tmp/edge.py                                          # edge cases + SAM integrity
g++ -O1 -g -fsanitize=address,undefined src/*.cpp -o /tmp/lsan && /tmp/lsan ...
perf record -g mapper/bin/lodestone ... ; perf report --stdio
```

`tmp/sim2.py` (synthetic reference and read generator), `tmp/analyze.py`,
`tmp/edge.py` and the `tmp/*.sh` drivers are development scaffolding kept outside
`mapper/`; no truth data of any kind is read by the tool or stored in it.

## Development results

All numbers measured in this session on this machine (Intel Xeon Gold 6330, 8
cores available, 251 GB RAM), 8 threads, one `run.sh`-equivalent call per row with
the index build included, scored with the supplied `score.py`.  `dev/mini` is the
supplied development set.  The other rows are synthetic sets generated by
`tmp/sim2.py` from a mutated donor of a synthetic reference (random unique sequence
plus planted 320 bp Alu-like elements, 4-6 kb transposable elements, 30 kb
near-identical blocks, 4 kb segmental duplications and N runs); they are stress
tests chosen to bracket the described hidden sets, not estimates of them.

| dataset | reference | reads | f1 | prec | recall | mapped | wrong@30 | pairs ok | wall | peak RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dev/mini` | 12 Mb yeast, 17 contigs | 300k pairs x 100 bp, ~3.5% donor | 0.9760 | 0.9892 | 0.9632 | 0.9993 | 0.00012 | 0.9676 | 5.3 s | 274 MB |
| `tmp/syn5` | 5 Mb, ~12% repeats, ~50 copies/template | 100k pairs x 150 bp | 0.8382 | 0.8725 | 0.8066 | 1.0000 | 0.00000 | 0.8377 | 1.3 s | 129 MB |
| `tmp/Hsmall` | 40 Mb, ~25% repeats | 200k pairs x 150 bp, 3% donor | 0.9923 | 0.9930 | 0.9916 | 1.0000 | 0.00012 | 0.9909 | 10.1 s | 836 MB |
| `tmp/X_illum` | 30 Mb, ~38% 30 kb repeats | 400k pairs x 150 bp, 2% | 0.9742 | 0.9750 | 0.9734 | 1.0000 | 0.00000 | 0.9742 | 6.5 s | 409 MB |
| `tmp/L_illum` | 100 Mb, ~20% repeats | 1.34M pairs x 150 bp, 2% | 0.9957 | 0.9958 | 0.9957 | 1.0000 | 0.00066 | 0.9932 | 25.6 s | 1.21 GB |
| `tmp/M_illum` | 120 Mb, ~70% TE+Alu | 1.41M pairs x 100 bp, 1% | 0.9424 | 0.9570 | 0.9282 | 0.9957 | 0.01998 | 0.9011 | 31.7 s | 1.39 GB |
| `tmp/B_illum` | 150 Mb, ~17% repeats | 3.36M pairs x 150 bp, 1.5% | 0.9968 | 0.9968 | 0.9967 | 1.0000 | 0.00050 | 0.9945 | 73.7 s | 1.65 GB |
| `tmp/L_ont` | 30 Mb, ~14% repeats | 12k ONT reads, 4% err, 5x | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.00000 | n/a | 12.8 s | 377 MB |
| `tmp/L_hifi` | 30 Mb, ~14% repeats | 12k HiFi reads, 0.8% err, 5x | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.00000 | n/a | 8.8 s | 283 MB |
| `tmp/H_ont` | 40 Mb, ~21% repeats | 16k ONT reads, 4% err, 5x | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.00000 | n/a | 17.9 s | 477 MB |
| `tmp/H_hifi` | 40 Mb, ~21% repeats | 16k HiFi reads, 0.8% err, 5x | 0.9991 | 1.0000 | 0.9982 | 1.0000 | 0.00000 | n/a | 18.4 s | 459 MB |
| `tmp/X_ont` | 30 Mb, ~40% 30 kb repeats | 12k ONT reads, 4% err, 5x | 0.9989 | 0.9999 | 0.9980 | 1.0000 | 0.00014 | n/a | 55.0 s | 463 MB |
| `tmp/X_hifi` | 30 Mb, ~40% 30 kb repeats | 12k HiFi reads, 0.8% err, 5x | 0.9968 | 1.0000 | 0.9937 | 1.0000 | 0.00000 | n/a | 41.1 s | 440 MB |
| `tmp/X_ont8` | 30 Mb, ~40% 30 kb repeats | 12k ONT reads, 8% err, 5x | 0.9992 | 0.9999 | 0.9986 | 1.0000 | 0.00000 | n/a | 60.4 s | 466 MB |
| `tmp/Y_ont150` | 150 Mb, ~17% repeats | 48k ONT reads, 4% err, 4x (600 Mbp) | 0.9999 | 1.0000 | 0.9999 | 1.0000 | 0.00000 | n/a | 55.7 s | 1.10 GB |

`dev/mini` f1 0.9760 sits in the 0.94-0.98 band the task reports for established
tools.  Its remaining losses are measured: 397 eligible reads (0.07%) stay unmapped
(no exact seed anywhere, or nothing above the score floor), 220 reads with no
competing locus are nevertheless wrong (0.04% of 569,887), and the rest of the error
is ambiguity that has no recoverable answer - 10,366 reads have exactly one
competing locus and are 63.6% correct, 19,747 have two or more and are 27.3%
correct, which is close to the 1/(1+competitors) chance rate.  The ranking puts
almost all of those at MAPQ <= 13 (9,354 of the wrong reads are at MAPQ 0, 2,766 at
MAPQ 13) while 550,981 correct reads sit at MAPQ 60, which is why the best
threshold is 1-3 rather than 0.

Throughput: 3.36M Illumina pairs of 150 bp against a 150 Mb reference in 73.1 s
(13.8 Mbp/s of read data at 8 threads), and 600 Mbp of ONT reads against the same
reference in 55.4 s (10.8 Mbp/s).  Repeat-dense data is slower per base because
more candidate loci have to be aligned: the 70%-repeat set runs at 3.8 Mbp/s.  Scaling those measured rates to the sizes
stated for the hidden sets gives about 2 minutes for 5M pairs of 150 bp, about
2 minutes for the 100 bp maize set, and about 11 minutes for 720 Mbp of long
reads - extrapolations from measured throughput, not measurements of those
datasets.

### Ablations measured here

* Seeding on `dev/mini` (100 bp reads, everything else at the shipped defaults):
  minimisers `k=20,w=11` f1 0.9637 (97.6% mapped); modulo `k=20,stride=1` 0.9742;
  `k=20,stride=2` 0.9732; `k=20,stride=4` 0.9689; `k=25,stride=1` 0.9621;
  `k=18` 0.9751, `k=17` 0.9756, `k=16` 0.9759, `k=15` 0.9760 (shipped for 100 bp
  reads), `k=14` 0.9758, `k=13` 0.9736.  On the 150 bp sets the optimum moves up:
  `tmp/Hsmall` gives 0.9914 at `k=15`, 0.9921 at `k=16`, 0.9923 at `k=17` and
  0.9926 at `k=18`, and `tmp/M_illum` (100 bp) prefers `k=15` (0.9424 vs 0.9412 at
  `k=18`) - the read-length rule reproduces the better value on both families.
* MAPQ and pairing, `dev/mini`: one MAPQ for every mapped read (the t=0 row of
  the sweep) 0.9669; the logistic posterior without the linear low-end spread
  0.9758; without the fragment-geometry term in the effective score 0.9756;
  without mate rescue 0.9759; shipped 0.9760.  An earlier variant that capped both
  mates by the *pair-level* posterior instead of evaluating each mate's effective
  score separately was measured to be actively harmful (uniquely placed mates of
  ambiguous pairs fell to MAPQ 0) and was removed.
* Extension budget, `dev/mini` / `tmp/Hsmall`, f1 and wall time: shipped settings
  (band sized from the seed spread for the leader, half band 5 for secondary
  candidates, up to 30 loci) 0.9760 / 0.9923 in 5.3 / 9.7 s; half band 24 for
  every candidate 0.9762 / 0.9923 in 9.8 / 22.1 s; only 4 candidate loci 0.9562 /
  0.9768 - aligning enough competing loci matters far more than the band width.

* Scoring and pairing scales: theta in {6,8,12,15,18,25,35}, the linear spread in
  {0,15,25,30,40,60}, `PPD` in {5,8,12,20}, match 2-4, gap open 8-16, gap extend
  1-4, `N` penalty 12-20, `maxhits` 20-150, `cluswin` 20-32 and `minscorefrac`
  35-50 each moved `dev/mini` by at most 0.0005 f1; theta 12 with the linear spread 30 is what ships.
* Long reads: allowing only one candidate locus per read drops `tmp/X_hifi` from
  0.9968 to 0.8872, and on ONT `tmp/X_ont` from 0.9989 to 0.9946 - ranking several
  refined candidates is what separates near-identical paralogues.  An earlier
  pipeline revision that emitted anchor-path CIGARs with no banded refinement
  scored 0.774 on a repeat-heavy development set; that path has since been removed
  from the code.  Narrowing the long-read band to 10 with 400-base chunks changed
  `tmp/X_hifi` by 0.0000, and lowering the coverage filter to 5% of the read
  changed `tmp/X_ont` by 0.0000, so the shipped band and filter are not
  performance-critical.  ONT seed length was swept over `k=13..19` with `w=5..10` on the 4% and 8% error
  sets: `k=17,w=8` was best or tied (0.9989-1.0000), `k=15,w=5` about 0.001 lower
  and twice as slow; for HiFi `k=21,w=11` beat `k=17,w=10` (0.9968 vs 0.9965 on
  `tmp/X_hifi`) at the same speed.
* A heuristic that lowers MAPQ when an alignment's own mismatch/gap deficit is far
  above the online divergence model (a 3-sigma outlier test on the deficit) was
  implemented and measured: on `tmp/M_illum` it raised f1 from 0.9424 to 0.9426 and
  cut wrong-at-30 from 0.0200 to 0.0170, but it cost 0.0069 on `dev/mini` (0.9760 ->
  0.9691), because there the
  mismatches are real clustered SNPs rather than misplacement evidence.  It is
  disabled by default (kept behind `LS_ZCAP`) and listed under Limits.

Correctness checks: the DEFLATE decoder output was compared byte-for-byte with
Python's `gzip` on both development FASTQ files; every produced SAM was validated
against the scorer's integrity rules (11 tab-separated fields, POS >= 1 and a
well-formed CIGAR for mapped records, CIGAR query length equal to SEQ, MAPQ in
0-255, read names of the input) by `tmp/edge.py`, which also covers single-pair
input, reads shorter than the seed, reads containing `N`, `N`-only and 12 bp
contigs, a 39 kb long read, empty read files, thread counts 1, 3 and 16, an unknown `tech`, four
manifest spellings (CRLF, padded paths, absolute paths, blank line after the
header), and a long-read count that is an exact multiple of the batch size - the last case exposed
a writer deadlock (a phantom batch index was counted as submitted), which is fixed
and regression-tested here.  AddressSanitizer plus UndefinedBehaviorSanitizer runs
over the Illumina, ONT and HiFi paths reported no errors.  A fresh copy of
`mapper/` with the binary deleted was rebuilt by `build.sh` and re-measured at the
same f1 (0.9760 on `dev/mini`).

## References

No external references were used.  Development network access in this session was
API-only, and no paper, manual, repository or existing mapper source was consulted,
downloaded, linked, vendored or copied; none of the tools named in the task is
installed in this environment.  The design is an independent implementation of the
seed-and-extend paradigm that the task statement itself outlines (k-mer and
minimiser sampling, diagonal voting or chaining, banded affine-gap dynamic
programming, mate-aware placement, a Phred-scaled posterior from the score gap to
the best competing placement).  The specific choices made here - modulo seed
sampling with a strand bit packed into the position field of a composite 64-bit
key, the two-level counting sort used to build that index in parallel, fragment
geometry converted into alignment-score units through a points-per-decade
constant, quality-derived substitution penalties driven by an online divergence
estimate, the spread-sized band with band-edge retry, and the chunked
query-global refinement used to rank long-read candidates - were derived and tuned
from the supplied development set and the synthetic data generated for this
session.

## Limits

* Technologies: the manifest values `illumina`, `ont` and `hifi`, one `tech` per
  manifest row, i.e. one library type per run.  A paired manifest with more than
  two read files uses only the first two; a paired manifest with a *single* read
  file is read as interleaved (consecutive records form a pair, ordered by the
  `/1`, `/2` name suffix when present), which is a convenience path and is
  regression-tested here.  An unrecognised `tech` is treated as paired Illumina.  Mixed libraries in a single run are not supported, which is why
  `tool.json` declares the three combinations separately.
* Input assumptions: four-line FASTQ, names `r<N>`, `r<N>/1`, `r<N>/2` with the
  numeric part used as the pair id; mates are paired by file order (a differing id
  is reported on stderr under `LODESTONE_VERBOSE=1` but the run continues);
  quality strings must be present and as long as the sequence; the reference is
  expected upper-case with contig names in the first FASTA header word.
* One primary record per read: no secondary and no supplementary alignments are
  emitted.  A chimeric long read is judged by its best chain, so a read whose true
  origin is split between two loci keeps only the better half in its span, and a
  read split exactly in halves can fall below the 0.5 overlap rule.
* Reads with no exact k-mer of the seed length anywhere in the reference (very
  error-rich reads, or sequence the donor gained) are unmapped unless mate rescue
  finds a seed inside the window their mate implies - rescue still needs at least
  one seed, and a fully seedless local alignment is not implemented.  On
  `dev/mini` only 0.02% of reads find no seed and 0.07% stay unmapped.
* Dense indel error beyond the per-chunk band (long reads) or beyond `band`
  (short reads) degrades to a shifted or clipped placement rather than failing; the
  band-edge retry limits how often that matters.
* MAPQ is a posterior *within* the model above, not a full read-generating-model
  likelihood: alternatives beyond `maxloci` are counted but not scored, and values
  are deliberately capped (3 when candidates were truncated, the anchor's value for
  rescued mates).  Because of the linear low-end spread the integers below about 5
  are chosen for good *ordering* under the F1 sweep and are not individually
  meaningful error probabilities; a read with two equally good loci reports ~10
  rather than the calibrated 3.
* Scale: positions live in `posbits` bits with one bit spent on the strand, so a
  reference above ~2^38 bases would need a different packing, and bucket offsets
  are 32-bit, bounding the index at 4 G entries.  Peak RSS measured here is
  1.65 GB for a 150 Mb reference with 3.36M pairs; the reference costs one byte
  per base and the shipped short-read index about 4 bytes per base, so the 64 GiB
  scored budget has wide margin for the genome sizes described in the task, which
  is all that was tested.
* Runtime and memory were measured only on this development machine at 1, 2, 4 and
  8 threads.  The hidden benchmark sets (bacterium, insect, human chromosome, maize
  chromosome, the 3%-divergent insect, and the insect ONT and HiFi sets) were
  **not measured** here - those data are not available in this session - so only
  the extrapolations quoted above exist for them, and the synthetic rows' absolute
  f1 values are not comparable with the hidden sets (`tmp/syn5` is far more
  redundant than any named set, `tmp/M_illum` far more TE-rich than maize).
* No GPU was used, so no GPU utilisation was measured; nothing in the tool is
  device-specific and the binary is portable across x86-64 hosts (built without
  `-march=native`, no instruction-set assumptions beyond the compiler default).
