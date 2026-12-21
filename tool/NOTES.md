# SeedAlign Homology Search

## Algorithm

SeedAlign is an original, single-file C++17 implementation. It searches each
query against a protein database in three stages.

1. **Seeding.** An exact 3-mer index is built over the database (20^3 codes,
   one per amino-acid triple; ambiguous residues are skipped). For each query
   3-mer, every database occurrence is extended ungapped in both directions
   (up to 50 residues per side) with BLOSUM62 scores, keeping the best
   left/right partial sums. A database sequence becomes a candidate when the
   best ungapped score reaches an adaptive threshold: 12 when the number of
   query×database pairs is at most 1,000,000, 20 up to 10,000,000 pairs, and
   25 above that. If no candidate is found, a relaxed second pass uses a
   threshold of 10, and if that still finds nothing, all database sequences
   are used. Self-hits (identical IDs) are excluded throughout.
2. **Scoring.** Each candidate is scored with a local Smith–Waterman alignment
   using BLOSUM62 and affine gaps (open 11, extend 2). Raw scores are
   converted to bit scores with λ = 0.317 and K = 0.041, and to E-values as
   `m · n · 2^(−bits)`, where `m` is the query length and `n` the target
   length (per-target E-values). Hits with raw score ≤ 0 are dropped.
3. **Transitive re-ranking.** The top 200 hits are re-scored against the top
   2 seed hits (seeds must have at least 15 bits). For each hit, the best
   Smith–Waterman bit score against any seed is added to its direct bit
   score (`final_bits = direct_bits + 1.0 · seed_bits`), and its E-value is
   recomputed from the final bit score. This rewards hits that resemble
   already-confident homologues of the query.

Hits are sorted by ascending E-value, then descending bit score, then
ascending target ID, and truncated to at most 4,000 unique hits per query.
Queries are processed in parallel with a thread pool; each query's results
are stored by query index, so output order and tie-breaking do not depend on
thread scheduling. No randomness is used.

## Workflow

Build (requires a C++17 compiler, e.g. `g++`):

```sh
sh search/build.sh
```

Run:

```sh
search/run.sh <queries.faa> <db.faa> <out.tsv> <threads>
```

`run.sh` builds the binary automatically if it is missing, then executes it.
The output is a TSV with four tab-separated columns per line: query ID,
target ID, E-value, and bit score, in contiguous per-query blocks. The
submitted directory contains only source and documentation: `src/main.cpp`,
`run.sh`, `build.sh`, `tool.json`, and this file. No prebuilt binaries,
external libraries, or fitted models are included; the only external
dependency is the system C++ toolchain.

## References

- Henikoff, S. & Henikoff, J.G. (1992). Amino acid substitution matrices.
  *Proceedings of the National Academy of Sciences USA* 89: 9119–9123
  (BLOSUM62).
- Smith, T.F. & Waterman, M.S. (1981). Identification of common molecular
  subsequences. *Journal of Molecular Biology* 147: 195–197.
- Karlin, S. & Altschul, S.F. (1990). Methods to search sequence databases.
  *Proceedings of the National Academy of Sciences USA* 87: 5353–5357
  (Karlin–Altschul statistics for local alignment scores).

## Development results

All measurements below use only the supplied development set
`../dev/mini-v2/` (250 queries, 2,700 database sequences), scored with the
local scorer wrapper `python3 local_score2.py <out.tsv> <wall_seconds>`.
The final default configuration (fresh copy of `search/`, built with
`g++ -O3 -std=c++17 -pthread`, run via `run.sh` with 8 threads) produced
567,336 hit lines in 5.6 s (7.7 s including the first build) and scored:

```
family=0.5824  homolog=0.4652  super=0.0915  fold=0.0151  cve=0.4038  failed=False
```

A 1-thread run gave identical scores and byte-identical output in 40.8 s,
and a repeated 8-thread run was byte-identical, confirming determinism.
Output validation confirmed four columns per line, finite nonnegative
E-values, no duplicate pairs, no self-hits, at most 2,668 hits per query,
and correct per-query sorting and block contiguity.

Ablations on the same development set (Family AUC1 unless noted):

- All-pairs Smith–Waterman, gap extend 1: 0.4886.
- All-pairs, gap extend 2 with per-target E-values: 0.5024.
- Global (Needleman–Wunsch) alignment, open 13 / extend 2: 0.5111.
- All-pairs local alignment plus transitive re-ranking (K=2, N=200,
  α=1.0): 0.5942.
- Seeded search (threshold 12) plus transitive re-ranking (final default):
  0.5824.
- Seeded search plus transitive re-ranking at thresholds 20, 25, and 30:
  0.5435, 0.5096, and 0.4942 respectively (fewer candidates, faster, but
  lower recall).
- Diagonal-voting seeding (≥2 shared 3-mers): 0.3928; 4-mer seeding at
  threshold 20: 0.3453.

Rejected during development because they scored worse on this data:
reduced-alphabet diagonal voting, exact 2-mer diagonal voting, a two-seed
rule, global/semi-global alignment, a match bonus, and alignment-feature
re-ranking.

## Limits

- The adaptive seeding threshold is a heuristic tuned on the development
  set only; hidden evaluation scale and timing limits are unknown, so
  performance on much larger databases is unmeasured. Larger inputs use a
  stricter threshold (25) to bound candidate counts, which may reduce
  recall for remote homologues.
- The transitive re-ranking step adds Smith–Waterman work for the top 200
  hits per query and can amplify errors when the top seeds are wrong.
- E-values use fixed Karlin–Altschul parameters (λ = 0.317, K = 0.041) for
  BLOSUM62 with the chosen gap penalties; they are ranking statistics, not
  calibrated probabilities.
- Only the standard 20 amino acids are scored; ambiguous residues contribute
  zero in ungapped extension and are skipped as seeds.
- The tool is CPU-only and requires a C++17 compiler at build time; it does
  not use GPUs, BLAST, or any external alignment program.
