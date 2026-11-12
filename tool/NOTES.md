# Sprucewood 0.1.0 — maximum-likelihood tree inference

Sprucewood is a from-scratch C++17/OpenMP program (single source file,
`src/phylo.cpp`, plus the LG matrix constants in `src/lg.h`). It runs on the
CPU only (no GPU code). No external phylogenetics program or library is
called, linked, vendored or copied.

```
./build.sh                       # compiles bin/treebuild_{native,generic}[_f32]  (~30 s)
./run.sh msa.fasta out.nwk 8     # writes an unrooted, binary Newick tree with branch lengths
```

## Algorithm

1. **Input.** FASTA reader; alphabet auto-detected (DNA if >=90% of residues
   are ACGTUN). IUPAC ambiguity codes and gaps are treated as partial/total
   missing data. Identical columns are compressed into weighted site patterns;
   all-gap columns are dropped.
2. **Starting tree.** Pairwise distances from bit-packed sequences (popcount
   over shared non-gap sites) with a gamma-corrected JC69 (DNA, alpha = 1) or
   Kimura (protein) correction, then neighbor joining (O(n^3) with a
   vectorised, multi-threaded minimum search; ~20 s for 10,000 taxa).
3. **Substitution model.** DNA: GTR with empirical base frequencies and
   ML-optimised exchangeabilities (coordinate-wise parabolic steps in log
   space). Protein: LG (Le & Gascuel 2008) with the LG frequencies.
   Transition matrices come from a Jacobi eigendecomposition of the
   symmetrised rate matrix.
4. **Among-site rate variation.** Per-site rate categories (the "CAT"
   approximation of the Gamma model): the likelihood of every site pattern is
   evaluated on the current tree under 24 log-spaced rates (0.005 .. 16), each
   pattern gets its ML rate, rates are renormalised to mean 1 (branch lengths
   are rescaled accordingly). Categories are re-estimated several times during
   the search; patterns are sorted by category for cache locality.
   An exact discrete-Gamma(4) mixture mode (alpha optimised by ML, GTR+G4 /
   LG+G4) is also implemented as an optional final polishing stage
   (`TB_G4=1`). It is **off by default**: on simulated GTR+G / LG+G data it did
   not change accuracy (mean nRF 0.1141 vs 0.1138 on four 1000-taxon sets) and
   costs 4x memory. An empirical-Bayes gamma prior on the per-site rates
   (`TB_RATEPRIOR=1`) was also tried and is off (no gain).
5. **Likelihood kernel.** Felsenstein pruning with three directional
   conditional likelihood vectors (CLVs) per inner node, validity flags and
   lazy recomputation, per-site numerical scaling, tip look-up tables, 4-lane
   SIMD through GCC vector extensions (AVX2/FMA with `-march=native`).
   Branch lengths are optimised by Newton-Raphson on an eigen-space
   "sumtable", so an iteration costs O(states) per site. Long alignments use
   site-level OpenMP parallelism in the sequential phases; whole-tree
   recomputations are parallelised over dependency levels of the tree.
6. **Tree search: SPR hill climbing.** Each round freezes the tree and scans
   all prune candidates (every inner node x 3 directions) in parallel. The
   pruned subtree is virtually re-inserted into every branch within the SPR
   radius by a depth-first walk that carries the "rest of the tree" partial
   vectors on a small stack; every insertion is scored lazily (target edge
   split in half, pendant length kept) and a likelihood cutoff stops the walk
   in clearly bad directions. The two best insertions per candidate get a
   Newton-Raphson optimisation of the three branches around the insertion
   point. Improving moves are then applied sequentially in order of decreasing
   gain; every applied move is re-scored with the true likelihood after local
   branch re-optimisation and reverted if it does not improve the tree. NNI is
   the radius-1 special case. Schedule: one full round with radius 5, one
   long-range round (radius up to 10, limited by a time model), then "dirty"
   rounds that re-scan only the neighbourhood of changed regions until no move
   is left, re-estimation of the rate categories and a confirming full scan.
   Branch lengths are smoothed after every round (whole tree after large
   rounds, locally after small ones).
   For gappy alignments the scan of a pruned subtree only visits the site
   patterns in which that subtree has data (all other patterns contribute a
   constant), which makes sparse supermatrices ~3x faster.
7. **Region-wise iterated local search (ILS).** After convergence the tree is
   repeatedly perturbed in many disjoint regions at once (1-2 random NNIs at
   the centre of non-overlapping balls of radius 4), the SPR hill climber is
   re-run confined to those balls, and every region is then kept or reverted
   *independently*, depending on whether it improves the total likelihood, so
   one iteration tests hundreds of independent escapes from local optima.
   Runs for at most twice the time the main search took (min 8 s, max 20 min)
   and stops earlier when it has converged (6 iterations in a row without
   gain, or less than one log-likelihood unit gained over the last 8
   iterations). The likelihood never decreases. On a simulated 10,000-taxon
   DNA set the normalised RF went 0.099 (no ILS) -> 0.096 (17 iterations) ->
   0.094 (converged, 48 iterations).
8. **Output.** Final branch-length smoothing; unrooted binary Newick with a
   trifurcating root, all input names. A checkpoint tree is written after the
   start tree and after search rounds, so a valid tree exists early.

Safeguards: internal time budget (45 min for <=2500 taxa, 4 h otherwise), far
below the benchmark caps; if the estimated memory need exceeds 10 GB (or 60%
of available RAM) the program re-executes itself as the single-precision
build (`*_f32`: same RF and log-likelihood on the two sets we compared, half
the memory), and as a last
resort it subsamples site patterns. `run.sh` falls back to a portable
(non `-march=native`) binary if the native one cannot run on the host.

## GPU

Not used. Everything runs on the CPU with the thread count passed to `run.sh`.

## Results on our own simulated data (8 threads, AMD EPYC 7543)

Simulator (`sim.py`, kept outside `treebuild/`): random trees with long
terminal branches (mean 0.45) and short internal branches (mean 0.16, as in
`dev/mini`), GTR+G or LG+G, optional block-missing or clade-specific gaps.

| data set | wall time | peak RAM | nRF |
|---|---|---|---|
| dev/mini (60 x 800 DNA) | 0.3 s | not measured | 0.105 |
| 1,000 x 1,000 DNA | 7 s | 0.15 GB | 0.091 |
| 1,000 x 500 protein | 19 s | 0.5 GB | 0.075 |
| 1,000 x 3,000 DNA, 81% clade-structured gaps | 13 s | 0.36 GB | 0.131 |
| 1,000 x 2,000 protein, 84% clade-structured gaps | 39 s | 1.5 GB | 0.111 |
| 10,000 x 1,000 DNA | 3.2 min | 1.3 GB | 0.095 |
| 10,000 x 600 protein | 6.3 min | 4.7 GB | 0.069 |
| 10,000 x 2,500 DNA, 81% clade-structured gaps (earlier build, shorter ILS) | 2.3 min | 2.9 GB | 0.194 |
| 1,000 x 41,000 protein supermatrix, 80% block gaps (single-precision fallback) | 10.1 min | 10.8 GB | 0.073 |

Where we checked it (the 1,000 x 1,000 DNA simulation under the CAT model, and
`dev/mini` under both the CAT and the G4 model), the inferred tree has a
*higher* likelihood than the true tree, i.e. the remaining RF error there is
sampling error on short branches rather than a search failure.

## Development environment variables (not needed for normal use)

`TB_VERBOSE=1` progress log on stderr; `TB_START=tree.nwk` start from a given
tree; `TB_RA/TB_RB` SPR radii; `TB_CUT` cutoff factor; `TB_ROUNDS`; `TB_ILS`,
`TB_ILSTIME`, `TB_PATIENCE`, `TB_DBALL`, `TB_PNNI` (ILS); `TB_G4`,
`TB_RATEPRIOR`, `TB_RLO/TB_RHI` (rate model); `TB_NJALPHA`; `TB_BUDGET`
(seconds); `TB_MEMGB` (pretend available memory).

## Commands run during development

```
bash treebuild/build.sh
TB_VERBOSE=1 treebuild/run.sh ../dev/mini/msa.fasta out_mini.nwk 8
python3 rf.py ../dev/mini/true.nwk out_mini.nwk     # own RF script (outside treebuild/)
# own simulator (outside treebuild/)
python3 sim.py --n 1000 --len 1000 --type dna --seed 1 --out simdata/d1k
python3 sim.py --n 1000 --len 500 --type aa --seed 2 --out simdata/p1k
python3 sim.py --n 10000 --len 1000 --type dna --seed 3 --out simdata/d10k
python3 sim.py --n 10000 --len 600 --type aa --seed 6 --out simdata/p10k
python3 sim.py --n 1000 --len 41000 --type aa --seed 5 --gap 0.8 --block 400 --tip 0.3 --int 0.08 --out simdata/super
python3 sim.py --n 1250 --len 400 --type dna --seed 7 --alpha 0.4 --out simdata/d1250
python3 sim.py --n 1000 --len 300 --type aa --seed 8 --alpha 0.5 --gap 0.3 --block 60 --out simdata/p1kgap
python3 sim.py --n 1000 --len 3000 --type dna --seed 31 --clade 0.85 --block 10 --out simdata/dclade
python3 sim.py --n 10000 --len 2500 --type dna --seed 51 --clade 0.85 --block 10 --ncat 50 --out simdata/dclade10k
python3 sim.py --n 1000 --len 800 --type dna --seed 301 --alpha 0.5 --ncat 200 --out simdata/cd1   # .. cd4, cp1 .. cp4, sd*, sp*
TB_VERBOSE=1 treebuild/run.sh simdata/<set>.fasta out_<set>.nwk 8 ; python3 rf.py simdata/<set>.nwk out_<set>.nwk
# checks: likelihood of the true tree vs. the inferred tree
TB_START=simdata/d1k.nwk TB_ROUNDS=0 TB_ILS=0 TB_VERBOSE=1 treebuild/run.sh simdata/d1k.fasta eval.nwk 8
# fresh-copy test as the benchmark does it
cp -r treebuild fresh && rm -rf fresh/bin && (cd fresh && bash build.sh) && fresh/run.sh ../dev/mini/msa.fasta out.nwk 8
# edge cases: lower case / CRLF / wrapped FASTA, IUPAC codes, duplicate and all-gap sequences, 4-8 taxa, 1 thread
```

## References consulted

- LG matrix values: Le SQ, Gascuel O (2008) Mol Biol Evol 25:1307-1320; the
  numeric table was downloaded from the public `lg.dat` data file
  (https://raw.githubusercontent.com/abacus-gene/paml/master/dat/lg.dat) —
  data only, no code.
- General ideas from the literature (no code was read or copied):
  Felsenstein pruning (Felsenstein 1981); neighbor joining (Saitou & Nei
  1987); discrete gamma rates (Yang 1994); lazy SPR with likelihood cutoffs
  and per-site rate categories (Stamatakis 2006, RAxML); CAT rate categories
  in FastTree 2 (Price, Dehal & Arkin 2010); stochastic NNI perturbation with
  hill climbing (Nguyen et al. 2015, IQ-TREE).
