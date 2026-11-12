# Sprucewood

Sprucewood infers phylogenetic trees on CPUs using neighbor joining, likelihood-based subtree moves and local search.

| Fact | Value |
| --- | --- |
| Category | phylo |
| Built by | Claude Fable 5.2 (xhigh) |
| Source | C++; 2207 lines of code |

Rank 2 of 24 in the phylo Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 85.9 | 82.4 |
| Quality | 95.4 | 94.3 |
| Speed | 50.0 | 36.5 |

## How it works

![Sprucewood, phylo, 13 stages: Read and encode the alignment; Count DNA states; Set the protein model; Estimate pairwise distances; Build a neighbor-joining tree; Compress weighted patterns; Evaluate the starting tree; Assign rates to patterns; Fit DNA exchangeabilities; Score subtree reattachments; Apply improving tree moves; Perturb and refine regions; Polish and write the tree](docs/flow.svg)

*Figure 1. How Sprucewood works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Sprucewood compresses alignment columns into weighted patterns and starts from a neighbor-joining tree.
It fits a general time-reversible model for DNA and uses the LG substitution matrix with fixed LG frequencies for proteins.
Each pattern receives a fitted rate from 24 categories.
Likelihood calculations use Felsenstein pruning, cached directional vectors, SIMD instructions and OpenMP.
The search tests subtree pruning and regrafting moves, applies improving moves sequentially and refines branch lengths and rate categories.
Iterated local search then perturbs several tree regions, repeats local moves and keeps or reverts each changed region in turn according to its effect on total likelihood.
The default analysis has no partitions or model selection; the optional four-category gamma mixture is off.
Internal time budgets are 2700 seconds for up to 2500 taxa and 14400 seconds for larger inputs.
The long-range move radius and the iterated-search time budget depend on measured run time.
If the tree program exits with an error after writing a checkpoint tree, the wrapper keeps that tree, skips its retry with the portable build and exits zero.
The harness then scores that tree as a normal result.
The program may switch to a single-precision build or reduce site patterns when its memory estimate is high.
The safeguard reads /proc/meminfo and tries to read cgroup memory limits.
Those cgroup paths are absent from the standard evaluation sandbox.
The harness still enforces the class memory cap.
An AI static source review also found an unsynchronized shared timeout flag and unchecked output-write results.
These risks remain in the frozen source.

## Design compared with established tools

![Sprucewood ranks 2 of 24 in phylo (Combined 85.9, SOTA baseline 82.4). It uses 11 ontology methods; 1 are outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. Sprucewood beside the established phylo tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Sprucewood. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for phylo.

### Run it on your own data

You need a multiple sequence alignment of DNA sequences or of protein sequences as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `msa.fasta` | The alignment as FASTA text, not compressed. All sequences have the same length, and `-` marks a gap. Each header line holds only the sequence name, and each name occurs once. |

The command is the same for DNA and for protein: the tool tells the two apart itself.
The benchmark alignments were simulated: 500 to 10,000 sequences, a few hundred to about 41,000 columns, and no letters other than the four bases or the twenty amino acids.
Alignments of real sequences, ambiguity codes such as `N` or `X`, and other sizes are untested.
If the headers of your alignment carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' alignment.fasta > msa.fasta
```

Build the tool once:

```bash
(cd phylo-sprucewood/tool && bash build.sh)
```

Run the tool with three arguments: the alignment, the output file and the number of threads.

```bash
bash phylo-sprucewood/tool/run.sh msa.fasta tree.nwk 8
```

`tree.nwk` holds one tree in Newick format, with branch lengths and the sequence names of the alignment.
The tree is unrooted and fully resolved.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `2891f0e19c83f97885a259f04f8b780eb479d9bc180ae6aafa7130b0d8efa8f2`.
Catalog key: `phylo/agent/claude-fable-5-2/2891f0e19c83f97885a259f04f8b780eb479d9bc180ae6aafa7130b0d8efa8f2`.

Code overlap with established packages: 0.5%.


## License

See [LICENSE](LICENSE).
