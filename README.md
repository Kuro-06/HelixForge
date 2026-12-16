# HelixForge

**A Zero-Dependency C++20 Genomic & Protein Sequence Alignment Engine**

HelixForge is a single-threaded, from-scratch C++20 bioinformatics alignment engine built with zero external libraries. It implements a **Seed-and-Extend** pipeline combining a Prefix-Doubling **Burrows-Wheeler Transform (BWT)** / **FM-Index** with **Gotoh affine-gap dynamic programming** (Smith-Waterman local and Needleman-Wunsch global alignment), supporting both DNA (`+1/-1`) and Protein (`BLOSUM62`) FASTA sequences inside a persistent interactive REPL workbench.

Built independently to run full-genome bacterial queries locally in sub-millisecond time without waiting on shared web-server alignment queues.

---

## Core Architecture & Pipeline

HelixForge breaks whole-genome sequence alignment into four stages:

### 1. Suffix Array, BWT & FM-Index (`include/Genome.hpp`, `src/Genome.cpp`)
- **Contiguous `std::sort` Prefix-Doubling (`O(N log² N)`):** Constructs the Suffix Array over a single contiguous `std::vector<Suffix>` (`12` bytes per struct; `55.7 MB` for *E. coli*) across `ceil(log2 N)` doubling passes, then derives the BWT string.
  - *Design trade-off:* An earlier prototype implemented `O(N log N)` radix prefix-doubling with per-pass dynamic bucket vectors. In practice, heap allocation churn and cache misses across millions of entries ran slower in wall-clock time than in-place `std::sort` (`introsort`) over contiguous 12-byte `Suffix` structs (`1.48 s` on `4.64M` bp at `235.6 MB` peak RSS).
- **Compact Mode-Switched Lookup Alphabets:** Maps characters via static lookup tables (`6` symbols for DNA, `25` for Protein) rather than naive 256-entry ASCII arrays, reducing occurrence-matrix row count by `97.6%` (DNA) / `90.2%` (Protein).
- **LF-Mapping Backward Search (`O(P + hits)`):** Precomputes cumulative character `counts` and prefix occurrence table `occ[|Σ|][N + 1]`, resolving exact k-mer suffix intervals in `O(P)` steps independent of reference length `N` and materializing reference coordinates in `O(hits)`.

### 2. Binary `.idx` Snapshots (`src/Genome.cpp`)
- Serializes `proteinFlag`, `header`, `originalSequence`, `bwtSequence`, and `suffixArray` to a compact binary `.idx` file (`26.56 MB` for *E. coli*) using buffered `std::ofstream` / `std::ifstream` binary I/O.
- Intentionally omits the `111.4 MB` dense occurrence table (`occ`) from disk and regenerates `counts` + `occ` sequentially in RAM (`O(|Σ| · N)`) on load, cutting startup time on `4.64M`-bp *E. coli* by **`25.4x`** (`1.48 s` cold build $\rightarrow$ `58.1 ms` median reload).

### 3. Seed-and-Extend Window Pruning (`include/AlignmentWorkflow.hpp`, `src/AlignmentWorkflow.cpp`)
- Slides zero-copy `std::string_view` k-mers (`k = 15` DNA, `k = 4` Protein) across the query and queries the FM-Index.
- Discards high-frequency repetitive seeds (`> 65` reference hits), sorts remaining coordinates, and runs 1D linear clustering with a dynamic gap threshold clamped to `[50, 3000]` bp.
- Slices a zero-copy `std::string_view` reference window padded by `±50` bp (DNA) or `±20` aa (Protein), pruning `4.64M × 335` (`1.55B`) DP cells down to `460 × 335` (`154.1k` cells — a **`10,090x` reduction**).

### 4. Gotoh 3-Matrix Affine-Gap DP & E-Value (`include/AlignmentEngine.hpp`, `src/AlignmentEngine.cpp`)
- Implements Gotoh's 3-matrix recurrence (`M`, `X`, `Y`) with affine gap penalties (`gapOpen = -10`, `gapExtend = -1`) for both local Smith-Waterman (`Waterman()`, wired to the REPL `align` command) and global Needleman-Wunsch (`Needleman()`).
- Routes substitution scoring between nucleotide `+1/-1` (DNA) and an embedded `24×24` `BLOSUM62` matrix (Protein), reconstructs gapped alignments via `TraceBack()`, and computes Karlin-Altschul E-values (`EValue()`).

---

## Performance Benchmarks

Measured single-threaded on an **Apple M3 MacBook Air** compiled in Release mode (`-O3 -DNDEBUG -std=c++20`) against the bundled **4,641,652-bp *E. coli* K-12 MG1655** complete genome (`database/dna/sampleA.fasta`, `ENA|U00096.3`), `335`-bp query (`database/dna/sampleB.fasta`), and Human/Mouse p53 orthologs (`database/protein/sampleC.fasta` vs. `sampleD.fasta`).

| Workload / Phase | Measured Runtime (Apple M3, `-O3`) | Memory / Scale | Complexity |
| :--- | :--- | :--- | :--- |
| **Cold Index Build** (`loadFromFasta` + `buildBWT` + FM tables) | **`1.48 s`** (`1,476.6 ms` build + `7.3 ms` warm FASTA parse) | `4,641,652` bp · `235.6 MB` peak RSS | `O(N log² N)` |
| **Cached `.idx` Reload** (`loadIndex` + RAM `occ` rebuild, 5 runs) | **`58.1 ms`** median (**`25.4x` faster** than cold build) | `26.56 MB` `.idx` file (skips `111.4 MB` `occ` disk I/O) | `O(\|Σ\| · N)` |
| **FM-Index Seeding & 1D Clustering** (`335`-bp query, `k=15`) | **`0.027 ms` (`27 µs`)** p50 (`0.036 ms` p95) | `321` sliding 15-mers (`267` hits, `262` clustered) | `O(P + hits)` per seed |
| **Full Local Alignment Pipeline** (`335`-bp `sampleB` on `4.64M`-bp *E. coli*) | **`0.55 ms`** p50 (`0.63 ms` p95) | `154.1k` DP cells (**`10,090x` fewer** than `1.55B`) | `O(W · Q)` local window |
| **Baseline: Unpruned `Waterman()` on `100k`-bp slice (`2.15%` of *E. coli*)** | **`191.6 ms`** (Seed-and-Extend full genome is **`347x` faster**) | `100,000 × 335` bp (`~8.9 s` linearly projected full genome) | `O(N · Q)` unpruned |
| **100 Mutated `500`-bp Queries** (`5%` SNPs + `8`-bp affine deletion) | **`1.23 ms`** p50 (`1.41 ms` p95) | **`100 / 100` (`100%`)** genomic locus recovery | `O(W · Q)` local window |
| **Protein Alignment** (Human p53 `393 aa` vs. Mouse p53 `390 aa`, `k=4`) | **`0.81 ms`** (`0.038 ms` BWT build) | `BLOSUM62` score `1,553` (`393`-aa alignment) | `O(W · Q)` local window |

---

## Project Structure

```text
HelixForge/
├── CMakeLists.txt
├── include/
│   ├── Genome.hpp              # FASTA loader, Suffix Array/BWT, FM-Index, .idx I/O
│   ├── AlignmentWorkflow.hpp   # Sliding k-mer seeder & 1D coordinate clustering
│   └── AlignmentEngine.hpp     # Gotoh 3-matrix Smith-Waterman/Needleman-Wunsch & BLOSUM62
├── src/
│   ├── main.cpp                # Persistent REPL workbench & chunked traceback output
│   ├── Genome.cpp
│   ├── AlignmentWorkflow.cpp
│   └── AlignmentEngine.cpp
└── database/
    ├── dna/                    # Bundled E. coli K-12 MG1655 (sampleA) & 335-bp query (sampleB)
    └── protein/                # Bundled Human p53 (sampleC) & Mouse p53 (sampleD)
```

---

## Quick Start

### Prerequisites
- C++20-compliant compiler (GCC, Clang, or Apple Clang)
- CMake `3.15+`

### Build (Release Mode Recommended)

```bash
git clone https://github.com/Kuro-06/HelixForge.git
cd HelixForge
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

*(Release `-O3` optimizations are essential for Prefix-Doubling and DP throughput.)*

### Interactive Workbench Examples

Run from the repository root so relative `database/` lookups resolve:

```text
./build/HelixForge

# --- DNA Example (4.64M-bp E. coli K-12 vs. 335-bp query) ---
HelixForge [DNA] > load ref sampleA
HelixForge [DNA] > load query sampleB
HelixForge [DNA] > align

# --- Protein Example (Human p53 vs. Mouse p53 using BLOSUM62) ---
HelixForge [DNA] > mode protein
HelixForge [Protein] > load ref sampleC
HelixForge [Protein] > load query sampleD
HelixForge [Protein] > align
```

Available REPL commands: `mode <dna|protein>`, `load ref <name_or_path>`, `load query <name_or_path>`, `set kmer <int>`, `status`, `align`, `clear`, `exit`.

---

## Known Limitations & Roadmap

HelixForge v1.0 is optimized for bacterial genomes and protein orthologs (`< 50M` bp). Known technical constraints and planned engineering upgrades:

- **Memory Compression for Mammalian Genomes (`3.2B` bp):** The current FM-Index stores an uncompressed `occ[|Σ|][N + 1]` table (`111.4 MB` for *E. coli*) and 32-bit `int` indices. Scaling to human-scale genomes requires 64-bit offsets, sampled `occ` checkpoints (e.g., every 64 bases with 2-bit packed BWT + `popcount`), sampled Suffix Arrays, and `O(N)` SA-IS construction.
- **Traceback, Statistical & Edge-Case Hardening:**
  - Upgrade Gotoh `TraceBack()` from a single direction matrix to explicit 3-state (`M`/`X`/`Y`) transition bitmasks for exact multi-base gap path reconstruction.
  - Pass full reference genome length (rather than the cropped local window length) and gapped Karlin-Altschul constants into `EValue()`.
  - Normalize lowercase soft-masked FASTA bases via `std::toupper` and auto-index after a `Query > Reference` swap in the REPL.
  - Replace 1D reference-only clustering with 2D diagonal collinear chaining (`refPos - qryPos`) to prevent upstream clipping on 3'-anchored hits.
- **Testing & Multi-Threaded Batch Processing:** Add a `Catch2`/`CTest` regression suite with Linux GitHub Actions CI and a lock-free `std::thread` batch runner over immutable FM-Index tables for multi-read FASTQ workloads.
