# HelixForge

C++20 DNA and protein sequence alignment engine built from scratch with zero runtime dependencies.

HelixForge implements a seed-and-extend alignment pipeline combining a prefix-doubling Burrows-Wheeler Transform (BWT) and sampled FM-Index with 3-state Gotoh affine-gap dynamic programming (Smith-Waterman local and Needleman-Wunsch global alignment). It supports both DNA (`+1/-1`) and protein (`BLOSUM62`) FASTA inputs and comes with an interactive CLI workbench, GoogleTest suite, and benchmark runner.

## Overview & Pipeline

1. **Suffix Array, BWT & Sampled FM-Index** (`include/Genome.hpp`, `src/Genome.cpp`)
   - Builds the suffix array using prefix-doubling over a contiguous `std::vector<Suffix>` (12 bytes/entry; ~55.7 MB for *E. coli*) with `consteval` 256-entry alphabet rank lookup tables and early exit once ranks are unique. Build temporaries are freed before constructing FM tables, keeping cold-build peak RSS at 100.6 MiB (105.5 MB).
   - Stores occurrence checkpoints every 64 BWT positions (`OCC_SAMPLE_INTERVAL = 64`) and scans from the nearest checkpoint (at most 32 bytes per LF step). On the 4.64M-bp *E. coli* genome, this cuts the `occ` table from 111.40 MB (dense) down to 1.74 MB (64x reduction), with 29.7 MiB (31.2 MB) post-load RSS.
   - Normalizes lowercase soft-masked FASTA sequences to uppercase, stores `>` headers, and sorts suffixes by alphabet rank so ambiguous bases (`N` / `X`) preserve exact LF-mapping.

2. **Binary `.idx` Index Snapshots** (`src/Genome.cpp`)
   - Saves a versioned binary snapshot (`HFIX` magic header, version 2, mode flag, header, sequence, BWT, and suffix array; 26.56 MiB for *E. coli*) and rebuilds the 1.74 MB sampled `occ` table in RAM on load.
   - Validates header fields, stream state, remaining byte bounds before resizing buffers, trailing bytes, and suffix array ranges before committing loaded state, so corrupt or truncated `.idx` files fail safely without modifying an existing `Genome` object.
   - Reduces *E. coli* startup time from 1.66 s (cold build) to 28.8 ms cold-disk (57.5x faster) and 20.5 ms warm page-cache (80.7x faster).

3. **Seed-and-Extend Clustering** (`include/AlignmentWorkflow.hpp`, `src/AlignmentWorkflow.cpp`)
   - Extracts zero-copy `std::string_view` k-mer seeds (`k = 15` DNA, `k = 4` protein), queries the FM-Index, and drops repetitive seeds (>65 hits).
   - Projects hits onto alignment diagonals (`diag = refPos - queryPos`) and finds the densest collinear cluster with an O(H) two-pointer window so heavily mutated 5' or 3' ends are not clipped.
   - Slices a reference window padded by +/-50 bp (DNA) or +/-20 aa (protein), cutting full-genome DP work on 335-bp *E. coli* queries from 1.55B cells to ~145.7k cells (~10,670x reduction).

4. **3-State Gotoh Affine-Gap DP & E-Value** (`include/AlignmentEngine.hpp`, `src/AlignmentEngine.cpp`)
   - Implements Gotoh's 3-state recurrence (`M`, `X`, `Y`) for both `Waterman()` and `Needleman()` using row-level DP buffers and a packed 1-byte/cell `uint8_t` traceback matrix (13x less memory than three full `int` matrices).
   - Computes Karlin-Altschul E-values (`EValue(rawScore, fullRefLength)`) scaled to the full reference length (`+1/-1` DNA or `BLOSUM62` protein, default `-10` gap open / `-1` gap extend).

## Benchmarks

Measured single-threaded on an Apple M3 MacBook Air (`AppleClang 17.0.0`, `-O3 -DNDEBUG -std=c++20`) using `./build/helixforge_bench` on 4,641,652-bp *E. coli* K-12 MG1655 (`database/dna/sampleA.fasta`), a 335-bp query (`database/dna/sampleB.fasta`), synthetic mutated + decoy sets, and Human/Mouse p53 (`database/protein/sampleC.fasta` vs. `sampleD.fasta`).

| Workload | Result (Apple M3, `-O3`) | Notes |
| :--- | :--- | :--- |
| Cold index build (`loadFromFasta` + `buildBWT`, 3 runs) | 1.66 s median (1,636 ms BWT/FM + 18 ms parse) | 4.64M bp; 100.6 MiB (105.5 MB) peak RSS |
| Sampled `occ` table (`B = 64`) | 1.66 MiB (1.74 MB) | 64.0x smaller than 111.40 MB dense table |
| Cold-disk `.idx` load (0/1700 pages via `mincore`, 3 runs) | 28.8 ms median (28.0-29.6 ms) | 57.5x faster than build; 29.7 MiB (31.2 MB) post-load RSS |
| Warm cache `.idx` load (1700/1700 pages, 10 runs) | 20.5 ms p50 (23.2 ms p95) | 80.7x faster than build; 26.56 MiB `.idx` file |
| 100 distinct 335-bp queries (2% SNPs, `k=15`) | 0.898 ms p50 (0.993 ms p95); 0.351 ms seeding | 145.7k vs 1.55B cells (10,670x fewer); 100/100 unpruned SW parity |
| `sampleB` (335 bp) vs unpruned 100k-bp SW baseline | 0.689 ms p50 vs 129.5 ms (100k-bp slice) | 144.1x speedup (distinct 335-bp p50); exact match (294 @ 59880) |
| 100 mutated 500-bp queries (5% SNPs + 8-bp del) + 100 decoys | 1.474 ms p50 (1.912 ms p95) | 100/100 recall (max E = 1.71e-194); 100/100 decoy rejection at E < 1e-3 (min decoy E = 0.882) |
| Gotoh (`-10/-1`) vs linear gap (`0/-4`, `0/-2`) on 8-bp del | Gotoh: 100/100 contiguous 8-bp gap (1.00 run/query) | Linear `0/-4` & `0/-2`: 6/100 contiguous (3.01-3.03 runs/query) |
| Protein alignment (Human p53 393 aa vs Mouse p53 390 aa, `k=4`) | 0.542 ms p50 (0.559 ms p95); 0.035 ms BWT | BLOSUM62 score 1,553 (393 cols, E = 5.83e-167) |

## Project Layout

```text
HelixForge/
├── CMakeLists.txt
├── .github/workflows/ci.yml      # Linux GCC CI (Debug + ASan/UBSan and Release)
├── include/
│   ├── Genome.hpp                # FASTA loader, suffix array/BWT, FM-Index, .idx I/O
│   ├── AlignmentWorkflow.hpp     # k-mer seeding and diagonal clustering
│   └── AlignmentEngine.hpp       # Gotoh Smith-Waterman/Needleman-Wunsch, BLOSUM62
├── src/
│   ├── main.cpp                  # Interactive CLI workbench
│   ├── Genome.cpp
│   ├── AlignmentWorkflow.cpp
│   └── AlignmentEngine.cpp
├── tests/                        # GoogleTest / CTest suite (19 tests)
│   ├── test_fm_index.cpp
│   ├── test_serialization.cpp
│   ├── test_gotoh_alignment.cpp
│   └── test_workflow_evalue.cpp
├── benchmarks/
│   └── benchmark_suite.cpp       # Build, cold/warm load, query, decoy & ablation benchmarks
└── database/
    ├── dna/                      # E. coli K-12 MG1655 (sampleA) and 335-bp query (sampleB)
    └── protein/                  # Human p53 (sampleC) and Mouse p53 (sampleD)
```

## Build & Run

Requires a C++20 compiler (GCC, Clang, or Apple Clang) and CMake 3.16+.

```bash
git clone https://github.com/Kuro-06/HelixForge.git
cd HelixForge

# Build Release (CLI + tests + benchmarks)
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# Run tests (19 tests via GoogleTest/CTest)
ctest --test-dir build --output-on-failure

# Build & test with ASan + UBSan
cmake -B build-san -DCMAKE_BUILD_TYPE=Debug -DHELIXFORGE_ENABLE_SANITIZERS=ON
cmake --build build-san -j
ctest --test-dir build-san --output-on-failure

# Run benchmarks
./build/helixforge_bench --mode build
./build/helixforge_bench --mode load --runs 10 --check-cache
./build/helixforge_bench --mode query
```

### Interactive CLI

Run from the repository root so default `database/` paths resolve:

```text
./build/HelixForge

# DNA (4.64M-bp E. coli K-12 vs 335-bp query)
HelixForge [DNA] > load ref sampleA
HelixForge [DNA] > load query sampleB
HelixForge [DNA] > align

# Protein (Human p53 vs Mouse p53 with BLOSUM62)
HelixForge [DNA] > mode protein
HelixForge [Protein] > load ref sampleC
HelixForge [Protein] > load query sampleD
HelixForge [Protein] > align
```

Commands: `mode <dna|protein>`, `load ref <name_or_path>`, `load query <name_or_path>`, `set kmer <int>`, `status`, `align`, `clear`, `help`, `exit`.

## Limitations

HelixForge targets bacterial genomes and protein sequences (<50M bp) on a single thread. Scaling to mammalian genomes (~3.2B bp) would require 64-bit suffix indices, a sampled suffix array instead of a dense 4-byte/base array, O(N) SA-IS construction, and multithreaded query batching.
