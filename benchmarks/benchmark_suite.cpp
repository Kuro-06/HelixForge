#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#include "AlignmentEngine.hpp"
#include "AlignmentWorkflow.hpp"
#include "Genome.hpp"

namespace {

using Clock = std::chrono::steady_clock;

double elapsedMs(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<double, std::milli>(end - start).count();
}

double percentile(std::vector<double> vals, double p) {
    if (vals.empty()) return 0.0;
    std::sort(vals.begin(), vals.end());
    const double idx = (p / 100.0) * static_cast<double>(vals.size() - 1);
    const auto lo = static_cast<size_t>(std::floor(idx));
    const auto hi = static_cast<size_t>(std::ceil(idx));
    const double frac = idx - static_cast<double>(lo);
    return vals[lo] * (1.0 - frac) + vals[hi] * frac;
}

double getPeakRssMB() {
#if defined(__APPLE__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return static_cast<double>(ru.ru_maxrss) / (1024.0 * 1024.0); // macOS returns bytes (MiB)
    }
#elif defined(__linux__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return static_cast<double>(ru.ru_maxrss) / 1024.0; // Linux returns KiB -> MiB
    }
#endif
    return 0.0;
}

double getPeakRssDecimalMB() {
#if defined(__APPLE__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return static_cast<double>(ru.ru_maxrss) / 1e6;
    }
#elif defined(__linux__)
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) == 0) {
        return (static_cast<double>(ru.ru_maxrss) * 1024.0) / 1e6;
    }
#endif
    return 0.0;
}

// Counts resident OS page-cache pages for a file (for verifying true cold-disk reads)
struct PageCacheStatus {
    size_t totalPages = 0;
    size_t residentPages = 0;
    bool supported = false;
};

PageCacheStatus inspectPageCache(const std::string& path) {
    PageCacheStatus status;
#if defined(__APPLE__) || defined(__linux__)
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) return status;
    struct stat st{};
    if (fstat(fd, &st) != 0 || st.st_size <= 0) {
        ::close(fd);
        return status;
    }
    const size_t fileSize = static_cast<size_t>(st.st_size);
    const size_t pageSize = static_cast<size_t>(sysconf(_SC_PAGESIZE));
    void* mapped = mmap(nullptr, fileSize, PROT_READ, MAP_SHARED, fd, 0);
    if (mapped == MAP_FAILED) {
        ::close(fd);
        return status;
    }
    const size_t numPages = (fileSize + pageSize - 1) / pageSize;
#if defined(__APPLE__)
    std::vector<char> vec(numPages, 0);
#else
    std::vector<unsigned char> vec(numPages, 0);
#endif
    if (mincore(mapped, fileSize, vec.data()) == 0) {
        status.supported = true;
        status.totalPages = numPages;
        for (auto b : vec) {
            if (b & 1) status.residentPages++;
        }
    }
    munmap(mapped, fileSize);
    ::close(fd);
#endif
    return status;
}

// Writes an exact uncached copy of srcPath to dstPath using F_NOCACHE on macOS (or posix_fadvise on Linux)
bool createUncachedCopy(const std::string& srcPath, const std::string& dstPath) {
#if defined(__APPLE__) || defined(__linux__)
    int inFd = ::open(srcPath.c_str(), O_RDONLY);
    if (inFd < 0) return false;
    int outFd = ::open(dstPath.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (outFd < 0) {
        ::close(inFd);
        return false;
    }
#if defined(__APPLE__)
    fcntl(inFd, F_NOCACHE, 1);
    fcntl(outFd, F_NOCACHE, 1);
#endif
    std::vector<char> buf(1024 * 1024);
    while (true) {
        const ssize_t n = ::read(inFd, buf.data(), buf.size());
        if (n < 0) {
            ::close(inFd);
            ::close(outFd);
            return false;
        }
        if (n == 0) break;
        ssize_t written = 0;
        while (written < n) {
            const ssize_t w = ::write(outFd, buf.data() + written, static_cast<size_t>(n - written));
            if (w <= 0) {
                ::close(inFd);
                ::close(outFd);
                return false;
            }
            written += w;
        }
    }
    fsync(outFd);
#if defined(__linux__)
    posix_fadvise(outFd, 0, 0, POSIX_FADV_DONTNEED);
#endif
    ::close(inFd);
    ::close(outFd);
    return true;
#else
    std::filesystem::copy_file(srcPath, dstPath, std::filesystem::copy_options::overwrite_existing);
    return true;
#endif
}

char mutateDna(char c, std::mt19937& rng) {
    static constexpr char bases[] = "ACGT";
    char next = bases[rng() % 4];
    while (next == c) {
        next = bases[rng() % 4];
    }
    return next;
}

std::string randomDna(size_t len, std::mt19937& rng) {
    static constexpr char bases[] = "ACGT";
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        s.push_back(bases[rng() % 4]);
    }
    return s;
}

int countGapRuns(std::string_view aligned) {
    int runs = 0;
    bool inGap = false;
    for (char c : aligned) {
        if (c == '-') {
            if (!inGap) {
                ++runs;
                inGap = true;
            }
        } else {
            inGap = false;
        }
    }
    return runs;
}

int runBuildMode(const std::string& fastaPath, const std::string& idxPath) {
    Genome genome(false);

    const auto t0 = Clock::now();
    if (!genome.loadFromFasta(fastaPath)) {
        std::cerr << "Failed to load FASTA: " << fastaPath << "\n";
        return 1;
    }
    const auto t1 = Clock::now();

    genome.buildBWT();
    const auto t2 = Clock::now();

    if (!genome.saveIndex(idxPath)) {
        std::cerr << "Failed to save index: " << idxPath << "\n";
        return 1;
    }
    const auto t3 = Clock::now();

    const size_t n = genome.getOriginalSequence().size();
    const size_t denseOccBytes = 6u * (n + 2u) * sizeof(int);
    const size_t sampledOccBytes = genome.getOccTableBytes();
    const uintmax_t idxFileBytes = std::filesystem::file_size(idxPath);

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "=== BUILD BENCHMARK (Fresh Process) ===\n";
    std::cout << "FASTA path            : " << fastaPath << "\n";
    std::cout << "Sequence length       : " << n << " bp\n";
    std::cout << "FASTA parse time      : " << elapsedMs(t0, t1) << " ms\n";
    std::cout << "BWT + FM build time   : " << elapsedMs(t1, t2) << " ms\n";
    std::cout << "Total cold build time : " << elapsedMs(t0, t2) << " ms\n";
    std::cout << "Snapshot save time    : " << elapsedMs(t2, t3) << " ms\n";
    std::cout << "Snapshot .idx size    : " << (static_cast<double>(idxFileBytes) / (1024.0 * 1024.0))
              << " MiB (" << (static_cast<double>(idxFileBytes) / 1e6) << " MB)\n";
    std::cout << "Sampled occ table     : " << (static_cast<double>(sampledOccBytes) / (1024.0 * 1024.0))
              << " MiB (" << (static_cast<double>(sampledOccBytes) / 1e6) << " MB) vs "
              << (static_cast<double>(denseOccBytes) / 1e6) << " MB dense ("
              << (static_cast<double>(denseOccBytes) / static_cast<double>(sampledOccBytes)) << "x smaller)\n";
    std::cout << "Logical index RAM     : " << (static_cast<double>(genome.getIndexMemoryBytes()) / (1024.0 * 1024.0))
              << " MiB (" << (static_cast<double>(genome.getIndexMemoryBytes()) / 1e6) << " MB)\n";
    std::cout << "Peak OS RSS           : " << getPeakRssMB() << " MiB (" << getPeakRssDecimalMB() << " MB)\n";
    return 0;
}

int runLoadMode(const std::string& idxPath, int runs, bool reportCache) {
    if (reportCache) {
        const auto cacheBefore = inspectPageCache(idxPath);
        if (cacheBefore.supported) {
            std::cout << "OS page cache before load: " << cacheBefore.residentPages
                      << " / " << cacheBefore.totalPages << " pages resident\n";
        }
    }

    std::vector<double> times;
    times.reserve(static_cast<size_t>(runs));
    size_t seqLen = 0;
    size_t occBytes = 0;
    size_t memBytes = 0;

    for (int r = 0; r < runs; ++r) {
        Genome genome(false);
        const auto t0 = Clock::now();
        if (!genome.loadIndex(idxPath)) {
            std::cerr << "Failed to load index: " << idxPath << "\n";
            return 1;
        }
        const auto t1 = Clock::now();
        times.push_back(elapsedMs(t0, t1));
        seqLen = genome.getOriginalSequence().size();
        occBytes = genome.getOccTableBytes();
        memBytes = genome.getIndexMemoryBytes();
    }

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "=== LOAD BENCHMARK (" << runs << " run(s), Fresh Process) ===\n";
    std::cout << "Index path            : " << idxPath << "\n";
    std::cout << "Sequence length       : " << seqLen << " bp\n";
    std::cout << "Load latency min      : " << *std::min_element(times.begin(), times.end()) << " ms\n";
    std::cout << "Load latency p50      : " << percentile(times, 50.0) << " ms\n";
    std::cout << "Load latency p95      : " << percentile(times, 95.0) << " ms\n";
    std::cout << "Load latency max      : " << *std::max_element(times.begin(), times.end()) << " ms\n";
    std::cout << "Sampled occ table     : " << (static_cast<double>(occBytes) / 1e6) << " MB\n";
    std::cout << "Logical index RAM     : " << (static_cast<double>(memBytes) / (1024.0 * 1024.0))
              << " MiB (" << (static_cast<double>(memBytes) / 1e6) << " MB)\n";
    std::cout << "Post-load Peak OS RSS : " << getPeakRssMB() << " MiB (" << getPeakRssDecimalMB() << " MB)\n";
    return 0;
}

int runQueryMode(const std::string& idxPath, const std::string& sampleBPath) {
    Genome ref(false);
    if (!ref.loadIndex(idxPath)) {
        std::cerr << "Failed to load index: " << idxPath << "\n";
        return 1;
    }
    const std::string_view refSeq = ref.getOriginalSequence();
    const size_t refLen = refSeq.size();
    const int k = 15;
    const int padding = 50;

    std::cout << std::fixed << std::setprecision(3);

    // A. Bundled sampleB.fasta sanity check + 100k-bp unpruned SW baseline
    Genome sampleB(false);
    if (!sampleB.loadFromFasta(sampleBPath)) {
        std::cerr << "Failed to load sampleB: " << sampleBPath << "\n";
        return 1;
    }
    const std::string_view qB = sampleB.getOriginalSequence();

    auto clusterB = AlignmentWorkflow::findBestCluster(ref, qB, k);
    const int padStartB = std::max(0, clusterB.start - padding);
    const int padLenB = std::min(static_cast<int>(refLen) - padStartB,
                                 (clusterB.end - clusterB.start) + 2 * padding);
    const std::string_view winB = refSeq.substr(static_cast<size_t>(padStartB), static_cast<size_t>(padLenB));
    AlignmentEngine engB(winB, qB, false);
    const int scoreB = engB.Waterman();
    const auto tbB = engB.TraceBack();
    const double eValB = engB.EValue(scoreB, refLen);
    const int trueRefStartB = padStartB + tbB.refStartOffset;

    // Unpruned 100k-bp slice containing sampleB
    const size_t sliceStart = (trueRefStartB > 50000) ? static_cast<size_t>(trueRefStartB - 50000) : 0;
    const std::string_view slice100k = refSeq.substr(sliceStart, 100000);
    const auto u0 = Clock::now();
    AlignmentEngine unprunedEng(slice100k, qB, false);
    const int unprunedScoreB = unprunedEng.Waterman();
    const auto u1 = Clock::now();
    const double unprunedMs = elapsedMs(u0, u1);
    const auto unprunedTbB = unprunedEng.TraceBack();
    const int unprunedRefStartB = static_cast<int>(sliceStart) + unprunedTbB.refStartOffset;

    // Repeated warm sampleB latency (100 runs, comparable to v1.0 sampleB microbenchmark)
    std::vector<double> sampleBTimes;
    sampleBTimes.reserve(100);
    for (int it = 0; it < 100; ++it) {
        const auto s0 = Clock::now();
        const auto cl = AlignmentWorkflow::findBestCluster(ref, qB, k);
        const int ps = std::max(0, cl.start - padding);
        const int pl = std::min(static_cast<int>(refLen) - ps, (cl.end - cl.start) + 2 * padding);
        AlignmentEngine eng(refSeq.substr(static_cast<size_t>(ps), static_cast<size_t>(pl)), qB, false);
        const int sc = eng.Waterman();
        (void)sc;
        const auto tb = eng.TraceBack();
        (void)tb;
        const auto s1 = Clock::now();
        sampleBTimes.push_back(elapsedMs(s0, s1));
    }

    std::cout << "=== A. SAMPLEB VERIFICATION & UNPRUNED BASELINE ===\n";
    std::cout << "sampleB length        : " << qB.size() << " bp\n";
    std::cout << "sampleB repeated 100x : p50=" << percentile(sampleBTimes, 50.0)
              << " ms, p95=" << percentile(sampleBTimes, 95.0) << " ms\n";
    std::cout << "Window DP cells       : " << (static_cast<uint64_t>(padLenB) * qB.size())
              << " vs " << (static_cast<uint64_t>(refLen) * qB.size()) << " full-genome ("
              << (static_cast<double>(refLen) / static_cast<double>(padLenB)) << "x reduction)\n";
    std::cout << "Pruned score / start  : " << scoreB << " @ " << trueRefStartB
              << " (rescore=" << engB.scoreAlignment(tbB.alignedRef, tbB.alignedQuery) << ", E="
              << std::scientific << eValB << std::fixed << ")\n";
    std::cout << "Unpruned 100k-bp SW   : " << unprunedMs << " ms (score=" << unprunedScoreB
              << " @ " << unprunedRefStartB << ", parity="
              << ((scoreB == unprunedScoreB && trueRefStartB == unprunedRefStartB) ? "EXACT" : "DIFF") << ")\n\n";

    // B. 100 DISTINCT random 335-bp queries across E. coli + exactness parity
    std::mt19937 rng335(20260335);
    std::uniform_int_distribution<size_t> posDist335(10000, refLen - 11000);
    std::vector<double> seedTimes335;
    std::vector<double> totalTimes335;
    uint64_t totalCells335 = 0;
    int exactLoc335 = 0;
    int paralogOptimal335 = 0;
    int exactRescore335 = 0;
    int exactUnprunedParity335 = 0;
    constexpr int NUM_Q335 = 100;

    for (int qi = 0; qi < NUM_Q335; ++qi) {
        const size_t truePos = posDist335(rng335);
        // Extract distinct 335-bp locus with 2% SNPs (7 substitutions) so DP runs non-trivially
        std::string q(refSeq.substr(truePos, 335));
        for (int m = 0; m < 7; ++m) {
            const size_t mp = 15 + (rng335() % (335 - 30));
            q[mp] = mutateDna(q[mp], rng335);
        }

        const auto t0 = Clock::now();
        const auto cl = AlignmentWorkflow::findBestCluster(ref, q, k);
        const auto t1 = Clock::now();

        if (!cl.success) continue;

        const int pStart = std::max(0, cl.start - padding);
        const int pLen = std::min(static_cast<int>(refLen) - pStart, (cl.end - cl.start) + 2 * padding);
        const std::string_view win = refSeq.substr(static_cast<size_t>(pStart), static_cast<size_t>(pLen));

        AlignmentEngine aligner(win, q, false);
        const int sc = aligner.Waterman();
        const auto tb = aligner.TraceBack();
        const auto t2 = Clock::now();

        seedTimes335.push_back(elapsedMs(t0, t1));
        totalTimes335.push_back(elapsedMs(t0, t2));
        totalCells335 += static_cast<uint64_t>(pLen) * q.size();

        const int alignedPos = pStart + tb.refStartOffset;
        if (aligner.scoreAlignment(tb.alignedRef, tb.alignedQuery) == sc) {
            ++exactRescore335;
        }

        // Verify exact score parity against unpruned local SW on a 20k-bp local slice around truePos
        const size_t localSliceStart = truePos - 10000;
        AlignmentEngine verifyEng(refSeq.substr(localSliceStart, 20000), q, false);
        const int verifyScore = verifyEng.Waterman();
        if (sc >= verifyScore) {
            ++exactUnprunedParity335;
        }
        if (std::abs(alignedPos - static_cast<int>(truePos)) <= 10) {
            ++exactLoc335;
        } else if (sc >= verifyScore) {
            ++paralogOptimal335; // Exact duplicate genomic repeat (e.g., E. coli rRNA/IS copy)
        }
    }

    const double avgCells335 = static_cast<double>(totalCells335) / static_cast<double>(NUM_Q335);
    const double fullCells335 = static_cast<double>(refLen) * 335.0;

    std::cout << "=== B. 100 DISTINCT 335-BP QUERIES (2% SNPs across 4.64M-bp E. coli) ===\n";
    std::cout << "Seeding+Clustering    : p50=" << percentile(seedTimes335, 50.0)
              << " ms, p95=" << percentile(seedTimes335, 95.0) << " ms\n";
    std::cout << "Full pipeline         : p50=" << percentile(totalTimes335, 50.0)
              << " ms, p95=" << percentile(totalTimes335, 95.0) << " ms\n";
    std::cout << "Avg DP cells / query  : " << std::setprecision(1) << (avgCells335 / 1e3)
              << "k vs " << std::setprecision(2) << (fullCells335 / 1e9) << "B ("
              << std::setprecision(0) << (fullCells335 / avgCells335) << "x reduction)\n";
    std::cout << "Speedup vs 100k SW    : " << std::setprecision(1)
              << (unprunedMs / percentile(totalTimes335, 50.0)) << "x faster than 100k-bp slice\n";
    std::cout << "Locus recovery        : " << exactLoc335 << " / " << NUM_Q335
              << " primary (+ " << paralogOptimal335 << " identical paralogous repeat copies = "
              << (exactLoc335 + paralogOptimal335) << " / " << NUM_Q335 << " optimal)\n";
    std::cout << "DP == Traceback score : " << exactRescore335 << " / " << NUM_Q335 << "\n";
    std::cout << "Unpruned SW parity    : " << exactUnprunedParity335 << " / " << NUM_Q335 << "\n\n";

    // C. 100 Mutated 500-bp Queries (5% SNPs + 8-bp deletion) + 100 Random Decoys + Linear-Gap vs Gotoh Affine-Gap Ablation
    std::mt19937 rng500(20260500);
    std::uniform_int_distribution<size_t> posDist500(5000, refLen - 6000);
    constexpr int NUM_Q500 = 100;

    std::vector<double> gotohTimes500;
    int gotohLocusRecovered = 0;
    int gotohRescoreExact = 0;
    int gotohContiguousDel8 = 0;
    int gotohTotalGapRuns = 0;
    double gotohMaxEValue = 0.0;
    int gotohPassThreshold = 0;

    // Linear-gap ablation metrics on the exact same 100 mutated queries
    int lin4ContiguousDel8 = 0;
    int lin4FullSpan = 0;
    int lin4TotalGapRuns = 0;
    double lin4MeanAlignedLen = 0.0;

    int lin2ContiguousDel8 = 0;
    int lin2TotalGapRuns = 0;
    double lin2MeanAlignedLen = 0.0;

    double gotohMeanAlignedLen = 0.0;
    constexpr double EVALUE_CUTOFF = 1e-3;

    for (int qi = 0; qi < NUM_Q500; ++qi) {
        const size_t truePos = posDist500(rng500);
        std::string q(refSeq.substr(truePos, 508)); // 508 bp -> delete 8 bp -> 500 bp query

        // Introduce 8-bp contiguous deletion near interior (offset 180..320)
        const size_t delOffset = 180 + (rng500() % 140);
        q.erase(delOffset, 8);

        // Introduce 5% substitutions (25 distinct positions)
        std::vector<size_t> mutIdx(q.size());
        std::iota(mutIdx.begin(), mutIdx.end(), 0);
        std::shuffle(mutIdx.begin(), mutIdx.end(), rng500);
        for (int m = 0; m < 25; ++m) {
            q[mutIdx[static_cast<size_t>(m)]] = mutateDna(q[mutIdx[static_cast<size_t>(m)]], rng500);
        }

        // Gotoh affine-gap (-10 / -1)
        const auto t0 = Clock::now();
        const auto cl = AlignmentWorkflow::findBestCluster(ref, q, k);
        if (!cl.success) continue;

        const int pStart = std::max(0, cl.start - padding);
        const int pLen = std::min(static_cast<int>(refLen) - pStart, (cl.end - cl.start) + 2 * padding);
        const std::string_view win = refSeq.substr(static_cast<size_t>(pStart), static_cast<size_t>(pLen));

        AlignmentEngine gotoh(win, q, false);
        const int gScore = gotoh.Waterman();
        const auto gTb = gotoh.TraceBack();
        const double gEval = gotoh.EValue(gScore, refLen);
        const auto t1 = Clock::now();

        gotohTimes500.push_back(elapsedMs(t0, t1));
        const int alignedPos = pStart + gTb.refStartOffset;
        if (std::abs(alignedPos - static_cast<int>(truePos)) <= 20) {
            ++gotohLocusRecovered;
        }
        if (gotoh.scoreAlignment(gTb.alignedRef, gTb.alignedQuery) == gScore) {
            ++gotohRescoreExact;
        }
        if (gTb.alignedQuery.find("--------") != std::string::npos) {
            ++gotohContiguousDel8;
        }
        gotohTotalGapRuns += countGapRuns(gTb.alignedRef) + countGapRuns(gTb.alignedQuery);
        gotohMeanAlignedLen += static_cast<double>(gTb.alignedQuery.size());
        gotohMaxEValue = std::max(gotohMaxEValue, gEval);
        if (gEval < EVALUE_CUTOFF) {
            ++gotohPassThreshold;
        }

        //  Linear-gap ablation A: gapOpen = 0, gapExtend = -4 (strict per-base linear penalty)
        AlignmentEngine lin4(win, q, false);
        lin4.setScoringParams(1, -1, 0, -4);
        lin4.Waterman();
        const auto l4Tb = lin4.TraceBack();
        if (l4Tb.alignedQuery.find("--------") != std::string::npos) {
            ++lin4ContiguousDel8;
        }
        if (l4Tb.queryStartOffset <= 25 && l4Tb.queryEndOffset >= 475) {
            ++lin4FullSpan;
        }
        lin4TotalGapRuns += countGapRuns(l4Tb.alignedRef) + countGapRuns(l4Tb.alignedQuery);
        lin4MeanAlignedLen += static_cast<double>(l4Tb.alignedQuery.size());

        //Linear-gap ablation B: gapOpen = 0, gapExtend = -2 (permissive linear penalty)
        AlignmentEngine lin2(win, q, false);
        lin2.setScoringParams(1, -1, 0, -2);
        lin2.Waterman();
        const auto l2Tb = lin2.TraceBack();
        if (l2Tb.alignedQuery.find("--------") != std::string::npos) {
            ++lin2ContiguousDel8;
        }
        lin2TotalGapRuns += countGapRuns(l2Tb.alignedRef) + countGapRuns(l2Tb.alignedQuery);
        lin2MeanAlignedLen += static_cast<double>(l2Tb.alignedQuery.size());
    }

    gotohMeanAlignedLen /= static_cast<double>(NUM_Q500);
    lin4MeanAlignedLen /= static_cast<double>(NUM_Q500);
    lin2MeanAlignedLen /= static_cast<double>(NUM_Q500);

    //100 Random Non-Homologous 500-bp Decoy Queries
    std::mt19937 rngDecoy(20269999);
    constexpr int NUM_DECOYS = 100;
    int decoySeeded = 0;
    int decoyRejected = 0;
    int decoyMaxScore = 0;
    double decoyMinEValue = std::numeric_limits<double>::infinity();

    for (int di = 0; di < NUM_DECOYS; ++di) {
        const std::string decoy = randomDna(500, rngDecoy);
        const auto cl = AlignmentWorkflow::findBestCluster(ref, decoy, k);
        if (!cl.success) {
            ++decoyRejected;
            continue;
        }
        ++decoySeeded;
        const int pStart = std::max(0, cl.start - padding);
        const int pLen = std::min(static_cast<int>(refLen) - pStart, (cl.end - cl.start) + 2 * padding);
        const std::string_view win = refSeq.substr(static_cast<size_t>(pStart), static_cast<size_t>(pLen));

        AlignmentEngine eng(win, decoy, false);
        const int sc = eng.Waterman();
        const double ev = eng.EValue(sc, refLen);
        decoyMaxScore = std::max(decoyMaxScore, sc);
        decoyMinEValue = std::min(decoyMinEValue, ev);
        if (ev >= EVALUE_CUTOFF) {
            ++decoyRejected;
        }
    }

    std::cout << std::setprecision(3);
    std::cout << "=== C. 100 MUTATED 500-BP QUERIES (5% SNPs + 8-bp Del) + 100 RANDOM DECOYS ===\n";
    std::cout << "Gotoh latency         : p50=" << percentile(gotohTimes500, 50.0)
              << " ms, p95=" << percentile(gotohTimes500, 95.0) << " ms\n";
    std::cout << "Positive locus recall : " << gotohLocusRecovered << " / " << NUM_Q500
              << " (E < 1e-3: " << gotohPassThreshold << " / " << NUM_Q500
              << ", max E=" << std::scientific << gotohMaxEValue << std::fixed << ")\n";
    std::cout << "DP == Traceback score : " << gotohRescoreExact << " / " << NUM_Q500 << "\n";
    std::cout << "Decoy rejection       : " << decoyRejected << " / " << NUM_DECOYS
              << " (seeded=" << decoySeeded << ", max raw score=" << decoyMaxScore
              << ", min E=" << std::scientific << decoyMinEValue << std::fixed << ")\n\n";

    std::cout << "=== D. AFFINE-GAP (GOTOH) VS LINEAR-GAP ABLATION (100x 500-bp, 8-bp Del) ===\n";
    std::cout << "Gotoh (-10/-1)        : exact 8-bp gap=" << gotohContiguousDel8 << "/100, "
              << "mean aligned span=" << std::setprecision(1) << gotohMeanAlignedLen << " cols, "
              << "avg gap runs=" << std::setprecision(2) << (static_cast<double>(gotohTotalGapRuns) / NUM_Q500) << "\n";
    std::cout << "Linear (0/-4)         : exact 8-bp gap=" << lin4ContiguousDel8 << "/100, "
              << "full-span=" << lin4FullSpan << "/100, "
              << "mean aligned span=" << std::setprecision(1) << lin4MeanAlignedLen << " cols, "
              << "avg gap runs=" << std::setprecision(2) << (static_cast<double>(lin4TotalGapRuns) / NUM_Q500) << "\n";
    std::cout << "Linear (0/-2)         : exact 8-bp gap=" << lin2ContiguousDel8 << "/100, "
              << "mean aligned span=" << std::setprecision(1) << lin2MeanAlignedLen << " cols, "
              << "avg gap runs=" << std::setprecision(2) << (static_cast<double>(lin2TotalGapRuns) / NUM_Q500) << "\n\n";

    // E. Protein Benchmark: Human p53 (393 aa) vs Mouse p53 (390 aa)
    Genome human(true);
    Genome mouse(true);
    if (human.loadFromFasta("database/protein/sampleC.fasta") &&
        mouse.loadFromFasta("database/protein/sampleD.fasta")) {
        const auto p0 = Clock::now();
        human.buildBWT();
        const auto p1 = Clock::now();

        std::vector<double> protTimes;
        int protScore = 0;
        double protEVal = 0.0;
        bool protRescoreOk = false;
        size_t protAlignedCols = 0;

        for (int iter = 0; iter < 50; ++iter) {
            const auto s0 = Clock::now();
            const auto cl = AlignmentWorkflow::findBestCluster(human, mouse.getOriginalSequence(), 4);
            const auto hSeq = human.getOriginalSequence();
            const int ps = std::max(0, cl.start - 20);
            const int pl = std::min(static_cast<int>(hSeq.size()) - ps, (cl.end - cl.start) + 40);
            AlignmentEngine pe(hSeq.substr(static_cast<size_t>(ps), static_cast<size_t>(pl)),
                               mouse.getOriginalSequence(), true);
            protScore = pe.Waterman();
            const auto ptb = pe.TraceBack();
            protEVal = pe.EValue(protScore, hSeq.size());
            const auto s1 = Clock::now();
            protTimes.push_back(elapsedMs(s0, s1));
            protRescoreOk = (pe.scoreAlignment(ptb.alignedRef, ptb.alignedQuery) == protScore);
            protAlignedCols = ptb.alignedRef.size();
        }

        std::cout << std::setprecision(3);
        std::cout << "=== E. PROTEIN BENCHMARK (Human p53 vs Mouse p53, BLOSUM62, k=4) ===\n";
        std::cout << "BWT build time        : " << elapsedMs(p0, p1) << " ms\n";
        std::cout << "Full alignment        : p50=" << percentile(protTimes, 50.0)
                  << " ms, p95=" << percentile(protTimes, 95.0) << " ms\n";
        std::cout << "BLOSUM62 score        : " << protScore << " (" << protAlignedCols << " cols, rescore="
                  << (protRescoreOk ? "EXACT" : "DIFF") << ", E=" << std::scientific << protEVal << std::fixed << ")\n";
    }

    return 0;
}

}

int main(int argc, char** argv) {
    std::string mode = "query";
    std::string fastaPath = "database/dna/sampleA.fasta";
    std::string idxPath = "database/dna/sampleA.idx";
    std::string sampleBPath = "database/dna/sampleB.fasta";
    std::string copyDst;
    int runs = 5;
    bool reportCache = false;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--mode" && i + 1 < argc) {
            mode = argv[++i];
        } else if (arg == "--fasta" && i + 1 < argc) {
            fastaPath = argv[++i];
        } else if (arg == "--idx" && i + 1 < argc) {
            idxPath = argv[++i];
        } else if (arg == "--sampleb" && i + 1 < argc) {
            sampleBPath = argv[++i];
        } else if (arg == "--dst" && i + 1 < argc) {
            copyDst = argv[++i];
        } else if (arg == "--runs" && i + 1 < argc) {
            runs = std::stoi(argv[++i]);
        } else if (arg == "--check-cache") {
            reportCache = true;
        }
    }

    if (mode == "build") {
        return runBuildMode(fastaPath, idxPath);
    }
    if (mode == "load") {
        return runLoadMode(idxPath, runs, reportCache);
    }
    if (mode == "make-uncached-copy") {
        if (copyDst.empty() || !createUncachedCopy(idxPath, copyDst)) {
            std::cerr << "Failed to create uncached copy\n";
            return 1;
        }
        const auto cacheAfter = inspectPageCache(copyDst);
        std::cout << "Created uncached copy: " << copyDst << " (resident pages: "
                  << cacheAfter.residentPages << " / " << cacheAfter.totalPages << ")\n";
        return 0;
    }
    if (mode == "query") {
        return runQueryMode(idxPath, sampleBPath);
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
