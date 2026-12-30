#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "Genome.hpp"

namespace {

std::vector<int> bruteForceFindAll(std::string_view text, std::string_view pattern) {
    std::vector<int> pos;
    if (pattern.empty()) return pos;
    size_t idx = text.find(pattern, 0);
    while (idx != std::string_view::npos) {
        pos.push_back(static_cast<int>(idx));
        idx = text.find(pattern, idx + 1);
    }
    return pos;
}

std::string randomSequence(size_t len, const std::string& alphabet, uint32_t seed) {
    std::mt19937 rng(seed);
    std::uniform_int_distribution<size_t> dist(0, alphabet.size() - 1);
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        s.push_back(alphabet[dist(rng)]);
    }
    return s;
}

}

TEST(FMIndexTest, DifferentialSearchAcrossCheckpointBoundaries) {
    // Explicitly test lengths around OCC_SAMPLE_INTERVAL =64
    const std::vector<size_t> lengths = {1, 2, 15, 63, 64, 65, 127, 128, 129, 2000};

    for (size_t len : lengths) {
        const std::string seq = randomSequence(len, "ACGT", static_cast<uint32_t>(len + 42));
        Genome genome(false);
        ASSERT_TRUE(genome.loadFromString(seq, "boundary_test"));
        genome.buildBWT();
        ASSERT_TRUE(genome.isIndexed());

        std::mt19937 rng(static_cast<uint32_t>(len * 7 + 13));
        const int numQueries = (len < 30) ? 20 : 120;
        for (int q = 0; q < numQueries; ++q) {
            const size_t qLen = std::min(len, static_cast<size_t>(1 + (rng() % 18)));
            const size_t start = (len > qLen) ? (rng() % (len - qLen + 1)) : 0;
            const std::string pattern = seq.substr(start, qLen);

            std::vector<int> actual = genome.search(pattern);
            std::sort(actual.begin(), actual.end());
            const std::vector<int> expected = bruteForceFindAll(seq, pattern);

            EXPECT_EQ(actual, expected) << "Mismatch at len=" << len << " pattern=" << pattern;
        }

        // Non-existent long pattern
        EXPECT_TRUE(genome.search("ACGTACGTACGTACGTACGTACGTACGT").empty());
        EXPECT_TRUE(genome.search("").empty());
    }
}

TEST(FMIndexTest, AmbiguousBaseNSortOrderMatchesCountsTable) {
    //ascii 'N'(78) < 'T'(84), while DNA alphabet T=4 < N=5.
    // Suffix sorting use alphabet rank 
    const std::string seq = randomSequence(1500, "ACGTN", 2026);
    Genome genome(false);
    ASSERT_TRUE(genome.loadFromString(seq));
    genome.buildBWT();

    std::mt19937 rng(99);
    for (int q = 0; q < 150; ++q) {
        const size_t qLen = 1 + (rng() % 12);
        const size_t start = rng() % (seq.size() - qLen + 1);
        const std::string pattern = seq.substr(start, qLen);

        std::vector<int> actual = genome.search(pattern);
        std::sort(actual.begin(), actual.end());
        const std::vector<int> expected = bruteForceFindAll(seq, pattern);

        EXPECT_EQ(actual, expected) << "Failed on N-containing sequence for pattern=" << pattern;
    }

    //checks for T-anchored and N-anchored patterns
    for (std::string_view pat : {"T", "N", "TN", "NT", "TT", "NN", "GTN", "NTA"}) {
        std::vector<int> actual = genome.search(pat);
        std::sort(actual.begin(), actual.end());
        EXPECT_EQ(actual, bruteForceFindAll(seq, pat));
    }
}

TEST(FMIndexTest, LowercaseSoftMaskedFastaNormalizationAndHeaderCapture) {
    const auto tmpPath = std::filesystem::temp_directory_path() / "helixforge_test_lowercase.fasta";
    {
        std::ofstream out(tmpPath, std::ios::binary);
        out << ">sample_header_01 synthetic soft-masked\r\n"
            << "acgtACGT  nn\r\n"
            << "ttggccaa\n";
    }

    Genome genome(false);
    ASSERT_TRUE(genome.loadFromFasta(tmpPath.string()));
    std::filesystem::remove(tmpPath);

    EXPECT_EQ(genome.getHeader(), "sample_header_01 synthetic soft-masked");
    EXPECT_EQ(genome.getOriginalSequence(), "ACGTACGTNNTTGGCCAA");

    genome.buildBWT();
    std::vector<int> upperHits = genome.search("ACGT");
    std::vector<int> lowerHits = genome.search("acgt");
    std::sort(upperHits.begin(), upperHits.end());
    std::sort(lowerHits.begin(), lowerHits.end());

    const std::vector<int> expected = {0, 4};
    EXPECT_EQ(upperHits, expected);
    EXPECT_EQ(lowerHits, expected);
}

TEST(FMIndexTest, ProteinModeDifferentialSearch) {
    Genome genome(true);
    ASSERT_TRUE(genome.loadFromFasta("database/protein/sampleC.fasta"));
    EXPECT_FALSE(genome.getHeader().empty());
    genome.buildBWT();

    const std::string_view seq = genome.getOriginalSequence();
    ASSERT_GT(seq.size(), 100u);

    for (size_t pos = 0; pos + 6 < seq.size(); pos += 17) {
        const std::string_view motif = seq.substr(pos, 6);
        std::vector<int> actual = genome.search(motif);
        std::sort(actual.begin(), actual.end());
        EXPECT_EQ(actual, bruteForceFindAll(seq, motif));
    }
}

TEST(FMIndexTest, SampledOccurrenceTableReducesMemory64x) {
    const size_t len = 65536;
    const std::string seq = randomSequence(len, "ACGT", 777);
    Genome genome(false);
    ASSERT_TRUE(genome.loadFromString(seq));
    genome.buildBWT();

    const size_t denseBytes = 6u * (len + 2u) * sizeof(int);
    const size_t sampledBytes = genome.getOccTableBytes();

    // Sampled interval = 64
    EXPECT_LT(sampledBytes * 60u, denseBytes);
    EXPECT_GT(sampledBytes, 0u);
}
