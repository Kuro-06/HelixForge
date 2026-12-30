#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <string>

#include "AlignmentEngine.hpp"
#include "AlignmentWorkflow.hpp"
#include "Genome.hpp"

namespace {

std::string randomDna(size_t len, uint32_t seed) {
    static constexpr char bases[] = "ACGT";
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> dist(0, 3);
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) s.push_back(bases[dist(rng)]);
    return s;
}

char mutateBase(char c) {
    switch (c) {
        case 'A': return 'C';
        case 'C': return 'G';
        case 'G': return 'T';
        default:  return 'A';
    }
}

}

TEST(WorkflowAndEValueTest, DiagonalClusteringPrevents5PrimeAnd3PrimeClipping) {
    const std::string ref = randomDna(12000, 404);
    Genome genome(false);
    ASSERT_TRUE(genome.loadFromString(ref));
    genome.buildBWT();

    const int trueStart = 5000;
    const int qLen = 400;

    // Case 1: Heavy mutations in first 220 bp, exact match in 3'
    {
        std::string query = ref.substr(trueStart, qLen);
        for (int i = 5; i < 220; i += 10) {
            query[static_cast<size_t>(i)] = mutateBase(query[static_cast<size_t>(i)]);
        }

        const auto cluster = AlignmentWorkflow::findBestCluster(genome, query, 15);
        ASSERT_TRUE(cluster.success);
        // Diagonal projection recovers the full 5' boundary instead of starting at trueStart + 220
        EXPECT_LE(cluster.start, trueStart + 5);
        EXPECT_GE(cluster.end, trueStart + qLen - 5);
    }

    // Case 2: Exact match in 5', heavy mutations in last 220 bp 3'
    {
        std::string query = ref.substr(trueStart, qLen);
        for (int i = 180; i < qLen; i += 10) {
            query[static_cast<size_t>(i)] = mutateBase(query[static_cast<size_t>(i)]);
        }

        const auto cluster = AlignmentWorkflow::findBestCluster(genome, query, 15);
        ASSERT_TRUE(cluster.success);
        EXPECT_LE(cluster.start, trueStart + 5);
        EXPECT_GE(cluster.end, trueStart + qLen - 5);
    }
}

TEST(WorkflowAndEValueTest, UnindexedGenomeReturnsFailureGracefully) {
    Genome unindexed(false);
    ASSERT_TRUE(unindexed.loadFromString(randomDna(1000, 11)));
    ASSERT_FALSE(unindexed.isIndexed());

    const auto cluster = AlignmentWorkflow::findBestCluster(unindexed, "ACGTACGTACGTACG", 15);
    EXPECT_FALSE(cluster.success);
}

TEST(WorkflowAndEValueTest, EValueScalesWithFullReferenceAndSeparatesDecoys) {
    const std::string refWindow = randomDna(500, 888);
    const std::string decoyQuery = randomDna(500, 999);

    // 5% substitutions + 8-bp deletion
    std::string homologQuery = refWindow;
    homologQuery.erase(240, 8);
    for (size_t i = 10; i < homologQuery.size(); i += 20) {
        homologQuery[i] = mutateBase(homologQuery[i]);
    }

    constexpr size_t ECOLI_LEN = 4641652;

    AlignmentEngine homAlign(refWindow, homologQuery, false);
    const int homScore = homAlign.Waterman();
    const double homEValFull = homAlign.EValue(homScore, ECOLI_LEN);

    AlignmentEngine decoyAlign(refWindow, decoyQuery, false);
    const int decoyScore = decoyAlign.Waterman();
    const double decoyEValWindow = decoyAlign.EValue(decoyScore, refWindow.size());
    const double decoyEValFull = decoyAlign.EValue(decoyScore, ECOLI_LEN);

    const double ratio = decoyEValFull / decoyEValWindow;
    EXPECT_NEAR(ratio, static_cast<double>(ECOLI_LEN) / static_cast<double>(refWindow.size()), 1e-6);

    EXPECT_LT(homEValFull, 1e-100);
    EXPECT_GT(decoyEValFull, 1e-1);
}

TEST(WorkflowAndEValueTest, RepeatSeedFilterDiscardsOverrepresentedKmers) {
    std::string ref;
    for (int i = 0; i < 200; ++i) ref += "ACGTACGTACGTACG";
    const int uniqueStart = static_cast<int>(ref.size());
    const std::string uniqueRegion = randomDna(200, 31415);
    ref += uniqueRegion;

    Genome genome(false);
    ASSERT_TRUE(genome.loadFromString(ref));
    genome.buildBWT();

    //repeat query (all seeds filtered out)
    const auto repCluster = AlignmentWorkflow::findBestCluster(genome, "ACGTACGTACGTACGACGTACGTACGTACG", 15);
    EXPECT_FALSE(repCluster.success);

    // Unique region query
    const auto uniqCluster = AlignmentWorkflow::findBestCluster(genome, uniqueRegion, 15);
    ASSERT_TRUE(uniqCluster.success);
    EXPECT_NEAR(uniqCluster.start, uniqueStart, 5);
}
