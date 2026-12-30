#include <gtest/gtest.h>

#include <random>
#include <string>

#include "AlignmentEngine.hpp"
#include "Genome.hpp"

namespace {

std::string stripGaps(std::string_view s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        if (c != '-') out.push_back(c);
    }
    return out;
}

std::string randomDna(size_t len, std::mt19937& rng) {
    static constexpr char bases[] = "ACGT";
    std::uniform_int_distribution<int> dist(0, 3);
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) s.push_back(bases[dist(rng)]);
    return s;
}

}

TEST(GotohAlignmentTest, Contiguous8BaseDeletionMatchesExactAffineScore) {
    const std::string flankL = "AGCTTTTCATTCTGACTGCAACGGGCAATA"; // 30 bp
    const std::string del8   = "TGTCTCTG";                       // 8 bp deleted in query
    const std::string flankR = "TGTGGATTAAAAAAAGAGTGTCTGATAGCA"; // 30 bp
    const std::string ref = flankL + del8 + flankR;
    const std::string qry = flankL + flankR;

    AlignmentEngine engine(ref, qry, false);
    const int score = engine.Waterman();
    const TracebackResult tb = engine.TraceBack();

    // Expected: 60 matches (+60) + 1 gap open (-10) + 8 gap extends (-8) = 42
    EXPECT_EQ(score, 42);
    EXPECT_EQ(engine.scoreAlignment(tb.alignedRef, tb.alignedQuery), score);
    EXPECT_NE(tb.alignedQuery.find("--------"), std::string::npos);
    EXPECT_EQ(stripGaps(tb.alignedRef), ref);
    EXPECT_EQ(stripGaps(tb.alignedQuery), qry);
}

TEST(GotohAlignmentTest, ContiguousInsertionMatchesExactAffineScore) {
    const std::string flankL = "GCTAGCATCGATCGATCGTACGATCGA"; // 27 bp
    const std::string ins10  = "CCCCCCCCCC";                  // 10 bp inserted in query
    const std::string flankR = "TACGATCGATCGATGCTAGCTAGCATC"; // 27 bp
    const std::string ref = flankL + flankR;
    const std::string qry = flankL + ins10 + flankR;

    AlignmentEngine engine(ref, qry, false);
    const int score = engine.Waterman();
    const TracebackResult tb = engine.TraceBack();

    // Expected: 54 matches (+54) + (-10 - 10) = 34
    EXPECT_EQ(score, 34);
    EXPECT_EQ(engine.scoreAlignment(tb.alignedRef, tb.alignedQuery), score);
    EXPECT_NE(tb.alignedRef.find("----------"), std::string::npos);
}

TEST(GotohAlignmentTest, ThreeStateTracebackPreventsPrematureGapExit) {
    const std::string ref = "AAACCCGGGTTTAAACCCGGGTTTATATATATATATAAACCCGGGTTTAAACCCGGGTTT";
    const std::string qry = "AAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTT";

    AlignmentEngine localEngine(ref, qry, false);
    const int localScore = localEngine.Waterman();
    const TracebackResult localTb = localEngine.TraceBack();
    EXPECT_EQ(localEngine.scoreAlignment(localTb.alignedRef, localTb.alignedQuery), localScore);

    AlignmentEngine globalEngine(ref, qry, false);
    const int globalScore = globalEngine.Needleman();
    const TracebackResult globalTb = globalEngine.TraceBack();
    EXPECT_EQ(globalEngine.scoreAlignment(globalTb.alignedRef, globalTb.alignedQuery), globalScore);
    EXPECT_EQ(stripGaps(globalTb.alignedRef), ref);
    EXPECT_EQ(stripGaps(globalTb.alignedQuery), qry);
}

TEST(GotohAlignmentTest, RandomizedWatermanTracebackScoreInvariant) {
    std::mt19937 rng(12345);
    for (int trial = 0; trial < 250; ++trial) {
        const size_t refLen = 15 + (rng() % 80);
        const std::string ref = randomDna(refLen, rng);

        // Mutate a copy with substitutions, deletions, and insertions
        std::string qry = ref;
        if (qry.size() > 20 && (trial % 3 == 0)) {
            const size_t delPos = 5 + (rng() % (qry.size() - 15));
            const size_t delLen = 1 + (rng() % 10);
            qry.erase(delPos, delLen);
        }
        if (trial % 4 == 0) {
            const size_t insPos = rng() % (qry.size() + 1);
            qry.insert(insPos, randomDna(1 + (rng() % 8), rng));
        }
        for (char& c : qry) {
            if ((rng() % 10) == 0) {
                static constexpr char bases[] = "ACGT";
                c = bases[rng() % 4];
            }
        }

        AlignmentEngine engine(ref, qry, false);
        //exercise linear-gap and custom affine penalties
        if (trial % 5 == 0) {
            engine.setScoringParams(2, -3, -5, -2);
        } else if (trial % 5 == 1) {
            engine.setScoringParams(1, -1, 0, -4);
        }

        const int score = engine.Waterman();
        const TracebackResult tb = engine.TraceBack();

        EXPECT_EQ(tb.alignedRef.size(), tb.alignedQuery.size());
        EXPECT_EQ(engine.scoreAlignment(tb.alignedRef, tb.alignedQuery), score)
            << "Score/traceback mismatch on Waterman trial " << trial;

        if (score > 0) {
            EXPECT_EQ(stripGaps(tb.alignedRef),
                      ref.substr(static_cast<size_t>(tb.refStartOffset),
                                 static_cast<size_t>(tb.refEndOffset - tb.refStartOffset)));
            EXPECT_EQ(stripGaps(tb.alignedQuery),
                      qry.substr(static_cast<size_t>(tb.queryStartOffset),
                                 static_cast<size_t>(tb.queryEndOffset - tb.queryStartOffset)));
        }
    }
}

TEST(GotohAlignmentTest, RandomizedNeedlemanTracebackScoreInvariant) {
    std::mt19937 rng(54321);
    for (int trial = 0; trial < 150; ++trial) {
        const size_t lenA = rng() % 45;
        const size_t lenB = rng() % 45;
        const std::string seqA = randomDna(lenA, rng);
        const std::string seqB = randomDna(lenB, rng);

        AlignmentEngine engine(seqA, seqB, false);
        if (trial % 3 == 0) {
            engine.setScoringParams(1, -5, -2, -1); // Encourages adjacent gaps / X<->Y transitions
        }

        const int score = engine.Needleman();
        const TracebackResult tb = engine.TraceBack();

        EXPECT_EQ(tb.alignedRef.size(), tb.alignedQuery.size());
        EXPECT_EQ(engine.scoreAlignment(tb.alignedRef, tb.alignedQuery), score)
            << "Score/traceback mismatch on Needleman trial " << trial;
        EXPECT_EQ(stripGaps(tb.alignedRef), seqA);
        EXPECT_EQ(stripGaps(tb.alignedQuery), seqB);
    }
}

TEST(GotohAlignmentTest, ProteinBlosum62HumanVsMouseP53) {
    Genome human(true);
    Genome mouse(true);
    ASSERT_TRUE(human.loadFromFasta("database/protein/sampleC.fasta"));
    ASSERT_TRUE(mouse.loadFromFasta("database/protein/sampleD.fasta"));

    AlignmentEngine engine(human.getOriginalSequence(), mouse.getOriginalSequence(), true);
    const int score = engine.Waterman();
    const TracebackResult tb = engine.TraceBack();

    EXPECT_GT(score, 1400);
    EXPECT_EQ(engine.scoreAlignment(tb.alignedRef, tb.alignedQuery), score);
    EXPECT_LT(engine.EValue(score, human.getOriginalSequence().size()), 1e-100);
}
