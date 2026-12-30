#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

struct TracebackResult {
    std::string alignedRef;
    std::string alignedQuery;
    int refStartOffset = 0;
    int queryStartOffset = 0;
    int refEndOffset = 0;
    int queryEndOffset = 0;
};

class AlignmentEngine {
private:
    std::string_view seqA;
    std::string_view seqB;
    bool isProtein;

    int match;
    int mismatch;
    int gapOpen;
    int gapExtend;

    double lambda;
    double k_stat;

    // Flat 1D traceback matrix packing 2-bit pred for M, X, Y states
    std::vector<uint8_t> traceMatrix;
    size_t traceCols = 0;

    bool isLocal = true;
    int starti = 0;
    int startj = 0;
    uint8_t startState = 0;
    int lastScore = 0;

    int getBlosumScore(char a, char b) const;
    int substitutionScore(char a, char b) const;

public:
    AlignmentEngine(std::string_view inputSeqA, std::string_view inputSeqB, bool proteinMode = false);

    void setScoringParams(int customMatch, int customMismatch, int customGapOpen, int customGapExtend);

    int Needleman();
    int Waterman();
    TracebackResult TraceBack() const;

    double EValue(int rawScore, size_t effectiveRefLength = 0) const;

    int scoreAlignment(std::string_view alignedRef, std::string_view alignedQuery) const;
};
