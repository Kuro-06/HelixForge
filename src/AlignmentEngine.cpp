#include "AlignmentEngine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace {

constexpr uint8_t STATE_STOP = 0;
constexpr uint8_t STATE_M = 1; // Match / Mismatch
constexpr uint8_t STATE_X = 2; // Gap in seqB (deletion from query, moves Up)
constexpr uint8_t STATE_Y = 3; // Gap in seqA (insertion in query, moves Left)

constexpr int NEG_INF = -500000000;

constexpr uint8_t packTransitions(uint8_t predM, uint8_t predX, uint8_t predY) {
    return static_cast<uint8_t>((predM & 0x03u) |
                                ((predX & 0x03u) << 2u) |
                                ((predY & 0x03u) << 4u));
}

consteval std::array<uint8_t, 256> makeAaLut() {
    std::array<uint8_t, 256> lut{};
    lut.fill(22); // Default unknown -> 'X' (22)
    constexpr char order[] = "ARNDCQEGHILKMFPSTWYVBZX*";
    for (size_t i = 0; i < sizeof(order) - 1; ++i) {
        const auto idx = static_cast<uint8_t>(i);
        const auto ch = static_cast<unsigned char>(order[i]);
        lut[ch] = idx;
        if (order[i] >= 'A' && order[i] <= 'Z') {
            lut[static_cast<unsigned char>(order[i] + ('a' - 'A'))] = idx;
        }
    }
    return lut;
}

constexpr std::array<uint8_t, 256> AA_LUT = makeAaLut();

constexpr int BLOSUM62[24][24] = {
    // A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *
    { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2,-1, 0,-4}, // A
    {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1, 0,-1,-4}, // R
    {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3, 3, 0,-1,-4}, // N
    {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3, 4, 1,-1,-4}, // D
    { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3,-3,-2,-4}, // C
    {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2, 0, 3,-1,-4}, // Q
    {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4}, // E
    { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1,-2,-1,-4}, // G
    {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3, 0, 0,-1,-4}, // H
    {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-3,-3,-1,-4}, // I
    {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-3,-1,-4}, // L
    {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2, 0, 1,-1,-4}, // K
    {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-3,-1,-1,-4}, // M
    {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-3,-3,-1,-4}, // F
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2,-1,-2,-4}, // P
    { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0, 0, 0,-4}, // S
    { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1,-1, 0,-4}, // T
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-3,-2,-4}, // W
    {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-3,-2,-1,-4}, // Y
    { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-3,-2,-1,-4}, // V
    {-2,-1, 3, 4,-3, 0, 1,-1, 0,-3,-4, 0,-3,-3,-2, 0,-1,-4,-3,-3, 4, 1,-1,-4}, // B
    {-1, 0, 0, 1,-3, 3, 4,-2, 0,-3,-3, 1,-1,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4}, // Z
    { 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1,-1,-1,-4}, // X
    {-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1}  // *
};

} 

AlignmentEngine::AlignmentEngine(std::string_view inputSeqA, std::string_view inputSeqB, bool proteinMode)
    : seqA(inputSeqA),
      seqB(inputSeqB),
      isProtein(proteinMode),
      match(1),
      mismatch(-1),
      gapOpen(-10),
      gapExtend(-1) {
    if (isProtein) {
        lambda = 0.252;
        k_stat = 0.035;
    } else {
        lambda = 1.08;
        k_stat = 0.31;
    }
}

int AlignmentEngine::getBlosumScore(char a, char b) const {
    return BLOSUM62[AA_LUT[static_cast<unsigned char>(a)]][AA_LUT[static_cast<unsigned char>(b)]];
}

int AlignmentEngine::substitutionScore(char a, char b) const {
    if (isProtein) {
        return getBlosumScore(a, b);
    }
    return (a == b) ? match : mismatch;
}

void AlignmentEngine::setScoringParams(int customMatch, int customMismatch, int customGapOpen, int customGapExtend) {
    match = customMatch;
    mismatch = customMismatch;
    gapOpen = customGapOpen;
    gapExtend = customGapExtend;
}

int AlignmentEngine::Needleman() {
    isLocal = false;

    const size_t rows = seqA.size() + 1;
    const size_t cols = seqB.size() + 1;
    traceCols = cols;
    traceMatrix.assign(rows * cols, 0);

    std::vector<int> prevM(cols, NEG_INF);
    std::vector<int> prevX(cols, NEG_INF);
    std::vector<int> prevY(cols, NEG_INF);
    std::vector<int> currM(cols, NEG_INF);
    std::vector<int> currX(cols, NEG_INF);
    std::vector<int> currY(cols, NEG_INF);

    prevM[0] = 0;
    for (size_t j = 1; j < cols; ++j) {
        prevY[j] = gapOpen + static_cast<int>(j) * gapExtend;
        const uint8_t predY = (j == 1) ? STATE_M : STATE_Y;
        traceMatrix[j] = packTransitions(STATE_STOP, STATE_STOP, predY);
    }

    for (size_t i = 1; i < rows; ++i) {
        const size_t rowOffset = i * cols;
        currM[0] = NEG_INF;
        currY[0] = NEG_INF;
        currX[0] = gapOpen + static_cast<int>(i) * gapExtend;
        const uint8_t initPredX = (i == 1) ? STATE_M : STATE_X;
        traceMatrix[rowOffset] = packTransitions(STATE_STOP, initPredX, STATE_STOP);

        const char aChar = seqA[i - 1];
        for (size_t j = 1; j < cols; ++j) {
            const int sub = substitutionScore(aChar, seqB[j - 1]);

            int bestM = prevM[j - 1];
            uint8_t predM = STATE_M;
            if (prevX[j - 1] > bestM) {
                bestM = prevX[j - 1];
                predM = STATE_X;
            }
            if (prevY[j - 1] > bestM) {
                bestM = prevY[j - 1];
                predM = STATE_Y;
            }
            currM[j] = bestM + sub;

            int bestX = prevM[j] + gapOpen + gapExtend;
            uint8_t predX = STATE_M;
            const int extX = prevX[j] + gapExtend;
            if (extX > bestX) {
                bestX = extX;
                predX = STATE_X;
            }
            const int switchX = prevY[j] + gapOpen + gapExtend;
            if (switchX > bestX) {
                bestX = switchX;
                predX = STATE_Y;
            }
            currX[j] = bestX;

            int bestY = currM[j - 1] + gapOpen + gapExtend;
            uint8_t predY = STATE_M;
            const int extY = currY[j - 1] + gapExtend;
            if (extY > bestY) {
                bestY = extY;
                predY = STATE_Y;
            }
            const int switchY = currX[j - 1] + gapOpen + gapExtend;
            if (switchY > bestY) {
                bestY = switchY;
                predY = STATE_X;
            }
            currY[j] = bestY;

            traceMatrix[rowOffset + j] = packTransitions(predM, predX, predY);
        }

        std::swap(prevM, currM);
        std::swap(prevX, currX);
        std::swap(prevY, currY);
    }

    int finalScore = prevM[cols - 1];
    startState = STATE_M;
    if (prevX[cols - 1] > finalScore) {
        finalScore = prevX[cols - 1];
        startState = STATE_X;
    }
    if (prevY[cols - 1] > finalScore) {
        finalScore = prevY[cols - 1];
        startState = STATE_Y;
    }

    starti = static_cast<int>(seqA.size());
    startj = static_cast<int>(seqB.size());
    lastScore = finalScore;
    return finalScore;
}

int AlignmentEngine::Waterman() {
    isLocal = true;

    const size_t rows = seqA.size() + 1;
    const size_t cols = seqB.size() + 1;
    traceCols = cols;
    traceMatrix.assign(rows * cols, 0);

    std::vector<int> rowM(cols, 0);
    std::vector<int> rowX(cols, NEG_INF);
    std::vector<int> rowY(cols, NEG_INF);

    const int openPenalty = gapOpen + gapExtend;
    const int extPenalty = gapExtend;
    const int mScore = match;
    const int mmScore = mismatch;
    const char* aData = seqA.data();
    const char* bData = seqB.data();
    uint8_t* traceData = traceMatrix.data();
    int* mRow = rowM.data();
    int* xRow = rowX.data();
    int* yRow = rowY.data();

    int maxScore = 0;
    int maxi = 0;
    int maxj = 0;

    auto runLoop = [&](auto subFn) {
        for (size_t i = 1; i < rows; ++i) {
            uint8_t* traceRow = traceData + i * cols;
            const char aChar = aData[i - 1];

            int diagM = 0;
            int diagX = NEG_INF;
            int diagY = NEG_INF;
            int leftM = 0;
            int leftX = NEG_INF;
            int leftY = NEG_INF;

            for (size_t j = 1; j < cols; ++j) {
                const int upM = mRow[j];
                const int upX = xRow[j];
                const int upY = yRow[j];

                const int sub = subFn(aChar, bData[j - 1]);

                // M(i, j) = max(0, max(M, X, Y at (i-1, j-1)) + sub)
                int bestPrev = diagM;
                uint8_t predM = (bestPrev == 0) ? STATE_STOP : STATE_M;
                if (diagX > bestPrev) {
                    bestPrev = diagX;
                    predM = STATE_X;
                }
                if (diagY > bestPrev) {
                    bestPrev = diagY;
                    predM = STATE_Y;
                }

                int mVal = bestPrev + sub;
                if (mVal <= 0) {
                    mVal = 0;
                    predM = STATE_STOP;
                }

                // X(i, j): gap in seqB (Up)
                int bestX = upM + openPenalty;
                uint8_t predX = STATE_M;
                const int extX = upX + extPenalty;
                if (extX > bestX) {
                    bestX = extX;
                    predX = STATE_X;
                }
                const int switchX = upY + openPenalty;
                if (switchX > bestX) {
                    bestX = switchX;
                    predX = STATE_Y;
                }

                // Y(i, j): gap in seqA (Left)
                int bestY = leftM + openPenalty;
                uint8_t predY = STATE_M;
                const int extY = leftY + extPenalty;
                if (extY > bestY) {
                    bestY = extY;
                    predY = STATE_Y;
                }
                const int switchY = leftX + openPenalty;
                if (switchY > bestY) {
                    bestY = switchY;
                    predY = STATE_X;
                }

                traceRow[j] = packTransitions(predM, predX, predY);

                diagM = upM;
                diagX = upX;
                diagY = upY;

                mRow[j] = mVal;
                xRow[j] = bestX;
                yRow[j] = bestY;

                leftM = mVal;
                leftX = bestX;
                leftY = bestY;

                if (mVal > maxScore) {
                    maxScore = mVal;
                    maxi = static_cast<int>(i);
                    maxj = static_cast<int>(j);
                }
            }
        }
    };

    if (isProtein) {
        runLoop([](char a, char b) {
            return BLOSUM62[AA_LUT[static_cast<unsigned char>(a)]][AA_LUT[static_cast<unsigned char>(b)]];
        });
    } else {
        runLoop([mScore, mmScore](char a, char b) {
            return (a == b) ? mScore : mmScore;
        });
    }

    starti = maxi;
    startj = maxj;
    startState = (maxScore > 0) ? STATE_M : STATE_STOP;
    lastScore = maxScore;
    return maxScore;
}

TracebackResult AlignmentEngine::TraceBack() const {
    TracebackResult result;
    if (traceMatrix.empty() || (isLocal && lastScore <= 0)) {
        return result;
    }

    int i = isLocal ? starti : static_cast<int>(seqA.size());
    int j = isLocal ? startj : static_cast<int>(seqB.size());
    result.refEndOffset = i;
    result.queryEndOffset = j;

    uint8_t state = startState;
    result.alignedRef.reserve(static_cast<size_t>(std::max(i, j)));
    result.alignedQuery.reserve(static_cast<size_t>(std::max(i, j)));

    while (state != STATE_STOP && (i > 0 || j > 0)) {
        const uint8_t packed = traceMatrix[static_cast<size_t>(i) * traceCols + static_cast<size_t>(j)];

        if (state == STATE_M) {
            result.alignedRef.push_back(seqA[static_cast<size_t>(i - 1)]);
            result.alignedQuery.push_back(seqB[static_cast<size_t>(j - 1)]);
            state = static_cast<uint8_t>(packed & 0x03u);
            --i;
            --j;
        } else if (state == STATE_X) {
            result.alignedRef.push_back(seqA[static_cast<size_t>(i - 1)]);
            result.alignedQuery.push_back('-');
            state = static_cast<uint8_t>((packed >> 2u) & 0x03u);
            --i;
        } else if (state == STATE_Y) {
            result.alignedRef.push_back('-');
            result.alignedQuery.push_back(seqB[static_cast<size_t>(j - 1)]);
            state = static_cast<uint8_t>((packed >> 4u) & 0x03u);
            --j;
        } else {
            break;
        }
    }

    result.refStartOffset = i;
    result.queryStartOffset = j;

    std::reverse(result.alignedRef.begin(), result.alignedRef.end());
    std::reverse(result.alignedQuery.begin(), result.alignedQuery.end());
    return result;
}

double AlignmentEngine::EValue(int rawScore, size_t effectiveRefLength) const {
    const double m = static_cast<double>(effectiveRefLength > 0 ? effectiveRefLength : seqA.size());
    const double n = static_cast<double>(seqB.size());
    // Karlin-Altschul: E = K * m * n * exp(-lambda * S)
    return k_stat * m * n * std::exp(-lambda * static_cast<double>(rawScore));
}

int AlignmentEngine::scoreAlignment(std::string_view alignedRef, std::string_view alignedQuery) const {
    if (alignedRef.size() != alignedQuery.size()) {
        return NEG_INF;
    }

    int total = 0;
    uint8_t gapState = STATE_M;
    for (size_t k = 0; k < alignedRef.size(); ++k) {
        const char r = alignedRef[k];
        const char q = alignedQuery[k];
        if (r != '-' && q != '-') {
            total += substitutionScore(r, q);
            gapState = STATE_M;
        } else if (r != '-' && q == '-') {
            total += (gapState == STATE_X) ? gapExtend : (gapOpen + gapExtend);
            gapState = STATE_X;
        } else if (r == '-' && q != '-') {
            total += (gapState == STATE_Y) ? gapExtend : (gapOpen + gapExtend);
            gapState = STATE_Y;
        }
    }
    return total;
}
