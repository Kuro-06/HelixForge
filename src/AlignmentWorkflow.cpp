#include "AlignmentWorkflow.hpp"
#include "Genome.hpp"

#include <algorithm>
#include <vector>

namespace AlignmentWorkflow {

namespace {

struct SeedHit {
    int diag;     // Projected ref start: refPos - queryPos
    int refPos;
    int queryPos;
};

} 

ClusterResult findBestCluster(const Genome& targetGenome, std::string_view querySeq, int k) {
    ClusterResult result;
    if (!targetGenome.isIndexed() || k <= 0 || querySeq.size() < static_cast<size_t>(k)) {
        return result;
    }

    std::vector<SeedHit> allHits;
    const int queryLen = static_cast<int>(querySeq.size());
    const int limit = queryLen - k;
    constexpr size_t MAX_HITS_PER_SEED = 65;

    for (int i = 0; i <= limit; ++i) {
        const std::string_view currentKmer = querySeq.substr(static_cast<size_t>(i), static_cast<size_t>(k));
        std::vector<int> hits = targetGenome.search(currentKmer);

        if (hits.size() > MAX_HITS_PER_SEED) continue;
        for (int refPos : hits) {
            allHits.push_back({refPos - i, refPos, i});
        }
    }

    if (allHits.empty()) return result;

    std::sort(allHits.begin(), allHits.end(), [](const SeedHit& a, const SeedHit& b) {
        return (a.diag == b.diag) ? (a.refPos < b.refPos) : (a.diag < b.diag);
    });
    result.totalHits = static_cast<int>(allHits.size());

    const int maxDiagSpan = std::clamp(queryLen / 2, 50, 1000);

    size_t bestL = 0;
    size_t bestR = 0;
    int maxDensity = 0;
    size_t left = 0;

    for (size_t right = 0; right < allHits.size(); ++right) {
        while (allHits[right].diag - allHits[left].diag > maxDiagSpan) {
            ++left;
        }
        const int density = static_cast<int>(right - left + 1);
        if (density > maxDensity) {
            maxDensity = density;
            bestL = left;
            bestR = right;
        }
    }

    const int refLen = static_cast<int>(targetGenome.getOriginalSequence().size());
    const int projectedStart = std::max(0, allHits[bestL].diag);
    const int projectedEnd = std::min(refLen, allHits[bestR].diag + queryLen);
    if (projectedEnd <= projectedStart) {
        return result;
    }

    result.success = true;
    result.start = projectedStart;
    result.end = projectedEnd;
    result.maxDensity = maxDensity;
    return result;
}

}