#pragma once

#include <string_view>

class Genome;

namespace AlignmentWorkflow {

struct ClusterResult {
    bool success = false;
    int start = -1;
    int end = -1;
    int maxDensity = 0;
    int totalHits = 0;
};

ClusterResult findBestCluster(const Genome& targetGenome, std::string_view querySeq, int k);

} 
