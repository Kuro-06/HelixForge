#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

class Genome {
public:
    static constexpr int OCC_SAMPLE_INTERVAL = 64;
    static constexpr uint32_t INDEX_FORMAT_VERSION = 2;

private:
    std::string header;
    std::string originalSequence;
    std::string bwtSequence;
    std::vector<int> suffixArray;

    bool isProtein;
    int alphabetSize;

    // fm tables
    std::vector<int> counts;
    std::vector<int> occCheckpoints;

    uint8_t getBaseIndex(char c) const;
    int occRank(uint8_t c_idx, int pos) const;

    void generateFMTables();

public:
    explicit Genome(bool proteinMode = false);

    bool loadFromFasta(const std::string& filepath);
    bool loadFromString(std::string_view sequence, std::string_view hdr = "");
    void buildBWT();
    bool saveIndex(const std::string& filepath) const;
    bool loadIndex(const std::string& filepath);

    std::vector<int> search(std::string_view query) const;

    std::string_view getHeader() const { return header; }
    std::string_view getOriginalSequence() const { return originalSequence; }
    std::string_view getBWTSequence() const { return bwtSequence; }
    const std::vector<int>& getSuffixArray() const { return suffixArray; }

    bool getIsProtein() const { return isProtein; }
    bool isIndexed() const { return !bwtSequence.empty() && !occCheckpoints.empty(); }

    size_t getOccTableBytes() const { return occCheckpoints.size() * sizeof(int); }
    size_t getIndexMemoryBytes() const;
};
