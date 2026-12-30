#include "Genome.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>

namespace {

constexpr char INDEX_MAGIC[4] = {'H', 'F', 'I', 'X'};
static_assert(sizeof(int) == 4, "HelixForge .idx format requires 32-bit int");

consteval std::array<uint8_t, 256> makeDnaLut() {
    std::array<uint8_t, 256> lut{};
    lut.fill(5); // Unknown / 'N'
    lut[static_cast<unsigned char>('$')] = 0;
    lut[static_cast<unsigned char>('A')] = 1;
    lut[static_cast<unsigned char>('a')] = 1;
    lut[static_cast<unsigned char>('C')] = 2;
    lut[static_cast<unsigned char>('c')] = 2;
    lut[static_cast<unsigned char>('G')] = 3;
    lut[static_cast<unsigned char>('g')] = 3;
    lut[static_cast<unsigned char>('T')] = 4;
    lut[static_cast<unsigned char>('t')] = 4;
    return lut;
}

consteval std::array<uint8_t, 256> makeProteinLut() {
    std::array<uint8_t, 256> lut{};
    lut.fill(22); // Map unknowns to 'X' (22)
    lut[static_cast<unsigned char>('$')] = 0;
    lut[static_cast<unsigned char>('*')] = 1;

    constexpr char symbols[] = "ABCDEFGHIKLMNPQRSTVWXYZ";
    for (size_t i = 0; i < sizeof(symbols) - 1; ++i) {
        const auto code = static_cast<uint8_t>(i + 2);
        const auto upper = static_cast<unsigned char>(symbols[i]);
        const auto lower = static_cast<unsigned char>(symbols[i] + ('a' - 'A'));
        lut[upper] = code;
        lut[lower] = code;
    }
    return lut;
}

constexpr std::array<uint8_t, 256> DNA_LUT = makeDnaLut();
constexpr std::array<uint8_t, 256> PROTEIN_LUT = makeProteinLut();

constexpr std::array<char, 6> DNA_CANONICAL = {'$', 'A', 'C', 'G', 'T', 'N'};
constexpr std::array<char, 25> PROTEIN_CANONICAL = {
    '$', '*', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
    'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'X', 'Y', 'Z'
};

inline char toUpperAscii(unsigned char uc) {
    return static_cast<char>((uc >= 'a' && uc <= 'z') ? (uc - ('a' - 'A')) : uc);
}

inline bool isSpaceAscii(unsigned char uc) {
    return uc == ' ' || uc == '\t' || uc == '\r' || uc == '\n' || uc == '\v' || uc == '\f';
}

struct Suffix {
    int index;
    int rank[2];
};
static_assert(sizeof(Suffix) == 12, "Suffix struct expected to be 12 bytes");

} 

Genome::Genome(bool proteinMode) : isProtein(proteinMode) {
    alphabetSize = isProtein ? 25 : 6;
}

uint8_t Genome::getBaseIndex(char c) const {
    const auto uc = static_cast<unsigned char>(c);
    return isProtein ? PROTEIN_LUT[uc] : DNA_LUT[uc];
}

bool Genome::loadFromFasta(const std::string& filename) {
    std::ifstream file(filename, std::ios::binary | std::ios::ate);
    if (!file.is_open()) return false;

    const std::streampos fileSize = file.tellg();
    file.seekg(0, std::ios::beg);

    std::string line;
    std::string tempHeader;
    std::string tempSequence;
    if (fileSize > 0) {
        tempSequence.reserve(static_cast<size_t>(fileSize));
    }

    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) continue;

        if (line[0] == '>') {
            if (tempHeader.empty()) {
                tempHeader = line.substr(1);
            }
            continue;
        }

        for (char c : line) {
            const auto uc = static_cast<unsigned char>(c);
            if (!isSpaceAscii(uc)) {
                tempSequence.push_back(toUpperAscii(uc));
            }
        }
    }

    if (tempSequence.empty()) {
        return false;
    }

    header = std::move(tempHeader);
    originalSequence = std::move(tempSequence);
    bwtSequence.clear();
    suffixArray.clear();
    counts.clear();
    occCheckpoints.clear();
    return true;
}

bool Genome::loadFromString(std::string_view sequence, std::string_view hdr) {
    std::string tempSequence;
    tempSequence.reserve(sequence.size());
    for (char c : sequence) {
        const auto uc = static_cast<unsigned char>(c);
        if (!std::isspace(uc)) {
            tempSequence.push_back(static_cast<char>(std::toupper(uc)));
        }
    }

    if (tempSequence.empty()) {
        return false;
    }

    header.assign(hdr);
    originalSequence = std::move(tempSequence);
    bwtSequence.clear();
    suffixArray.clear();
    counts.clear();
    occCheckpoints.clear();
    return true;
}

void Genome::buildBWT() {
    if (originalSequence.empty()) return;

    bwtSequence.clear();
    suffixArray.clear();
    counts.clear();
    occCheckpoints.clear();

    const int origLen = static_cast<int>(originalSequence.size());
    const int n = origLen + 1; 

    {
        std::vector<Suffix> suffixes(static_cast<size_t>(n));
        const uint8_t* lut = isProtein ? PROTEIN_LUT.data() : DNA_LUT.data();

        auto charRank = [&](int idx) -> int {
            if (idx < origLen) {
                return static_cast<int>(lut[static_cast<unsigned char>(originalSequence[idx])]);
            }
            return 0;
        };

        for (int i = 0; i < n; ++i) {
            suffixes[i].index = i;
            suffixes[i].rank[0] = charRank(i);
            suffixes[i].rank[1] = (i + 1 < n) ? charRank(i + 1) : -1;
        }

        auto compareSuffixes = [](const Suffix& a, const Suffix& b) {
            return (a.rank[0] == b.rank[0]) ? (a.rank[1] < b.rank[1]) : (a.rank[0] < b.rank[0]);
        };
        std::sort(suffixes.begin(), suffixes.end(), compareSuffixes);

        std::vector<int> ind(static_cast<size_t>(n));

        for (int64_t k = 4; k < 2LL * n; k *= 2) {
            int rank = 0;
            int prev_rank = suffixes[0].rank[0];
            suffixes[0].rank[0] = rank;
            ind[suffixes[0].index] = 0;

            for (int i = 1; i < n; ++i) {
                if (suffixes[i].rank[0] == prev_rank && suffixes[i].rank[1] == suffixes[i - 1].rank[1]) {
                    prev_rank = suffixes[i].rank[0];
                    suffixes[i].rank[0] = rank;
                } else {
                    prev_rank = suffixes[i].rank[0];
                    suffixes[i].rank[0] = ++rank;
                }
                ind[suffixes[i].index] = i;
            }

            if (rank == n - 1) {
                break;
            }

            const int halfK = static_cast<int>(k / 2);
            for (int i = 0; i < n; ++i) {
                const int nextIndex = suffixes[i].index + halfK;
                suffixes[i].rank[1] = (nextIndex < n) ? suffixes[ind[nextIndex]].rank[0] : -1;
            }

            std::sort(suffixes.begin(), suffixes.end(), compareSuffixes);
        }

        suffixArray.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            suffixArray[i] = suffixes[i].index;
        }

        bwtSequence.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            if (suffixArray[i] == 0) {
                bwtSequence[i] = '$';
            } else {
                bwtSequence[i] = originalSequence[suffixArray[i] - 1];
            }
        }
    }

    generateFMTables();
}

void Genome::generateFMTables() {
    const int n = static_cast<int>(bwtSequence.size());
    const size_t alpha = static_cast<size_t>(alphabetSize);
    const uint8_t* lut = isProtein ? PROTEIN_LUT.data() : DNA_LUT.data();

    //checkpoints every OCC_SAMPLE_INTERVAL(64) positions
    const size_t numCheckpoints = (static_cast<size_t>(n) >> 6) + 1;
    occCheckpoints.assign(numCheckpoints * alpha, 0);

    std::vector<int> running(alpha, 0);
    for (int i = 0; i < n; ++i) {
        if ((i & (OCC_SAMPLE_INTERVAL - 1)) == 0) {
            const size_t base = (static_cast<size_t>(i) >> 6) * alpha;
            for (size_t c = 0; c < alpha; ++c) {
                occCheckpoints[base + c] = running[c];
            }
        }
        running[lut[static_cast<unsigned char>(bwtSequence[i])]]++;
    }
    if ((n & (OCC_SAMPLE_INTERVAL - 1)) == 0) {
        const size_t base = (static_cast<size_t>(n) >> 6) * alpha;
        for (size_t c = 0; c < alpha; ++c) {
            occCheckpoints[base + c] = running[c];
        }
    }

    counts.assign(alpha, 0);
    int runningTotal = 0;
    for (size_t c = 0; c < alpha; ++c) {
        counts[c] = runningTotal;
        runningTotal += running[c];
    }
}

int Genome::occRank(uint8_t c_idx, int pos) const {
    const size_t alpha = static_cast<size_t>(alphabetSize);
    const size_t numCheckpoints = occCheckpoints.size() / alpha;
    const size_t block = static_cast<size_t>(pos) >> 6;
    const int rem = pos & (OCC_SAMPLE_INTERVAL - 1);
    const char* bwt = bwtSequence.data();

    const bool useDirectCompare = isProtein ? (c_idx != 22) : (c_idx != 5);
    const char targetChar = isProtein ? PROTEIN_CANONICAL[c_idx] : DNA_CANONICAL[c_idx];

    // Nearest-checkpoint scan
    if (rem > (OCC_SAMPLE_INTERVAL / 2) && (block + 1) < numCheckpoints) {
        const int nextBoundary = static_cast<int>((block + 1) << 6);
        int rank = occCheckpoints[(block + 1) * alpha + c_idx];
        if (useDirectCompare) {
            for (int i = pos; i < nextBoundary; ++i) {
                rank -= (bwt[i] == targetChar);
            }
        } else {
            const uint8_t* lut = isProtein ? PROTEIN_LUT.data() : DNA_LUT.data();
            for (int i = pos; i < nextBoundary; ++i) {
                rank -= (lut[static_cast<unsigned char>(bwt[i])] == c_idx);
            }
        }
        return rank;
    }

    const int start = static_cast<int>(block << 6);
    int rank = occCheckpoints[block * alpha + c_idx];
    if (useDirectCompare) {
        for (int i = start; i < pos; ++i) {
            rank += (bwt[i] == targetChar);
        }
    } else {
        const uint8_t* lut = isProtein ? PROTEIN_LUT.data() : DNA_LUT.data();
        for (int i = start; i < pos; ++i) {
            rank += (lut[static_cast<unsigned char>(bwt[i])] == c_idx);
        }
    }
    return rank;
}

bool Genome::saveIndex(const std::string& filepath) const {
    if (!isIndexed()) return false;

    std::ofstream out(filepath, std::ios::binary);
    if (!out.is_open()) return false;

    out.write(INDEX_MAGIC, sizeof(INDEX_MAGIC));

    const uint32_t version = INDEX_FORMAT_VERSION;
    out.write(reinterpret_cast<const char*>(&version), sizeof(version));

    const uint8_t proteinFlag = isProtein ? 1 : 0;
    out.write(reinterpret_cast<const char*>(&proteinFlag), sizeof(proteinFlag));

    auto writeString = [&out](const std::string& str) {
        const uint64_t len = str.size();
        out.write(reinterpret_cast<const char*>(&len), sizeof(len));
        if (len > 0) {
            out.write(str.data(), static_cast<std::streamsize>(len));
        }
    };

    auto writeIntVector = [&out](const std::vector<int>& vec) {
        const uint64_t len = vec.size();
        out.write(reinterpret_cast<const char*>(&len), sizeof(len));
        if (len > 0) {
            out.write(reinterpret_cast<const char*>(vec.data()),
                      static_cast<std::streamsize>(len * sizeof(int)));
        }
    };

    writeString(header);
    writeString(originalSequence);
    writeString(bwtSequence);
    writeIntVector(suffixArray);

    out.flush();
    return out.good();
}

bool Genome::loadIndex(const std::string& filepath) {
    std::ifstream in(filepath, std::ios::binary | std::ios::ate);
    if (!in.is_open()) return false;

    const std::streampos endPos = in.tellg();
    if (endPos < static_cast<std::streampos>(sizeof(INDEX_MAGIC) + sizeof(uint32_t) + sizeof(uint8_t))) {
        return false;
    }
    uint64_t remaining = static_cast<uint64_t>(endPos);
    in.seekg(0, std::ios::beg);
    if (!in.good()) return false;

    auto consume = [&remaining](uint64_t bytes) -> bool {
        if (bytes > remaining) return false;
        remaining -= bytes;
        return true;
    };

    char magic[4]{};
    if (!consume(sizeof(magic))) return false;
    in.read(magic, sizeof(magic));
    if (!in.good() || std::memcmp(magic, INDEX_MAGIC, sizeof(INDEX_MAGIC)) != 0) {
        return false;
    }

    uint32_t version = 0;
    if (!consume(sizeof(version))) return false;
    in.read(reinterpret_cast<char*>(&version), sizeof(version));
    if (!in.good() || version != INDEX_FORMAT_VERSION) {
        return false;
    }

    uint8_t proteinFlag = 0;
    if (!consume(sizeof(proteinFlag))) return false;
    in.read(reinterpret_cast<char*>(&proteinFlag), sizeof(proteinFlag));
    if (!in.good() || proteinFlag > 1) {
        return false;
    }

    auto readString = [&](std::string& str) -> bool {
        uint64_t len = 0;
        if (!consume(sizeof(len))) return false;
        in.read(reinterpret_cast<char*>(&len), sizeof(len));
        if (!in.good() || !consume(len)) return false;

        str.resize(static_cast<size_t>(len));
        if (len > 0) {
            in.read(str.data(), static_cast<std::streamsize>(len));
            if (!in.good()) return false;
        }
        return true;
    };

    auto readIntVector = [&](std::vector<int>& vec) -> bool {
        uint64_t len = 0;
        if (!consume(sizeof(len))) return false;
        in.read(reinterpret_cast<char*>(&len), sizeof(len));
        if (!in.good() || len > remaining / sizeof(int)) return false;
        if (!consume(len * sizeof(int))) return false;

        vec.resize(static_cast<size_t>(len));
        if (len > 0) {
            in.read(reinterpret_cast<char*>(vec.data()),
                    static_cast<std::streamsize>(len * sizeof(int)));
            if (!in.good()) return false;
        }
        return true;
    };

    std::string tmpHeader;
    std::string tmpOriginal;
    std::string tmpBwt;
    std::vector<int> tmpSuffixArray;

    if (!readString(tmpHeader) ||
        !readString(tmpOriginal) ||
        !readString(tmpBwt) ||
        !readIntVector(tmpSuffixArray)) {
        return false;
    }

    if (remaining != 0) return false;
    if (tmpOriginal.empty()) return false;
    if (tmpBwt.size() != tmpOriginal.size() + 1) return false;
    if (tmpSuffixArray.size() != tmpBwt.size()) return false;

    const int n = static_cast<int>(tmpBwt.size());
    for (int sa : tmpSuffixArray) {
        if (sa < 0 || sa >= n) return false;
    }

    isProtein = (proteinFlag == 1);
    alphabetSize = isProtein ? 25 : 6;
    header = std::move(tmpHeader);
    originalSequence = std::move(tmpOriginal);
    bwtSequence = std::move(tmpBwt);
    suffixArray = std::move(tmpSuffixArray);

    generateFMTables();
    return true;
}

std::vector<int> Genome::search(std::string_view query) const {
    std::vector<int> matches;
    if (!isIndexed() || query.empty()) return matches;

    int top = 0;
    int bottom = static_cast<int>(bwtSequence.size()) - 1;

    for (size_t idx = query.size(); idx > 0; --idx) {
        const uint8_t c_idx = getBaseIndex(query[idx - 1]);
        if (c_idx >= static_cast<uint8_t>(alphabetSize)) {
            return matches;
        }

        top = counts[c_idx] + occRank(c_idx, top);
        bottom = counts[c_idx] + occRank(c_idx, bottom + 1) - 1;

        if (top > bottom) return matches;
    }

    matches.reserve(static_cast<size_t>(bottom - top + 1));
    for (int i = top; i <= bottom; ++i) {
        matches.push_back(suffixArray[i]);
    }
    return matches;
}

size_t Genome::getIndexMemoryBytes() const {
    return header.size() +
           originalSequence.size() +
           bwtSequence.size() +
           suffixArray.size() * sizeof(int) +
           counts.size() * sizeof(int) +
           occCheckpoints.size() * sizeof(int);
}
