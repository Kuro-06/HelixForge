#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "Genome.hpp"

namespace {

std::filesystem::path tempIdxPath(const std::string& name) {
    return std::filesystem::temp_directory_path() / ("helixforge_" + name + ".idx");
}

std::vector<char> readAllBytes(const std::filesystem::path& p) {
    std::ifstream in(p, std::ios::binary | std::ios::ate);
    const auto sz = in.tellg();
    in.seekg(0, std::ios::beg);
    std::vector<char> buf(static_cast<size_t>(sz));
    if (sz > 0) {
        in.read(buf.data(), sz);
    }
    return buf;
}

void writeAllBytes(const std::filesystem::path& p, const std::vector<char>& buf) {
    std::ofstream out(p, std::ios::binary);
    if (!buf.empty()) {
        out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    }
}

}

TEST(SerializationTest, RoundTripDnaAndProteinSnapshots) {
    for (bool protein : {false, true}) {
        const auto path = tempIdxPath(protein ? "roundtrip_prot" : "roundtrip_dna");
        Genome orig(protein);
        const std::string seq = protein
            ? "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP"
            : "AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGA";
        ASSERT_TRUE(orig.loadFromString(seq, "roundtrip_header"));
        orig.buildBWT();
        ASSERT_TRUE(orig.saveIndex(path.string()));

        Genome loaded(!protein);
        ASSERT_TRUE(loaded.loadIndex(path.string()));
        std::filesystem::remove(path);

        EXPECT_EQ(loaded.getIsProtein(), protein);
        EXPECT_EQ(loaded.getHeader(), orig.getHeader());
        EXPECT_EQ(loaded.getOriginalSequence(), orig.getOriginalSequence());
        EXPECT_EQ(loaded.getBWTSequence(), orig.getBWTSequence());
        EXPECT_EQ(loaded.getSuffixArray(), orig.getSuffixArray());
        EXPECT_EQ(loaded.getOccTableBytes(), orig.getOccTableBytes());

        const std::string_view probe = protein ? std::string_view("EPPLSQ") : std::string_view("GCAATA");
        auto a = orig.search(probe);
        auto b = loaded.search(probe);
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        EXPECT_EQ(a, b);
        EXPECT_FALSE(b.empty());
    }
}

TEST(SerializationTest, RejectsMissingEmptyBadMagicBadVersionAndBadFlag) {
    Genome g(false);
    EXPECT_FALSE(g.loadIndex((std::filesystem::temp_directory_path() / "does_not_exist_hf.idx").string()));

    const auto emptyPath = tempIdxPath("empty");
    writeAllBytes(emptyPath, {});
    EXPECT_FALSE(g.loadIndex(emptyPath.string()));
    std::filesystem::remove(emptyPath);

    // valid baseline snapshot and mutate header fields
    const auto basePath = tempIdxPath("valid_base");
    ASSERT_TRUE(g.loadFromString("ACGTACGTACGTACGT", "hdr"));
    g.buildBWT();
    ASSERT_TRUE(g.saveIndex(basePath.string()));
    const std::vector<char> validBytes = readAllBytes(basePath);
    std::filesystem::remove(basePath);

    const auto mutPath = tempIdxPath("mutated");
    // 1)Corrupt
    {
        auto bad = validBytes;
        bad[0] = 'X';
        writeAllBytes(mutPath, bad);
        Genome testG(false);
        EXPECT_FALSE(testG.loadIndex(mutPath.string()));
    }
    // 2) Legacy/wrong version
    {
        auto bad = validBytes;
        uint32_t oldVer = 1;
        std::copy(reinterpret_cast<const char*>(&oldVer),
                  reinterpret_cast<const char*>(&oldVer) + sizeof(oldVer),
                  bad.begin() + 4);
        writeAllBytes(mutPath, bad);
        Genome testG(false);
        EXPECT_FALSE(testG.loadIndex(mutPath.string()));
    }
    // 3)Invalid proteinFlag
    {
        auto bad = validBytes;
        bad[8] = 2;
        writeAllBytes(mutPath, bad);
        Genome testG(false);
        EXPECT_FALSE(testG.loadIndex(mutPath.string()));
    }
    // 4) Trailing garbage byte
    {
        auto bad = validBytes;
        bad.push_back(0x7f);
        writeAllBytes(mutPath, bad);
        Genome testG(false);
        EXPECT_FALSE(testG.loadIndex(mutPath.string()));
    }
    std::filesystem::remove(mutPath);
}

TEST(SerializationTest, RejectsTruncatedFilesAndMaliciousLengthHeaders) {
    const auto basePath = tempIdxPath("trunc_base");
    Genome src(false);
    ASSERT_TRUE(src.loadFromString("AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATT", "hdr"));
    src.buildBWT();
    ASSERT_TRUE(src.saveIndex(basePath.string()));
    const std::vector<char> validBytes = readAllBytes(basePath);
    std::filesystem::remove(basePath);

    const auto testPath = tempIdxPath("trunc_probe");
    // Check truncations
    for (size_t cut = 0; cut < validBytes.size(); cut += 7) {
        std::vector<char> truncated(validBytes.begin(), validBytes.begin() + static_cast<std::ptrdiff_t>(cut));
        writeAllBytes(testPath, truncated);
        Genome g(false);
        EXPECT_FALSE(g.loadIndex(testPath.string())) << "Should reject truncation at byte " << cut;
    }

    {
        auto crafted = validBytes;
        uint64_t hugeLen = 0xFFFFFFFFFFFFFFF0ULL;
        std::copy(reinterpret_cast<const char*>(&hugeLen),
                  reinterpret_cast<const char*>(&hugeLen) + sizeof(hugeLen),
                  crafted.begin() + 9);
        writeAllBytes(testPath, crafted);
        Genome g(false);
        EXPECT_FALSE(g.loadIndex(testPath.string()));
    }
    
    {
        auto crafted = validBytes;
        int badSa = -1;
        std::copy(reinterpret_cast<const char*>(&badSa),
                  reinterpret_cast<const char*>(&badSa) + sizeof(badSa),
                  crafted.end() - static_cast<std::ptrdiff_t>(sizeof(badSa)));
        writeAllBytes(testPath, crafted);
        Genome g(false);
        EXPECT_FALSE(g.loadIndex(testPath.string()));
    }

    std::filesystem::remove(testPath);
}

TEST(SerializationTest, FailedLoadPreservesExistingGenomeState) {
    const auto badPath = tempIdxPath("bad_transactional");
    writeAllBytes(badPath, {'B', 'A', 'D', '!', 0, 0, 0, 0, 0});

    Genome g(false);
    ASSERT_TRUE(g.loadFromString("ACGTACGTACGT", "keep_me"));
    g.buildBWT();

    EXPECT_FALSE(g.loadIndex(badPath.string()));
    std::filesystem::remove(badPath);

    EXPECT_EQ(g.getHeader(), "keep_me");
    EXPECT_EQ(g.getOriginalSequence(), "ACGTACGTACGT");
    EXPECT_EQ(g.search("ACGT").size(), 3u);
}
