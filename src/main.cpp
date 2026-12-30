#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "AlignmentEngine.hpp"
#include "AlignmentWorkflow.hpp"
#include "Genome.hpp"

// REPL state machine
struct HelixState {
    bool isProtein = false;
    int kSize = 15;
    std::string refName = "None";
    std::string queryName = "None";
    std::unique_ptr<Genome> refGenome = nullptr;
    std::unique_ptr<Genome> queryGenome = nullptr;
};

inline bool fileExists(const std::string& name) {
    std::ifstream f(name.c_str());
    return f.good();
}

std::pair<std::string, std::string> resolvePaths(const std::string& input, bool isProtein) {
    std::string fastaPath;
    std::string idxPath;
    if (input.find('/') != std::string::npos || input.find('\\') != std::string::npos || input.find('~') != std::string::npos) {
        fastaPath = input;
        size_t dotPos = fastaPath.find_last_of('.');
        if (dotPos != std::string::npos) {
            idxPath = fastaPath.substr(0, dotPos) + ".idx";
        } else {
            idxPath = fastaPath + ".idx";
        }
    } else {
        std::string folder = isProtein ? "database/protein/" : "database/dna/";
        fastaPath = folder + input + ".fasta";
        idxPath = folder + input + ".idx";
    }
    return {fastaPath, idxPath};
}

class UIController {
public:
    static void printHeader() {
        std::cout << "\n=========================================================\n";
        std::cout << "      HELIXFORGE INTERACTIVE WORKBENCH v1.1\n";
        std::cout << "=========================================================\n";
        std::cout << "Type 'help' for commands or 'exit' to quit.\n";
    }

    static void printHelp() {
        std::cout << "\n--- HelixForge Commands ---\n";
        std::cout << "  mode <dna|protein>       : Switch scoring and sequence alphabets\n";
        std::cout << "  load ref <name_or_path>  : Load reference (e.g., 'load ref sampleA' or 'load ref ~/seq.fasta')\n";
        std::cout << "  load query <name_or_path>: Load target query\n";
        std::cout << "  set kmer <int>           : Change Seed Size (Default: DNA=15, Prot=4)\n";
        std::cout << "  status                   : View loaded memory status\n";
        std::cout << "  align                    : Execute Smith-Waterman Seed-and-Extend pipeline\n";
        std::cout << "  clear                    : Wipe terminal\n";
        std::cout << "  exit                     : Safely dump memory and quit\n";
    }

    static void printChunkedTraceback(const std::string& ref, const std::string& qry, int refStart, int qryStart) {
        if (ref.empty()) {
            std::cout << "(No local alignment above zero score)\n";
            return;
        }

        int currentRefPos = refStart;
        int currentQryPos = qryStart;

        for (size_t i = 0; i < ref.length(); i += 60) {
            std::string rChunk = ref.substr(i, 60);
            std::string qChunk = qry.substr(i, 60);
            std::string matchLine;
            matchLine.reserve(rChunk.length());

            int rAdv = 0;
            int qAdv = 0;
            for (size_t j = 0; j < rChunk.length(); ++j) {
                matchLine.push_back(rChunk[j] == qChunk[j] ? '|' : ' ');
                if (rChunk[j] != '-') ++rAdv;
                if (qChunk[j] != '-') ++qAdv;
            }

            std::cout << "Ref: [" << currentRefPos << "]\t" << rChunk << "  [" << currentRefPos + std::max(rAdv - 1, 0) << "]\n";
            std::cout << "     \t\t" << matchLine << "\n";
            std::cout << "Qry: [" << currentQryPos << "]\t" << qChunk << "  [" << currentQryPos + std::max(qAdv - 1, 0) << "]\n\n";

            currentRefPos += rAdv;
            currentQryPos += qAdv;
        }
    }

    static void printReport(const HelixState& state,
                            const AlignmentWorkflow::ClusterResult& cluster,
                            int score,
                            double evalue,
                            const TracebackResult& tb,
                            int paddedStart) {
        std::cout << "=========================================================\n";
        std::cout << "[HELIXFORGE] ALIGNMENT REPORT\n";
        std::cout << "=========================================================\n";
        std::cout << "Sequence Mode : " << (state.isProtein ? "Protein (BLOSUM62)" : "DNA (+1/-1)") << "\n";
        std::cout << "Reference     : " << state.refName << " (" << state.refGenome->getOriginalSequence().length() << " bp)\n";
        std::cout << "Query         : " << state.queryName << " (" << state.queryGenome->getOriginalSequence().length() << " bp)\n";
        std::cout << "Algorithm     : Smith-Waterman Gotoh Affine-Gap (Local)\n";
        std::cout << "---------------------------------------------------------\n";
        std::cout << " SEED & EXTEND MAPPING (k=" << state.kSize << ")\n";
        std::cout << "---------------------------------------------------------\n";
        std::cout << "Best Cluster  : [Ref Bounds: " << cluster.start << " - " << cluster.end << "]\n";
        std::cout << "Seed Density  : " << cluster.maxDensity << " collinear seeds (from " << cluster.totalHits << " hits)\n";
        std::cout << "---------------------------------------------------------\n";
        std::cout << " STATISTICAL SIGNIFICANCE\n";
        std::cout << "---------------------------------------------------------\n";
        std::cout << "Raw Score (S) : " << score << "\n";
        std::cout << "E-Value       : " << std::scientific << evalue << std::defaultfloat << "\n";
        std::cout << "---------------------------------------------------------\n";
        std::cout << " ALIGNMENT TRACEBACK\n";
        std::cout << "---------------------------------------------------------\n";

        const int trueRefStart = paddedStart + tb.refStartOffset + 1;
        const int trueQryStart = tb.queryStartOffset + 1;
        printChunkedTraceback(tb.alignedRef, tb.alignedQuery, trueRefStart, trueQryStart);
        std::cout << "=========================================================\n";
    }
};

int main() {
    HelixState state;
    UIController::printHeader();

    std::string input;
    while (true) {
        std::cout << "\nHelixForge [" << (state.isProtein ? "Protein" : "DNA") << "] > ";
        if (!std::getline(std::cin, input)) break;
        if (input.empty()) continue;

        std::vector<std::string> tokens;
        std::string token;
        std::istringstream tokenStream(input);
        while (tokenStream >> token) tokens.push_back(token);
        if (tokens.empty()) continue;

        const std::string& cmd = tokens[0];

        if (cmd == "exit" || cmd == "quit") {
            std::cout << "[SYSTEM] Dumping RAM... Goodbye.\n";
            break;
        } else if (cmd == "clear") {
#if defined(_WIN32)
            std::system("cls");
#else
            std::system("clear");
#endif
            UIController::printHeader();
        } else if (cmd == "help") {
            UIController::printHelp();
        } else if (cmd == "status") {
            std::cout << "\n[SYSTEM MEMORY STATUS]\n";
            std::cout << "Mode  : " << (state.isProtein ? "Protein" : "DNA") << "\n";
            std::cout << "K-mer : " << state.kSize << "\n";
            std::cout << "Ref   : " << state.refName << (state.refGenome ? " [LOCKED IN RAM]" : " [EMPTY]") << "\n";
            std::cout << "Query : " << state.queryName << (state.queryGenome ? " [LOCKED IN RAM]" : " [EMPTY]") << "\n";
        } else if (cmd == "set" && tokens.size() >= 3 && tokens[1] == "kmer") {
            try {
                int newK = std::stoi(tokens[2]);
                if (newK <= 0) {
                    std::cout << "[ERROR] Seed size must be a positive integer.\n";
                    continue;
                }
                state.kSize = newK;
                std::cout << "[SYSTEM] Seed size set to " << state.kSize << ".\n";
            } catch (const std::exception&) {
                std::cout << "[ERROR] Invalid k-mer integer: " << tokens[2] << "\n";
            }
        } else if (cmd == "mode" && tokens.size() >= 2) {
            if (tokens[1] == "protein") {
                state.isProtein = true;
                state.kSize = 4;
            } else if (tokens[1] == "dna") {
                state.isProtein = false;
                state.kSize = 15;
            } else {
                std::cout << "[ERROR] Invalid mode. Use 'dna' or 'protein'.\n";
                continue;
            }
            state.refGenome.reset();
            state.queryGenome.reset();
            state.refName = "None";
            state.queryName = "None";
            std::cout << "[SYSTEM] Engine switched to " << (state.isProtein ? "Protein" : "DNA") << " Mode. Memory cleared.\n";
        } else if (cmd == "load" && tokens.size() >= 3) {
            const std::string& type = tokens[1];
            const std::string& pathInput = tokens[2];
            auto paths = resolvePaths(pathInput, state.isProtein);

            if (type == "ref") {
                state.refGenome = std::make_unique<Genome>(state.isProtein);
                bool loaded = false;

                if (fileExists(paths.second)) {
                    std::cout << "[SYSTEM] Found .idx. Validating and loading snapshot...\n";
                    loaded = state.refGenome->loadIndex(paths.second);
                    if (loaded && state.refGenome->getIsProtein() != state.isProtein) {
                        std::cout << "[WARNING] Snapshot mode mismatch with active mode. Rebuilding from FASTA...\n";
                        loaded = false;
                        state.refGenome = std::make_unique<Genome>(state.isProtein);
                    } else if (!loaded) {
                        std::cout << "[WARNING] Existing .idx is stale or corrupt. Rebuilding from FASTA...\n";
                        state.refGenome = std::make_unique<Genome>(state.isProtein);
                    }
                }

                if (!loaded) {
                    std::cout << "[SYSTEM] Building FM-Index from FASTA...\n";
                    if (!state.refGenome->loadFromFasta(paths.first)) {
                        std::cout << "[ERROR] Failed to load " << paths.first << "\n";
                        state.refGenome.reset();
                        continue;
                    }
                    state.refGenome->buildBWT();
                    if (!state.refGenome->saveIndex(paths.second)) {
                        std::cout << "[WARNING] Built index in RAM, but failed to write " << paths.second << "\n";
                    }
                }

                state.refName = pathInput;
                std::cout << "[SUCCESS] Reference locked in RAM.\n";
            } else if (type == "query") {
                state.queryGenome = std::make_unique<Genome>(state.isProtein);
                if (state.queryGenome->loadFromFasta(paths.first)) {
                    state.queryName = pathInput;
                    std::cout << "[SUCCESS] Query locked in RAM.\n";
                } else {
                    std::cout << "[ERROR] Failed to load Query.\n";
                    state.queryGenome.reset();
                }
            } else {
                std::cout << "[ERROR] Unknown load target. Use 'load ref <path>' or 'load query <path>'.\n";
            }
        } else if (cmd == "align") {
            if (!state.refGenome || !state.queryGenome) {
                std::cout << "[ERROR] Must load both reference and query before aligning.\n";
                continue;
            }

            std::string_view refSeq = state.refGenome->getOriginalSequence();
            std::string_view qrySeq = state.queryGenome->getOriginalSequence();

            if (qrySeq.length() > refSeq.length()) {
                std::cout << "[WARNING] Query sequence is larger than Reference.\n";
                std::cout << "Swap them and build an FM-Index for the longer sequence? (y/n): ";
                std::string ans;
                if (!std::getline(std::cin, ans)) break;
                if (ans == "y" || ans == "Y") {
                    std::swap(state.refGenome, state.queryGenome);
                    std::swap(state.refName, state.queryName);
                    if (!state.refGenome->isIndexed()) {
                        std::cout << "[SYSTEM] Building FM-Index for promoted reference...\n";
                        state.refGenome->buildBWT();
                    }
                    refSeq = state.refGenome->getOriginalSequence();
                    qrySeq = state.queryGenome->getOriginalSequence();
                    std::cout << "[SUCCESS] Sequences swapped and indexed.\n";
                } else {
                    std::cout << "[ABORTED] Alignment cancelled.\n";
                    continue;
                }
            }

            auto cluster = AlignmentWorkflow::findBestCluster(*state.refGenome, qrySeq, state.kSize);
            if (!cluster.success) {
                std::cout << "[RESULT] No viable matches found. Try lowering k-mer size.\n";
                continue;
            }

            const int padding = state.isProtein ? 20 : 50;
            const int paddedStart = std::max(0, cluster.start - padding);
            const int paddedLength = std::min(static_cast<int>(refSeq.length()) - paddedStart,
                                              (cluster.end - cluster.start) + (padding * 2));
            const std::string_view targetWindow = refSeq.substr(static_cast<size_t>(paddedStart),
                                                                static_cast<size_t>(paddedLength));

            AlignmentEngine aligner(targetWindow, qrySeq, state.isProtein);
            const int rawScore = aligner.Waterman();
            const double evalue = aligner.EValue(rawScore, refSeq.length());
            const auto tb = aligner.TraceBack();

            UIController::printReport(state, cluster, rawScore, evalue, tb, paddedStart);
        } else {
            std::cout << "[ERROR] Unknown command. Type 'help'.\n";
        }
    }

    return 0;
}
