// Single-process driver. Use separate invocations for parallel puzzles.
#include "solver_hairpin_grow.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

using namespace rnanvil;

int main(int argc, char** argv) try {
    std::string csv, tsv, ids;
    double seconds = 15;
    int seed = 17;
    bool polish = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&]() -> std::string {
            if (++i >= argc) throw std::runtime_error("Missing argument for " + arg);
            return argv[i];
        };
        if (arg == "--csv") csv = next();
        else if (arg == "--init-tsv") tsv = next();
        else if (arg == "--seconds") seconds = std::stod(next());
        else if (arg == "--ids") ids = next();
        else if (arg == "--seed") seed = std::stoi(next());
        else if (arg == "--polish-only") polish = true;
        else if (arg == "--threads" && next() == "1") continue;
        else throw std::runtime_error("Invalid option " + arg);
    }
    if (csv.empty()) throw std::runtime_error("Specify --csv FILE");
    std::map<std::string, std::vector<std::string>> starts;
    if (!tsv.empty()) {
        std::ifstream file(tsv);
        if (!file) throw std::runtime_error("Cannot open " + tsv);
        std::string line;
        while (std::getline(file, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            auto first = line.find('\t'), last = line.rfind('\t');
            if (first == std::string::npos) throw std::runtime_error("Expected TSV");
            // Accept id/sequence or the six-column rescue manifest.
            std::string seq = line.substr(last + 1);
            if (!seq.empty()) starts[line.substr(0, first)].push_back(seq);
        }
    }
    EngineHub hub;
    hub.init_default();
    int rows = 0;
    for (const Puzzle& pz : load_puzzles_csv(csv)) {
        if (!ids.empty() && ("," + ids + ",").find("," + pz.id + ",") == std::string::npos) continue;
        if (!pz.valid || !hub.supports(pz)) throw std::runtime_error("Cannot evaluate " + pz.id);
        auto& init = starts[pz.id];
        for (const auto& s : init)
            if (int(s.size()) != pz.n) throw std::runtime_error("Seed length mismatch for " + pz.id);
        SolveOutcome out;
        std::atomic<bool> stop(false);
        double t = now_sec();
        auto graph = TargetGraph::build(pz);
        hairpin_grow::solve_hairpin_grow(pz, graph, hub, t + seconds, stop, 0, seed, out, init, polish);
        std::cout << "{\"puzzle_id\":" << jstr(pz.id) << ",\"folder\":" << jstr(pz.folder)
                  << ",\"length\":" << pz.n << ",\"starts\":" << init.size()
                  << ",\"solved\":" << (out.solved ? "true" : "false")
                  << ",\"bp\":" << out.bp << ",\"gap\":" << out.gap
                  << ",\"elapsed_s\":" << now_sec() - t << ",\"evals\":" << out.evals
                  << ",\"stage\":" << jstr(out.stage) << ",\"sequence\":" << jstr(out.seq)
                  << "}" << std::endl;
        ++rows;
    }
    return rows ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
