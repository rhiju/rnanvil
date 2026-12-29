// Usage: bench_r6_clamp puzzles.csv seeds.tsv zero_based_row [seconds [seed]]
#include "solver_motif_clamp.hpp"
#include "solver_switch_r6.hpp"
#include "json_mini.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace rnanvil;

int main(int argc, char** argv) try {
    if (argc < 4 || argc > 6) {
        std::cerr << "usage: bench_r6_clamp puzzles.csv seeds.tsv row [seconds [seed]]\n";
        return 2;
    }
    auto puzzles = load_puzzles_csv(argv[1]);
    int row = std::stoi(argv[3]);
    const auto& p = puzzles.at(row);
    double seconds = argc > 4 ? std::stod(argv[4]) : 15;
    int seed = argc > 5 ? std::stoi(argv[5]) : 17;
    std::ifstream in(argv[2]);
    std::string line;
    for (int i = 0; i <= row; ++i)
        if (!std::getline(in,line)) throw std::runtime_error("missing seed row");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    std::istringstream fields(line);
    std::string id, folder, length, group, bp, seq;
    for (auto field : {&id,&folder,&length,&group,&bp})
        if (!std::getline(fields,*field,'\t')) throw std::runtime_error("bad seed row");
    std::getline(fields,seq);
    if (id != p.id || folder != p.folder || std::stoi(length) != p.n ||
        (!seq.empty() && int(seq.size()) != p.n)) throw std::runtime_error("CSV/TSV mismatch");
    std::vector<std::string> init;
    if (!seq.empty()) init.push_back(seq);

    EngineHub hub;
    hub.init_default();
    if (!p.valid || !hub.supports(p)) throw std::runtime_error("invalid or unavailable: " + p.err);
    for (const auto& state : p.states)
        if (p.folder == "Vienna2" && state.uses_loop_site() && !hub.v2.site_available)
            throw std::runtime_error("missing Vienna2 site engine");
    SolveOutcome out;
    std::atomic<bool> stop{false};
    double start = now_sec();
    auto g = TargetGraph::build(p);
    auto solve = p.states.size() == 1 ? motif_clamp::solve_motif_clamp : sw_r6::solve_switch_r6;
    solve(p,g,hub,start+seconds,stop,0,seed,out,init,false);
    out.elapsed_s = now_sec()-start;
    if (out.seq.empty()) throw std::runtime_error("no valid candidate for " + id);
    auto ev = hub.evaluate(p,out.seq,true);
    if (ev.bp != out.bp || out.solved != (ev.solved && ev.bp == 0))
        throw std::runtime_error("inconsistent solver verdict for " + id);
    std::cout << "{\"row\":" << row << ",\"puzzle_id\":" << jstr(id)
              << ",\"stratum\":" << jstr(group) << ",\"solved\":" << (out.solved?"true":"false")
              << ",\"bp\":" << out.bp << ",\"gap\":" << out.gap << ",\"evals\":" << out.evals
              << ",\"elapsed_s\":" << out.elapsed_s << ",\"stage\":" << jstr(out.stage)
              << ",\"sequence\":" << jstr(out.seq) << "}\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
