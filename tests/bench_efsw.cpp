// One puzzle per process. See docs/PORT_EFSW.md for the benchmark protocol.
#include "solver_rescue.hpp"
#include "solver_ef_polish.hpp"
#include "solver_switch_polish.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace rnanvil;

static std::string start_sequence(const Puzzle& p, const TargetGraph& g, EngineHub& hub,
                                  const std::string& path, int seed) {
    std::ifstream file(path);
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream row(line);
        std::string field;
        std::getline(row, field, '\t');
        if (field != p.id) continue;
        // Skip folder, length, source and historical bp. The last field
        // is blank for 15 survivors. Give every method the same opening.
        for (int i = 0; i < 4; ++i) std::getline(row, field, '\t');
        std::string s;
        row >> s;
        if (!s.empty()) return s;
        std::mt19937_64 rng(seed);
        for (int variant = 0; variant < 32; ++variant) {
            s = make_quota_opening(p, g, rng, variant, hub.ef.stack_table);
            if (all_target_pairs_canonical(s, g.pairs_0) && !constraint_violation_count(p, s, g.pt0))
                return s;
        }
        throw std::runtime_error("no feasible opening");
    }
    throw std::runtime_error("missing TSV row or file");
}

int main(int argc, char** argv) {
    if (argc < 5 || argc > 7) {
        std::cerr << "usage: bench_efsw CSV TSV ID seed|fast|sa|switch|Fast|Anneal|Switch [seconds [seed]]\n"
                     "       bench_efsw CSV SEQUENCE ID eval\n";
        return 2;
    }
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    std::string method = argv[4];
    double seconds = argc > 5 ? std::stod(argv[5]) : 15.;
    int seed = argc > 6 ? std::stoi(argv[6]) : 17;
    EngineHub hub;
    hub.init_default();
    for (const auto& p : load_puzzles_csv(argv[1])) {
        if (p.id != argv[3]) continue;
        if (!p.valid || !hub.supports(p)) return 2;
        bool ef = p.folder == "EternaFold", lfe = p.folder == "LinearFoldE";
        bool sw = (p.folder == "Vienna" || p.folder == "Vienna2") &&
                  p.states.size() >= 2 && p.states.size() <= 4;
        if ((method == "fast" || method == "Fast") && !(ef || lfe)) return 2;
        if ((method == "sa" || method == "Anneal") && !ef) return 2;
        if ((method == "switch" || method == "Switch") && !sw) return 2;
        auto g = TargetGraph::build(p);
        std::string s = method == "eval" ? argv[2] : start_sequence(p, g, hub, argv[2], seed);
        if ((int)s.size() != p.n || s.find_first_not_of("ACGU") != std::string::npos) return 2;
        auto initial = hub.evaluate(p, s, true);
        SolveOutcome out;
        std::atomic<bool> stop(false);
        double t = now_sec(), deadline = t + seconds;
        if (method == "eval" || method == "seed") {
            out.seq = s;
            out.solved = initial.solved && initial.bp == 0;
            out.stage = method;
        } else if (method == "fast") {
            ef_polish::solve_ef_fast_polish(p, g, hub, deadline, stop, 0, seed, out, {s}, true);
        } else if (method == "sa") {
            ef_polish::solve_ef_sa_bp1(p, g, hub, deadline, stop, 0, seed, out, {s}, true);
        } else if (method == "switch") {
            sw_polish::solve_switch_polish(p, g, hub, deadline, stop, 0, seed, out, {s}, true);
        } else if (method == "Fast" || method == "Anneal" || method == "Switch") {
            rescue::solve_rescue(p, g, hub, deadline, stop, 0, seed, out, {s}, true,
                method == "Fast" ? rescue::Fast : method == "Anneal" ? rescue::Anneal : rescue::Switch);
        } else return 2;
        double elapsed = now_sec() - t;
        if (out.seq.empty()) {
            std::cerr << p.id << " " << method << " returned no candidate\n";
            return 2;
        }
        auto audit = hub.evaluate(p, out.seq, true);
        bool exact = audit.solved && audit.bp == 0;
        std::cout << p.id << '\t' << method << '\t' << p.n << '\t' << initial.bp << '\t'
                  << audit.bp << '\t' << out.solved << '\t' << exact << '\t'
                  << std::fixed << std::setprecision(4) << elapsed << '\t' << out.evals
                  << '\t' << out.stage << '\t' << out.seq << '\n';
        return out.solved && !exact ? 1 : 0;
    }
    return 2;
}
