// Build with RNANVIL_WASM_LFE and link src/lfe_inproc.cpp (see PORT_LFE_REPAIR.md).
#include "solver_lfe_repair.hpp"
#include <iostream>
#include <stdexcept>

using namespace rnanvil;

// Exhaustively score a small interrupted stack, with and without a fixed
// bulge and a half-locked outer pair. Keep the same triloop rule as the DP.
static void check_layout(EngineHub& hub) {
    namespace repair = lfe_repair::detail;
    for (bool locked : {false, true}) {
        auto p = build_puzzle("1", "", "LinearFoldE", "(.((...)))", "SHAPE,0,GC,1,AU,1,GU,1",
                              locked ? "xxoooooooo" : "oooooooooo", "GUAAAAAAAA", "");
        auto g = TargetGraph::build(p);
        auto quota = u1::ExactQuota::build(p, g);
        std::atomic<bool> stop(false);
        repair::Layout layout{p, g, hub.ef, {now_sec()+2, stop}};
        auto s = layout.seed(1);
        if (s.size()!=10 || quota.total_viol(p,g,s) || (locked && s.substr(0,2)!="GU"))
            throw std::runtime_error("lock or quota violation in DP");
        double best = -1e100;
        for (auto a : repair::pairs) for (auto b : repair::pairs)
            for (auto c : {"GC","CG"}) for (char d : std::string("ACGU")) {
                auto t = s;
                t[0]=a[0]; t[9]=a[1]; t[2]=b[0]; t[8]=b[1];
                t[3]=c[0]; t[7]=c[1]; t[1]=d;
                if (locked && t.substr(0,2)!="GU") continue;
                if (!quota.total_viol(p,g,t)) best = std::max(best,hub.ef.target_score(t,g.pt0));
            }
        if (std::abs(best-hub.ef.target_score(s,g.pt0))>1e-7)
            throw std::runtime_error("DP disagrees with exhaustive scoring");
        std::mt19937_64 rng(42);
        SolveOutcome out;
        repair::Search search{p,g,hub,layout.time,rng,out};
        auto edits = search.moves({s,std::vector<int>(p.n,-1),0,3,0});
        if (edits.empty()) throw std::runtime_error("no defect edits");
        for (auto& t : edits) {
            if (quota.total_viol(p,g,t) || (locked && t.substr(0,2)!="GU"))
                throw std::runtime_error("invalid repair move");
        }
        stop.store(true);
        if (!layout.seed(0).empty()) throw std::runtime_error("stop ignored");
        stop.store(false);
        layout.time.end = now_sec();
        if (!layout.seed(0).empty()) throw std::runtime_error("deadline ignored");
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: bench_lfe_repair puzzles.csv [seconds=5] [both|old|new|sa] [limit=20]\n";
        return 2;
    }
    const double seconds = argc > 2 ? std::stod(argv[2]) : 5;
    const std::string mode = argc > 3 ? argv[3] : "both";
    const int limit = argc > 4 ? std::stoi(argv[4]) : 20;
    EngineHub hub;
    hub.ef.load("engine_src/EternaFoldParams.v1", "");
    if (!hub.ef.loaded) throw std::runtime_error("missing weights");
    check_layout(hub);
    if (std::string(argv[1]) == "--self-test") {
        std::cout << "layout, edits and cancellation OK\n";
        return 0;
    }
    hub.lfe.init("");
    if (!hub.lfe.available) throw std::runtime_error("build with RNANVIL_WASM_LFE for in-process LFE");
    int count = 0, runs = 0;
    std::cout << "id,n,version,solved,bp,evals,seconds,stage\n";
    for (const Puzzle& p : load_puzzles_csv(argv[1])) {
        if (!p.valid || !lfe_repair::supported(p, hub)) continue;
        auto g = TargetGraph::build(p);
        for (std::string version : {"old", "new", "sa"}) {
            if (mode != version && !(mode == "both" && version != "sa")) continue;
            std::atomic<bool> stop(false);
            SolveOutcome out;
            double start = now_sec();
            if (version == "old")
                lfe_omni::solve_lfe_omni(p, g, hub, start + seconds, stop, 0, 42, out);
            else if (version == "new")
                lfe_repair::solve_lfe_repair_beam(p, g, hub, start + seconds, stop, 42, out);
            else
                lfe_repair::solve_lfe_surr_off(p, g, hub, start + seconds, stop, 42, out);
            double elapsed = now_sec() - start;
            if (out.seq.size() != p.structure.size()) throw std::runtime_error("empty result " + p.id);
            const auto check = hub.evaluate(p, out.seq);
            if (check.bp != out.bp || check.solved != out.solved || (out.solved && check.bp))
                throw std::runtime_error("verification failure " + p.id);
            std::cout << p.id << ',' << p.n << ',' << version << ',' << out.solved << ','
                      << out.bp << ',' << out.evals << ',' << elapsed << ',' << out.stage << std::endl;
            ++runs;
        }
        if (++count >= limit) break;
    }
    return runs ? 0 : 1;
}
