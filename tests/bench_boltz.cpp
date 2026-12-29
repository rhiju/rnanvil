// One puzzle and one engine per process. See docs/PORT_BOLTZ.md for the matrix.
#include "solver_rescue.hpp"
#include "solver_boltz_v1.hpp"
#include "solver_boltz_v2.hpp"
#include <cassert>
#include <iomanip>
#include <iostream>
#include <limits>

using namespace rnanvil;

static int self_test(EngineHub& hub) {
    // Force both failure paths, then check scale hints and diagnostics.
    struct RetryProbe {
        int calls = 0;
        double ensemble_energy(const std::string&, const std::string&) { return -2; }
        bool partition(const std::string&, double hint, Ensemble& e) {
            const double factors[] = {1.07, 1.15, 1.25, 1.40};
            assert(calls < 4 && std::abs(1.07*hint + 2*factors[calls]) < 1e-8);
            if (++calls == 1) return false;
            e.energy = std::numeric_limits<double>::quiet_NaN();
            if (calls == 4) {
                e.energy = -3;
                e.pairs.assign(36, 0);
                e.pairs[5] = e.pairs[30] = .7;
                e.pairs[4] = e.pairs[24] = .2;
                e.unpaired = {.1,1,1,1,.8,.3};
            }
            return true;
        }
    } probe;
    auto graph = TargetGraph::build(build_puzzle("test","","Vienna","(....)","SHAPE,0","","",""));
    boltz_detail::State x;
    x.seq = "GAAACC";
    x.pred = "......";
    x.pt = pair_table(x.pred);
    bool ok = boltz_v1::safe_partition(probe,x,graph,"(....)",[]{return false;});
    assert(ok && probe.calls == 4 && x.comp[0] == 4 && x.p_comp[0] == .2);
    assert(std::abs(x.ned - .8/6) < 1e-10 && std::abs(x.lfd - .2) < 1e-10);
    assert(std::abs(x.nll*Ensemble::kT - 1) < 1e-10);

    for (bool one : {true,false}) {
        // Start with the correct fold but two excess GC pairs, a missing
        // AU and GU, one half-lock and a forbidden AAAA run.
        const std::string seq = "GCGCGCAAAAGCGCGC";
        auto p = build_puzzle("test","",one ? "Vienna" : "Vienna2","((((((....))))))",
                              "SHAPE,0,GC,4,AU,1,GU,1,CONSECUTIVE_A,4",
                              "xooooooooooooooo",seq,"");
        auto g = TargetGraph::build(p);
        auto initial = hub.evaluate(p,seq,true);
        assert(initial.bp == 0 && !initial.solved);
        std::atomic<bool> stop(false);
        SolveOutcome out;
        auto solve = one ? boltz_v1::solve_boltz_v1 : boltz_v2::solve_boltz_v2;
        solve(p,g,hub,now_sec()+2.,stop,0,17,out,{seq},true);
        if (!out.solved || !stop || out.bp != 0 || out.seq.empty()) return 1;
        auto ev = hub.evaluate(p,out.seq,true);
        if (!ev.solved || ev.bp != 0) return 1;
        std::cout << p.folder << " certified " << out.stage << " after " << out.evals << " folds\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    bool test = argc == 2 && std::string(argv[1]) == "--self-test";
    if (!test && argc != 7) {
        std::cerr << "usage: bench_boltz CSV ID baseline|port|eval SEQ SECONDS SEED\n";
        return 2;
    }
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    EngineHub hub;
    hub.init_default();
    if (test) return self_test(hub);
    for (const auto& p : load_puzzles_csv(argv[1])) {
        if (p.id != argv[2]) continue;
        const std::string mode = argv[3], seq = argv[4];
        const bool one = p.folder == "Vienna";
        if (!p.valid || (!one && p.folder != "Vienna2") || !hub.supports(p)) return 2;
        if (!seq.empty() && (int(seq.size()) != p.n || seq.find_first_not_of("ACGU") != seq.npos))
            return 2;
        auto g = TargetGraph::build(p);
        std::atomic<bool> stop(false);
        SolveOutcome out;
        std::vector<std::string> seeds;
        if (!seq.empty()) seeds.push_back(seq);
        const int seed = std::stoi(argv[6]);
        const double start = now_sec(), deadline = start + std::stod(argv[5]);
        if (mode == "eval") {
            if (seq.empty()) return 2;
            out.seq = seq;
            out.stage = "eval";
        } else if (mode == "baseline") {
            rescue::solve_rescue(p, g, hub, deadline, stop, 0, seed, out, seeds, false,
                                 one ? rescue::Boltz : rescue::V2);
        } else if (mode == "port") {
            auto solve = one ? boltz_v1::solve_boltz_v1 : boltz_v2::solve_boltz_v2;
            solve(p, g, hub, deadline, stop, 0, seed, out, seeds, false);
        } else return 2;
        const double elapsed = now_sec() - start;
        EvalResult ev;
        if (!out.seq.empty()) ev = hub.evaluate(p, out.seq, true);
        const bool verified = ev.solved && ev.bp == 0;
        std::cout << std::fixed << std::setprecision(6)
                  << p.id << '\t' << out.solved << '\t' << verified << '\t'
                  << (out.seq.empty() ? -1 : ev.bp) << '\t' << ev.gap << '\t'
                  << elapsed << '\t' << out.evals << '\t' << out.stage << '\t' << out.seq << '\n';
        return out.solved && !verified ? 1 : 0;
    }
    return 2;
}
