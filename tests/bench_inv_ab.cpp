#include "solver_inv_ab.hpp"
#include "json_mini.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace rnanvil;

// Check both the energy decomposition and the top-three bound against
// exhaustive search. Restrict only the number of movable units here.
static bool check_block(const Puzzle& p, const TargetGraph& g, EngineHub& hub) {
    using namespace inv_ab::detail;
    std::atomic<bool> stop(false);
    SolveOutcome out;
    Common x(p,g,hub,now_sec()+30,stop,out,17,false);
    if (!x.valid) return false;
    State a;
    for (int i = 0; i < 16 && a.seq.empty(); ++i) {
        auto s = x.opening(i);
        if (x.repair(s)) x.fold(s,"check",a);
    }
    if (!a.bp || x.done()) return false;
    for (int i = 0; i < 3; ++i) {
        auto s = x.opening(i+3);
        if (!x.repair(s)) continue;
        auto ev = hub.evaluate(p,s,false);
        x.remember(pair_table(ev.preds[0]));
    }
    x.prepare(a);
    x.movable = x.focus(a);
    x.movable.resize(std::min<size_t>(5,x.movable.size()));
    Block b(x,a);
    b.solve();
    if (b.vars.empty() || x.done()) return false;
    std::vector<std::pair<double,Seq>> expected;
    Ids assignments(b.vars.size());
    int size = 1;
    for (auto& t : b.vars) size *= t.size;
    for (int i = 0; i < size; ++i) {
        int code = i, edits = 0;
        b.seq = a.seq;
        for (int k = 0; k < int(b.vars.size()); ++k) {
            auto& t = b.vars[k];
            int z = assignments[k] = code%t.size;
            code /= t.size;
            t.put(b.seq,t.words[z]);
            edits += z != 0;
        }
        auto v = b.values();
        Block::Values sum{};
        for (auto& f : b.tables) {
            int row = 0;
            for (int k : f.vars) row = row*b.vars[k].size+assignments[k];
            for (int j = 0; j <= b.cuts; ++j) sum[j] += f.low.back()[row][j];
        }
        for (int j = 0; j <= b.cuts; ++j) if (std::abs(v[j]-sum[j]) > 1e-6) {
            std::cerr << "Factor mismatch " << j << " " << v[j] << " " << sum[j] << "\n";
            return false;
        }
        if (!edits || !x.legal(b.seq)) continue;
        double worst = -.25;
        for (int j = 1; j <= b.cuts; ++j) worst = std::max(worst,v[j]);
        if (worst <= b.threshold+1e-7) expected.emplace_back(10000*worst+.30*edits+v[0],b.seq);
    }
    std::sort(expected.begin(),expected.end());
    if (b.best.size() != std::min<size_t>(3,expected.size())) return false;
    for (size_t i = 0; i < b.best.size(); ++i)
        if (std::abs(expected[i].first-b.best[i].first) > 1e-5 || !x.legal(b.best[i].second)) return false;
    std::cout << p.id << " checked " << size << " assignments, " << expected.size() << " feasible\n";
    return true;
}

static bool selftest(EngineHub& hub) {
    using namespace inv_ab::detail;
    if (!hub.v1.available) return false;
    SparseFold sparse(hub.v1,150);
    std::mt19937 rng(9);
    for (int i = 0; i < 500; ++i) {
        Seq s(30+rng()%120,'A'), pred;
        for (char& c : s) c = "AAACCGG"[rng()%7];
        Ids pt;
        int score = sparse.predict(s,pt);
        double mfe;
        if (!hub.v1.fold(s,pred,mfe) || std::abs(score-100*mfe) > .01 ||
            std::abs(score-100*hub.v1.energy(s,brackets_from_pt(pt))) > .01) return false;
    }
    std::cout << "500 sparse energies and tracebacks matched Vienna 1\n";

    // Both intermediate single edits violate a quota. The outer U is
    // locked, but its partner may switch from A to G in the joint edit.
    Seq start = "UGCAAGUA", exchange = "UACAAGUG";
    auto p = build_puzzle("test","exchange","Vienna","((....))",
                          "SHAPE,0,GC,0,AU,1,GU,1,CONSECUTIVE_A,3","xooooooo",start,"");
    auto g = TargetGraph::build(p);
    if (!check_block(p,g,hub)) return false;
    SolveOutcome out;
    std::atomic<bool> stop(false);
    Pyramid x(p,g,hub,now_sec()+5,stop,out,17,true);
    x.groups();
    State a;
    if (!x.fold(start,"invb_pyr",a) || !a.bp || x.legal("UGAAAAUA") ||
        x.legal("UGCAAGUG") || x.legal("UACAAGUA")) return false;
    x.schedule(a);
    x.champion = -1; // isolate this parent's neighborhood
    while (!x.scans.empty() && !x.done()) x.burst(false);
    if (x.done() || !x.screened.count(exchange)) return false;
    x.redesign = {};
    int product = 1;
    for (int u : x.movable) product *= x.units[u].size;
    x.redesign.push({a,x.movable,0,product});
    x.burst(true);
    if (x.redesign.empty() || x.redesign.top().cursor == 0) return false;
    while (!x.redesign.empty() && !x.done()) x.burst(true);
    if (x.done()) return false;
    size_t expected = 0;
    for (int i = 0; i < product; ++i) {
        Seq s = start;
        int code = i;
        for (int u : x.movable) {
            auto& t = x.units[u];
            t.put(s,t.words[code%t.size]);
            code /= t.size;
        }
        if (s != start && x.legal(s)) {
            ++expected;
            if (!x.screened.count(s)) return false;
        }
    }
    std::cout << expected << " legal coordinated edits covered across resumed bursts\n";
    return expected == x.screened.size();
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "selftest") {
        EngineHub hub;
        hub.init_default();
        return selftest(hub) ? 0 : 1;
    }
    if (argc != 7 || (std::string(argv[1]) != "a" && std::string(argv[1]) != "b" &&
                      std::string(argv[1]) != "check")) {
        std::cerr << "Usage: bench_inv_ab selftest | a|b|check puzzles.csv seeds.tsv|- id seconds seed\n";
        return 2;
    }
    std::vector<std::string> seeds;
    if (std::string(argv[3]) != "-") {
        std::ifstream file(argv[3]);
        if (!file) return 2;
        std::string line;
        while (std::getline(file,line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            std::istringstream row(line);
            std::string id, field;
            if (!std::getline(row,id,'\t') || id != argv[4]) continue;
            for (int i = 0; i < 4; ++i) std::getline(row,field,'\t');
            if (std::getline(row,field,'\t') && !field.empty()) seeds.push_back(field);
        }
    }
    EngineHub hub;
    hub.init_default();
    for (auto& p : load_puzzles_csv(argv[2])) if (p.id == argv[4]) {
        if (!p.valid || !hub.supports(p) || p.states.size() != 1) return 2;
        auto g = TargetGraph::build(p);
        if (std::string(argv[1]) == "check") return check_block(p,g,hub) ? 0 : 1;
        SolveOutcome out;
        std::atomic<bool> stop(false);
        auto solve = argv[1][0] == 'a' ? inv_ab::solve_solver_a_factors : inv_ab::solve_solver_b_pyramid;
        double start = now_sec();
        solve(p,g,hub,start+std::stod(argv[5]),stop,0,std::stoi(argv[6]),out,seeds,false);
        std::cout << "{\"puzzle_id\":" << jstr(p.id) << ",\"folder\":" << jstr(p.folder)
                  << ",\"solved\":" << (out.solved ? "true" : "false")
                  << ",\"elapsed_s\":" << now_sec()-start << ",\"evals\":" << out.evals
                  << ",\"bp\":" << (out.seq.empty() ? -1 : out.bp) << ",\"gap\":" << out.gap
                  << ",\"stage\":" << jstr(out.stage) << ",\"sequence\":" << jstr(out.seq) << "}\n";
        return 0;
    }
    return 2;
}
