#pragma once
#include "solver_omni.hpp"
#include "json_mini.hpp"
#include <tuple>

// Forward switch_polish::solve_switch_polish_p4 to the v1.4 >4-state implementation in sw_polish.
namespace rnanvil::switch_polish {
inline void solve_switch_polish_p4(const Puzzle& p, const TargetGraph& g, EngineHub& h, double dl,
        std::atomic<bool>& stop, int w, int seed, SolveOutcome& out,
        const std::vector<std::string>& init = {}, bool polish = false) {
    sw_polish::solve_switch_polish_p4(p,g,h,dl,stop,w,seed,out,init,polish);
}
}

namespace rnanvil::seed_pool {
struct Candidate {
    std::string sequence;
    int bp, n_reasons;
    double gap, worst_state_gap;
};
using Shelf = std::vector<Candidate>;
using Seeds = std::vector<std::string>;

struct ClassifiedSeedPool {
    Shelf feasible, infeasible, surrogate, switch_pool;
    std::vector<std::string> finishers;
    EvalResult best_eval;

    void add(const std::string& seq, const EvalResult& er, bool proxy = false) {
        Candidate c{seq, er.bp, int(er.reasons.size()), er.gap,
            er.state_gaps.empty() ? 0 : *std::max_element(er.state_gaps.begin(), er.state_gaps.end())};
        auto insert = [&](Shelf& shelf) {
            auto rank = [&](const Candidate& x) {
                return std::make_tuple(x.bp, &shelf == &infeasible ? x.n_reasons : 0,
                    x.gap, &shelf == &switch_pool ? x.worst_state_gap : 0, x.sequence);
            };
            auto it = std::find_if(shelf.begin(), shelf.end(), [&](auto& x){return x.sequence == seq;});
            if (it == shelf.end()) shelf.push_back(c);
            else if (rank(c) < rank(*it)) *it = c;
            else return;
            std::sort(shelf.begin(), shelf.end(), [&](auto& a, auto& b){return rank(a) < rank(b);});
            if (shelf.size() > 8) shelf.pop_back();
        };
        if (proxy) insert(surrogate);
        else {
            insert(er.reasons.empty() ? feasible : infeasible);
            if (er.state_gaps.size() > 1) insert(switch_pool);
        }
    }

    Seeds seeds() const {
        Seeds result;
        for (size_t i = 0; i < 8; ++i)
            for (auto shelf : {&switch_pool, &feasible, &infeasible, &surrogate})
                if (i < shelf->size() && result.size() < 12) {
                    const auto& seq = (*shelf)[i].sequence;
                    if (std::find(result.begin(), result.end(), seq) == result.end()) result.push_back(seq);
                }
        return result;
    }
};

inline std::string pool_to_json(const ClassifiedSeedPool& pool) {
    std::ostringstream os;
    os << "{";
    auto write = [&](const char* key, const Shelf& shelf) {
        os << jstr(key) << ":[";
        for (const auto& x : shelf) {
            if (&x != &shelf.front()) os << ",";
            os << "{\"sequence\":" << jstr(x.sequence) << ",\"bp\":" << x.bp
               << ",\"gap\":" << x.gap << ",\"n_reasons\":" << x.n_reasons
               << ",\"worst_state_gap\":" << x.worst_state_gap << "}";
        }
        os << "]";
    };
    write("feasible",pool.feasible);
    os << ","; write("infeasible",pool.infeasible);
    os << ","; write("surrogate",pool.surrogate);
    os << ","; write("switch",pool.switch_pool);
    return os.str() + "}";
}

// Scores from other workers are never trusted for a verdict.
inline Seeds pool_from_json_seeds(const Json& pool) {
    Seeds result;
    for (size_t i = 0; i < 8; ++i)
        for (auto key : {"switch","feasible","infeasible","surrogate"}) {
            const auto& a = pool.get(key).arr;
            if (i >= a.size() || result.size() >= 12) continue;
            auto s = a[i].get_str("sequence");
            if (!s.empty() && std::find(result.begin(), result.end(), s) == result.end()) result.push_back(s);
        }
    return result;
}

inline Seeds pool_from_json_seeds(const std::string& json) {
    return pool_from_json_seeds(parse_json(json));
}

inline void consider(const Puzzle& pz, EngineHub& hub, ClassifiedSeedPool& pool,
                     const std::string& seq, const std::string& stage, SolveOutcome& best, double deadline) {
    if (int(seq.size()) != pz.n || seq.find_first_not_of("ACGU") != std::string::npos) return;
    auto er = hub.evaluate(pz,seq,false);
    ++best.evals;
    pool.add(seq,er);
    if (best.seq.empty() || std::make_tuple(!er.solved,er.bp,er.gap,seq) <
                            std::make_tuple(!best.solved,best.bp,best.gap,best.seq)) {
        pool.best_eval = er;
        best.seq = seq;
        best.stage = stage;
        best.bp = er.bp;
        best.gap = er.gap;
        best.solved = er.solved;
        best.reasons = er.reasons;
    }
    if (pz.folder == "LinearFoldE" && hub.ef.loaded && now_sec() < deadline) {
        Puzzle proxy = pz;
        proxy.folder = "EternaFold";
        pool.add(seq,hub.evaluate(proxy,seq,false),true);
        ++best.evals;
    }
}

inline void run_ordered_finishers(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
        ClassifiedSeedPool& pool, double deadline, std::atomic<bool>& stop_flag, int seed, SolveOutcome& best) {
    using Solver = decltype(&solve_mfe_worker);
    std::vector<std::pair<const char*,Solver>> chain;
    if (pz.states.size() > 1) {
        chain.emplace_back("switch_polish",sw_polish::solve_switch_polish_p4);
    } else if (pz.folder == "LinearFoldE") {
        chain.emplace_back("lfe_repair_beam",solve_lfe_repair_beam_adapter);
    } else if (pz.folder == "Vienna" || pz.folder == "Vienna2" || pz.folder == "EternaFold") {
        chain.emplace_back("u1",solve_mfe_worker);
        if (pz.folder != "EternaFold")
            chain.emplace_back("lns_rival_cuts",coupled_cp::solve_lns_rival_cuts);
        chain.emplace_back("p99_cegar",cegar_lns::solve_p99_cegar);
        if (pz.folder != "EternaFold") {
            chain.emplace_back("p100b",p100b::solve_p100b);
            chain.emplace_back("solver_f",solver_f::solve_solver_f);
        }
    }
    if (pz.states.size() == 1 && (pz.folder == "EternaFold" || pz.folder == "LinearFoldE"))
        chain.emplace_back("ef_cegar_sat",cegar_lns::solve_ef_cegar_sat);

    for (size_t i = 0; i < chain.size(); ++i) {
        auto init = pool.seeds();
        double now = now_sec();
        if (stop_flag.load() || best.solved || init.empty() || now >= deadline) break;
        // Leave time for certification, even when the last search runs to its limit.
        double end = now + 0.95 * (deadline-now)/(chain.size()-i);
        SolveOutcome trial;
        pool.finishers.push_back(chain[i].first);
        chain[i].second(pz,g,hub,end,stop_flag,0,seed,trial,init,true);
        best.evals += trial.evals;
        if (now_sec() < deadline && (!stop_flag.load() || trial.solved))
            consider(pz,hub,pool,trial.seq,chain[i].first,best,deadline);
    }
}
} // namespace rnanvil::seed_pool
