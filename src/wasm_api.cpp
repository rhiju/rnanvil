// Emscripten WebAssembly API bridge for RNAnvil (single-state, multi-state switches, ThreshKnot PK, LinearFoldE).
#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#include <emscripten/em_js.h>
#endif

#include "engine_hub.hpp"
#include "json_mini.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "solver_omni.hpp"
#include "seed_pool.hpp"
#include "solver_openings.hpp"
#include "solver_tk.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <sstream>
#include <string>
#include <vector>

using namespace rnanvil;

static EngineHub g_hub;
static bool g_initialized = false;
static std::string g_last_json;

static void ensure_init() {
    if (!g_initialized) {
#ifdef __EMSCRIPTEN__
        g_hub.init_wasm();
#else
        g_hub.init_default();
#endif
        g_initialized = true;
    }
}

#ifdef __EMSCRIPTEN__
EM_JS(void, js_rnanvil_progress, (int evals, int best_bp, double best_gap, double elapsed_s, const char* stage, const char* best_seq), {
    if (typeof globalThis.__rnanvilOnProgress === 'function') {
        globalThis.__rnanvilOnProgress(
            evals,
            best_bp,
            best_gap,
            elapsed_s,
            UTF8ToString(stage),
            UTF8ToString(best_seq)
        );
    }
});

// Keep a bounded sample without re-entering the folding engine from a callback.
static seed_pool::Seeds* wave_sample = nullptr;

extern "C" void rnanvil_wasm_progress(int evals, int best_bp, double best_gap, double elapsed_s, const char* stage, const char* best_seq) {
    if (wave_sample && best_seq && *best_seq &&
        std::find(wave_sample->begin(),wave_sample->end(),best_seq) == wave_sample->end()) {
        if (wave_sample->size() == 12) wave_sample->erase(wave_sample->begin());
        wave_sample->emplace_back(best_seq);
    }
    js_rnanvil_progress(evals, best_bp, best_gap, elapsed_s, stage ? stage : "", best_seq ? best_seq : "");
}
#endif

static std::string clean_seq(const char* raw) {
    std::string s;
    if (!raw) return s;
    for (const char* p = raw; *p; ++p) {
        char c = static_cast<char>(std::toupper(static_cast<unsigned char>(*p)));
        if (c == 'T') c = 'U';
        if (c == 'A' || c == 'C' || c == 'G' || c == 'U' || c == 'N') s.push_back(c);
    }
    return s;
}

static Puzzle parse_puzzle_json(const char* json_c) {
    if (!json_c || !json_c[0]) {
        Puzzle bad;
        bad.valid = false;
        bad.err = "empty puzzle json";
        return bad;
    }
    try {
        Json j = parse_json(std::string(json_c));
        std::string id = j.get_str("puzzle_id", j.get_str("id", "custom"));
        std::string title = j.get_str("title", "");
        std::string folder = j.get_str("folder", "Vienna");
        std::string structure = j.get_str("structure", "");
        std::string constraints = j.get_str("constraints", "SHAPE,0");
        std::string locks = j.get_str("locks", "");
        std::string begin_seq = j.get_str("begin_sequence", "");
        std::string states_str;
        const Json& st = j.get("states");
        if (st.is_str()) {
            states_str = st.str;
        } else if (st.is_arr() && !st.arr.empty()) {
            // Re-serialize states array cleanly via raw JSON extraction
            std::string full(json_c);
            size_t kpos = full.find("\"states\"");
            if (kpos != std::string::npos) {
                size_t lb = full.find('[', kpos);
                if (lb != std::string::npos) {
                    int depth = 0;
                    bool in_s = false, esc = false;
                    for (size_t i = lb; i < full.size(); ++i) {
                        char ch = full[i];
                        if (in_s) {
                            if (esc) esc = false;
                            else if (ch == '\\') esc = true;
                            else if (ch == '"') in_s = false;
                        } else {
                            if (ch == '"') in_s = true;
                            else if (ch == '[') ++depth;
                            else if (ch == ']') {
                                --depth;
                                if (depth == 0) {
                                    states_str = full.substr(lb, i - lb + 1);
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        return build_puzzle(id, title, folder, structure, constraints, locks, begin_seq, states_str);
    } catch (const std::exception& e) {
        Puzzle bad;
        bad.valid = false;
        bad.err = std::string("JSON parse error: ") + e.what();
        return bad;
    }
}

static void append_eval_fields(std::ostringstream& oss, const Puzzle& pz, const std::string& seq, const EvalResult& er) {
    int gc = 0, au = 0, gu = 0;
    if (!pz.states.empty() && static_cast<int>(seq.size()) == pz.n) {
        count_pairs(seq, pz.states[0].target_pt, gc, au, gu);
    }
    oss << "\"gc\":" << gc << ",\"au\":" << au << ",\"gu\":" << gu << ",";
    oss << "\"reasons\":[";
    for (size_t i = 0; i < er.reasons.size(); ++i) {
        if (i) oss << ",";
        oss << jstr(er.reasons[i]);
    }
    oss << "],\"preds\":[";
    for (size_t i = 0; i < er.preds.size(); ++i) {
        if (i) oss << ",";
        oss << jstr(er.preds[i]);
    }
    oss << "],\"state_bps\":[";
    for (size_t i = 0; i < er.state_bps.size(); ++i) {
        if (i) oss << ",";
        oss << er.state_bps[i];
    }
    oss << "],\"state_gaps\":[";
    for (size_t i = 0; i < er.state_gaps.size(); ++i) {
        if (i) oss << ",";
        oss << er.state_gaps[i];
    }
    oss << "],\"e_targets\":[";
    for (size_t i = 0; i < er.e_targets.size(); ++i) {
        if (i) oss << ",";
        oss << er.e_targets[i];
    }
    oss << "],\"e_preds\":[";
    for (size_t i = 0; i < er.e_preds.size(); ++i) {
        if (i) oss << ",";
        oss << er.e_preds[i];
    }
    oss << "]";
}

extern "C" {

#ifdef __EMSCRIPTEN__
EMSCRIPTEN_KEEPALIVE
#endif
const char* rnanvil_info_json() {
    ensure_init();
    std::ostringstream oss;
    oss << "{\"version\":\"rnanvil-wasm-2.5.0-v1.4-omni\",\"ef_adjoint\":"
        << (g_hub.ef.loaded ? "true" : "false") << ",\"engines\":[";
    std::vector<std::string> engs;
    if (g_hub.v1.available) engs.push_back("Vienna");
    if (g_hub.v2.available) engs.push_back("Vienna2");
    if (g_hub.ef.loaded) {
        engs.push_back("EternaFold");
        engs.push_back("EternaFoldThreshknot");
    }
    if (g_hub.lfe.available) engs.push_back("LinearFoldE");
    if (g_hub.np.available) engs.push_back("NuPACK");
    for (size_t i = 0; i < engs.size(); ++i) {
        if (i) oss << ",";
        oss << jstr(engs[i]);
    }
    oss << "]}";
    g_last_json = oss.str();
    return g_last_json.c_str();
}

#ifdef __EMSCRIPTEN__
EMSCRIPTEN_KEEPALIVE
#endif
const char* rnanvil_eval_json(const char* puzzle_json, const char* seq_c) {
    ensure_init();
    double t0 = now_sec();
    Puzzle pz = parse_puzzle_json(puzzle_json);
    std::string seq = clean_seq(seq_c);
    std::ostringstream oss;
    if (!pz.valid) {
        oss << "{\"solved\":false,\"bp\":" << 0 << ",\"gap\":0,\"elapsed_s\":" << (now_sec() - t0)
            << ",\"error\":" << jstr(pz.err) << ",\"reasons\":[" << jstr(pz.err) << "]}";
        g_last_json = oss.str();
        return g_last_json.c_str();
    }
    if (!g_hub.supports(pz)) {
        std::string msg = "engine unavailable in this WASM module: " + pz.folder;
        oss << "{\"solved\":false,\"bp\":0,\"gap\":0,\"elapsed_s\":" << (now_sec() - t0)
            << ",\"error\":" << jstr(msg) << ",\"reasons\":[" << jstr(msg) << "]}";
        g_last_json = oss.str();
        return g_last_json.c_str();
    }
    EvalResult er = g_hub.evaluate(pz, seq, false);
    double dt = now_sec() - t0;
    oss << "{\"puzzle_id\":" << jstr(pz.id) << ",\"folder\":" << jstr(pz.folder)
        << ",\"length\":" << pz.n << ",\"states\":" << pz.states.size()
        << ",\"solved\":" << (er.solved ? "true" : "false")
        << ",\"bp\":" << er.bp << ",\"gap\":" << er.gap
        << ",\"elapsed_s\":" << dt << ",\"sequence\":" << jstr(seq) << ",";
    append_eval_fields(oss, pz, seq, er);
    oss << "}";
    g_last_json = oss.str();
    return g_last_json.c_str();
}

#ifdef __EMSCRIPTEN__
EMSCRIPTEN_KEEPALIVE
#endif
const char* rnanvil_solve_json(const char* puzzle_json, double seconds, int seed, const char* init_seq_c) {
    ensure_init();
    double t0 = now_sec();
    Puzzle pz = parse_puzzle_json(puzzle_json);
    std::ostringstream oss;
    if (!pz.valid) {
        oss << "{\"solved\":false,\"bp\":0,\"gap\":0,\"evals\":0,\"elapsed_s\":" << (now_sec() - t0)
            << ",\"stage\":\"invalid_puzzle\",\"reasons\":[" << jstr(pz.err) << "],\"sequence\":\"\"}";
        g_last_json = oss.str();
        return g_last_json.c_str();
    }
    if (!g_hub.supports(pz)) {
        std::string msg = "engine unavailable in this WASM module: " + pz.folder;
        oss << "{\"solved\":false,\"bp\":0,\"gap\":0,\"evals\":0,\"elapsed_s\":" << (now_sec() - t0)
            << ",\"stage\":\"unsupported_engine\",\"reasons\":[" << jstr(msg) << "],\"sequence\":\"\"}";
        g_last_json = oss.str();
        return g_last_json.c_str();
    }

    TargetGraph g = TargetGraph::build(pz);
    double budget = std::max(0.5, std::min(seconds, 600.0));
    double deadline = t0 + budget;
    std::atomic<bool> stop_flag(false);
    std::vector<std::string> init_seqs;
    std::string init_s = clean_seq(init_seq_c);
    if (static_cast<int>(init_s.size()) == pz.n) init_seqs.push_back(init_s);

    SolveOutcome out;
    reset_wasm_progress();
    solve_omni_worker(pz, g, g_hub, deadline, stop_flag, 0, seed, out, init_seqs, false);
    out.elapsed_s = now_sec() - t0;

    EvalResult er;
    if (!out.seq.empty() && static_cast<int>(out.seq.size()) == pz.n) {
        er = g_hub.evaluate(pz, out.seq, false);
        out.solved = er.solved;
        out.bp = er.bp;
        out.gap = er.gap;
        out.reasons = er.reasons;
    }

    oss << "{\"puzzle_id\":" << jstr(pz.id) << ",\"title\":" << jstr(pz.title)
        << ",\"folder\":" << jstr(pz.folder) << ",\"length\":" << pz.n
        << ",\"states\":" << pz.states.size()
        << ",\"solved\":" << (out.solved ? "true" : "false")
        << ",\"bp\":" << out.bp << ",\"gap\":" << out.gap
        << ",\"evals\":" << out.evals << ",\"elapsed_s\":" << out.elapsed_s
        << ",\"stage\":" << jstr(out.stage) << ",\"sequence\":" << jstr(out.seq) << ",";
    append_eval_fields(oss, pz, out.seq, er);
    oss << "}";
    g_last_json = oss.str();
    return g_last_json.c_str();
}

#ifdef __EMSCRIPTEN__
EMSCRIPTEN_KEEPALIVE
#endif
const char* rnanvil_solve_v2_json(const char* puzzle_json, const char* opts_json) {
    ensure_init();
    double start = now_sec();
    Puzzle pz = parse_puzzle_json(puzzle_json);
    Json opts;
    SolveOutcome best;
    seed_pool::ClassifiedSeedPool pool;
    EvalResult er;
    try {
        opts = parse_json(opts_json && *opts_json ? opts_json : "{}");
    } catch (const std::exception&) {
        opts = Json{};
    }
    const bool polish = opts.get("polish_only").b;
    const bool finish = !opts.get("run_finishers").is_bool() || opts.get("run_finishers").b;
    const int waves = std::clamp(opts.get_int("relay_waves",1),1,4);
    const int worker = std::clamp(opts.get_int("worker_id"),0,15);
    const double deadline = start + std::clamp(opts.get_num("seconds",15),0.5,600.0);
    seed_pool::Seeds init;
    auto add = [&](const std::string& raw) {
        if (raw.find_first_not_of("ACGUTacgut \r\n\t") != std::string::npos) return;
        std::string s = clean_seq(raw.c_str());
        if (init.size() < 12 && !s.empty() && int(s.size()) == pz.n &&
            s.find('N') == std::string::npos && std::find(init.begin(),init.end(),s) == init.end())
            init.push_back(s);
    };
    for (const auto& s : opts.get("init_seqs").arr) add(s.str);
    for (const auto& s : seed_pool::pool_from_json_seeds(opts.get("pool"))) add(s);

    if (!pz.valid) {
        best.stage = "invalid_puzzle";
        er.reasons = {pz.err};
    } else if (!g_hub.supports(pz)) {
        best.stage = "unsupported_engine";
        er.reasons = {"engine unavailable: " + pz.folder};
    } else if (!opts.is_obj() || (polish && init.empty())) {
        best.stage = "invalid_options";
        er.reasons = {opts.is_obj() ? "polish_only requires a valid starting sequence" : "invalid options"};
    } else {
        reset_wasm_progress();
        auto g = TargetGraph::build(pz);
        for (const auto& seq : init) {
            if (now_sec() >= deadline) break;
            seed_pool::consider(pz,g_hub,pool,seq,"init",best,deadline);
        }
        for (int wave = 0; wave < waves && !best.solved; ++wave) {
            double now = now_sec();
            if (now >= deadline) break;
            const bool last = wave+1 == waves;
            double end = last ? deadline : now + (deadline-now)/(waves-wave);
            bool chain = last && finish && pz.folder != "EternaFoldThreshknot";
            double search_end = now + (end-now)*(chain ? 0.65 : 0.96);
            seed_pool::Seeds sample;
#ifdef __EMSCRIPTEN__
            wave_sample = &sample;
#endif
            int seed = int(unsigned(opts.get_int("seed")) + wave);
            std::atomic<bool> stop(false);
            SolveOutcome trial;
            if (!polish) {
                solve_omni_worker(pz,g,g_hub,search_end,stop,worker,seed,trial,init,false);
            } else if (pz.states.size() > 1) {
                switch_polish::solve_switch_polish_p4(pz,g,g_hub,search_end,stop,worker,seed,trial,init,true);
            } else if (pz.folder == "LinearFoldE") {
                lfe_omni::solve_lfe_omni(pz,g,g_hub,search_end,stop,worker,seed,trial,init,true);
            } else if (pz.folder == "EternaFoldThreshknot") {
                best.stage = "polish_only_unsupported";
            } else {
                // Multi-seed u1 repair is enabled only on lane zero.
                solve_mfe_worker(pz,g,g_hub,search_end,stop,0,seed,trial,init,true);
            }
#ifdef __EMSCRIPTEN__
            wave_sample = nullptr;
#endif
            best.evals += trial.evals;
            if (now_sec() < deadline || best.seq.empty() || trial.solved)
                seed_pool::consider(pz,g_hub,pool,trial.seq,trial.stage,best,end);
            double sample_end = now + (end-now)*(chain ? 0.72 : 0.99);
            for (auto it = sample.rbegin(); it != sample.rend(); ++it) {
                if (now_sec() >= sample_end || best.solved) break;
                if (*it != trial.seq)
                    seed_pool::consider(pz,g_hub,pool,*it,"relay",best,sample_end);
            }
            if (chain && !best.solved)
                seed_pool::run_ordered_finishers(pz,g,g_hub,pool,end,stop,seed,best);
            init = pool.seeds();
        }
        if (!best.seq.empty()) {
            // Every candidate, including the winner, was certified by consider().
            er = pool.best_eval;
        } else {
            best.stage = "no_candidate";
            er.reasons = {"no candidate returned"};
        }
    }
    std::ostringstream os;
    os << "{\"puzzle_id\":" << jstr(pz.id) << ",\"title\":" << jstr(pz.title)
       << ",\"folder\":" << jstr(pz.folder) << ",\"length\":" << pz.n
       << ",\"states\":" << pz.states.size() << ",\"solved\":" << (er.solved ? "true" : "false")
       << ",\"bp\":" << er.bp << ",\"gap\":" << er.gap << ",\"evals\":" << best.evals
       << ",\"elapsed_s\":" << now_sec()-start << ",\"stage\":" << jstr(best.stage)
       << ",\"sequence\":" << jstr(best.seq) << ",\"pool\":" << seed_pool::pool_to_json(pool)
       << ",\"finishers\":[";
    for (size_t i = 0; i < pool.finishers.size(); ++i)
        os << (i ? "," : "") << jstr(pool.finishers[i]);
    os << "],";
    append_eval_fields(os,pz,best.seq,er);
    g_last_json = os.str()+"}";
    return g_last_json.c_str();
}
}  // extern "C"
