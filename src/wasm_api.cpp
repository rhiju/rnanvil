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

extern "C" void rnanvil_wasm_progress(int evals, int best_bp, double best_gap, double elapsed_s, const char* stage, const char* best_seq) {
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
    oss << "{\"version\":\"rnanvil-wasm-2.1.1-omni-adjoint\",\"ef_adjoint\":"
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

}  // extern "C"
