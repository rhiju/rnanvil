#include "engine_hub.hpp"
#include "json_mini.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "solver_omni.hpp"
#include "solver_nupack.hpp"
#include "solver_openings.hpp"
#include "solver_tk.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

using namespace rnanvil;

static std::string result_to_json(const Puzzle& pz, const SolveOutcome& out) {
    std::ostringstream oss;
    oss << "{";
    oss << "\"puzzle_id\":" << jstr(pz.id) << ",";
    oss << "\"title\":" << jstr(pz.title) << ",";
    oss << "\"folder\":" << jstr(pz.folder) << ",";
    oss << "\"states\":" << pz.states.size() << ",";
    oss << "\"length\":" << pz.n << ",";
    oss << "\"constraints\":" << jstr(pz.constraints_raw) << ",";
    oss << "\"solved\":" << (out.solved ? "true" : "false") << ",";
    oss << "\"elapsed_s\":" << out.elapsed_s << ",";
    oss << "\"evals\":" << out.evals << ",";
    oss << "\"bp\":" << out.bp << ",";
    oss << "\"gap\":" << out.gap << ",";
    oss << "\"stage\":" << jstr(out.stage) << ",";
    oss << "\"reasons\":[";
    for (size_t i = 0; i < out.reasons.size(); ++i) {
        if (i) oss << ",";
        oss << jstr(out.reasons[i]);
    }
    oss << "],\"sequence\":" << jstr(out.seq) << "}";
    return oss.str();
}

static SolveOutcome solve_one(const Puzzle& pz, EngineHub& hub, double seconds, int threads, int seed,
                              const std::vector<std::string>& init_seqs = {}, bool polish_only = false,
                              int relay_waves = 1) {
    SolveOutcome out;
    double t0 = now_sec();
    if (!pz.valid) {
        out.stage = "invalid_puzzle";
        out.reasons.push_back(pz.err);
        out.elapsed_s = now_sec() - t0;
        return out;
    }
    if (!hub.supports(pz)) {
        out.stage = "unsupported_engine";
        out.reasons.push_back("engine unavailable: " + pz.folder);
        out.elapsed_s = now_sec() - t0;
        return out;
    }
    TargetGraph g = TargetGraph::build(pz);
    double deadline = t0 + seconds;
    int waves = (pz.folder == "NuPACK" || seconds < 8.0) ? 1 : std::max(1, relay_waves);
    std::vector<std::string> cur_seeds = init_seqs;

    for (int wave = 0; wave < waves && !out.solved && now_sec() < deadline - 0.1; ++wave) {
        double rem = deadline - now_sec();
        double wave_dl = (wave + 1 == waves) ? deadline : (now_sec() + rem / (waves - wave));
        int wave_seed = seed + wave * std::max(1, threads);
        std::atomic<bool> stop_flag(false);
        SolveOutcome wout;

        if (pz.folder == "NuPACK") {
            solve_nupack(pz, g, hub, wave_dl, stop_flag, wave_seed, wout,
                         cur_seeds.empty() ? std::string() : cur_seeds[0], polish_only);
        } else {
            int nt = std::max(1, threads);
            if (nt == 1) {
                solve_omni_worker(pz, g, hub, wave_dl, stop_flag, 0, wave_seed, wout, cur_seeds, polish_only);
            } else {
                std::vector<SolveOutcome> outs(nt);
                const std::vector<std::string> empty_seeds;
                #pragma omp parallel for num_threads(nt)
                for (int w = 0; w < nt; ++w) {
                    solve_omni_worker(pz, g, hub, wave_dl, stop_flag, w, wave_seed, outs[w],
                                      (w == 0 || wave > 0 ? cur_seeds : empty_seeds), (w == 0 ? polish_only : false));
                }
                for (int w = 0; w < nt; ++w) {
                    wout.evals += outs[w].evals;
                    if (outs[w].solved && !wout.solved) {
                        int ev = wout.evals;
                        wout = outs[w];
                        wout.evals = ev;
                    } else if (!wout.solved && (wout.seq.empty() || outs[w].bp < wout.bp || (outs[w].bp == wout.bp && outs[w].gap < wout.gap))) {
                        int ev = wout.evals;
                        wout = outs[w];
                        wout.evals = ev;
                    }
                }
            }
        }
        out.evals += wout.evals;
        if (wout.solved || out.seq.empty() ||
            (!wout.seq.empty() && std::tie(wout.bp, wout.gap) < std::tie(out.bp, out.gap))) {
            int ev = out.evals;
            out = wout;
            out.evals = ev;
        }
        if (!out.solved && !out.seq.empty() &&
            std::find(cur_seeds.begin(), cur_seeds.end(), out.seq) == cur_seeds.end()) {
            cur_seeds.insert(cur_seeds.begin(), out.seq);
            if (cur_seeds.size() > 6) cur_seeds.resize(6);
        }
    }
    out.elapsed_s = now_sec() - t0;
    return out;
}

static std::map<std::string, std::vector<std::string>> load_init_tsv(const std::string& path) {
    std::map<std::string, std::vector<std::string>> out;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open init-tsv: " + path);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::string pid, seq;
        if (!std::getline(iss, pid, '\t')) continue;
        if (!std::getline(iss, seq, '\t')) continue;
        if (pid == "puzzle_id" || pid == "id") continue;
        for (char& c : seq) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (c == 'T') c = 'U';
        }
        auto& vec = out[pid];
        if (std::find(vec.begin(), vec.end(), seq) == vec.end()) vec.push_back(std::move(seq));
    }
    return out;
}

static void usage() {
    std::cerr << "Usage: rnanvil --csv FILE [--out FILE] [--seconds S] [--jobs N] [--threads T]\n"
              << "               [--seed K] [--relay W] [--ids ID1,ID2,...] [--eval-only --seq SEQ]\n"
              << "               [--init-seq SEQ] [--init-tsv FILE] [--polish-only]\n";
}

int main(int argc, char** argv) {
    std::string csv_path, out_path, ids_arg, seq_arg, init_seq_arg, init_tsv_arg;
    double seconds = 15.0;
    int jobs = 1, threads = 1, seed = 0, relay_waves = 1;
    bool eval_only = false, polish_only = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { usage(); std::exit(2); }
            return argv[++i];
        };
        if (a == "--csv") csv_path = next();
        else if (a == "--out") out_path = next();
        else if (a == "--seconds") seconds = std::stod(next());
        else if (a == "--jobs") jobs = std::max(1, std::stoi(next()));
        else if (a == "--threads") threads = std::max(1, std::stoi(next()));
        else if (a == "--seed") seed = std::stoi(next());
        else if (a == "--relay") relay_waves = std::max(1, std::stoi(next()));
        else if (a == "--ids") ids_arg = next();
        else if (a == "--seq") seq_arg = next();
        else if (a == "--init-seq") init_seq_arg = next();
        else if (a == "--init-tsv") init_tsv_arg = next();
        else if (a == "--polish-only") polish_only = true;
        else if (a == "--eval-only") eval_only = true;
        else if (a == "--help" || a == "-h") { usage(); return 0; }
        else { std::cerr << "Unknown arg: " << a << "\n"; usage(); return 2; }
    }

    if (csv_path.empty()) { usage(); return 2; }
    if (!init_seq_arg.empty()) {
        for (char& c : init_seq_arg) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            if (c == 'T') c = 'U';
        }
    }
    std::vector<std::string> init_seq_cli;
    if (!init_seq_arg.empty()) {
        std::stringstream iss(init_seq_arg);
        std::string tok;
        while (std::getline(iss, tok, ',')) {
            while (!tok.empty() && std::isspace(static_cast<unsigned char>(tok.front()))) tok.erase(tok.begin());
            while (!tok.empty() && std::isspace(static_cast<unsigned char>(tok.back()))) tok.pop_back();
            if (!tok.empty() && std::find(init_seq_cli.begin(), init_seq_cli.end(), tok) == init_seq_cli.end()) {
                init_seq_cli.push_back(tok);
            }
        }
    }
    std::map<std::string, std::vector<std::string>> init_map;
    if (!init_tsv_arg.empty()) init_map = load_init_tsv(init_tsv_arg);
    auto init_for = [&](const std::string& pid) -> std::vector<std::string> {
        std::vector<std::string> res;
        auto it = init_map.find(pid);
        if (it != init_map.end()) res = it->second;
        for (const auto& s : init_seq_cli) {
            if (std::find(res.begin(), res.end(), s) == res.end()) res.push_back(s);
        }
        return res;
    };
    auto puzzles = load_puzzles_csv(csv_path);
    if (!ids_arg.empty()) {
        std::set<std::string> want;
        std::stringstream ss(ids_arg);
        std::string tok;
        while (std::getline(ss, tok, ',')) if (!tok.empty()) want.insert(tok);
        std::vector<Puzzle> filt;
        for (auto& p : puzzles) if (want.count(p.id)) filt.push_back(std::move(p));
        puzzles = std::move(filt);
    }

    EngineHub hub;
    hub.init_default();

    if (eval_only) {
        if (puzzles.empty()) { std::cerr << "No matching puzzle.\n"; return 1; }
        const auto& pz = puzzles[0];
        if (!pz.valid) {
            std::cout << "{\"puzzle_id\":" << jstr(pz.id) << ",\"solved\":false,\"reasons\":[" << jstr(pz.err) << "]}\n";
            return 1;
        }
        std::string s = seq_arg;
        for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        double t0 = now_sec();
        EvalResult er = hub.evaluate(pz, s, /*use_external_cf=*/true);
        double dt = now_sec() - t0;
        std::ostringstream oss;
        oss << "{\"puzzle_id\":" << jstr(pz.id) << ",\"folder\":" << jstr(pz.folder)
            << ",\"solved\":" << (er.solved ? "true" : "false")
            << ",\"bp\":" << er.bp << ",\"gap\":" << er.gap
            << ",\"elapsed_s\":" << dt
            << ",\"preds\":[";
        for (size_t k = 0; k < er.preds.size(); ++k) { if (k) oss << ","; oss << jstr(er.preds[k]); }
        oss << "],\"e_targets\":[";
        for (size_t k = 0; k < er.e_targets.size(); ++k) { if (k) oss << ","; oss << er.e_targets[k]; }
        oss << "],\"e_preds\":[";
        for (size_t k = 0; k < er.e_preds.size(); ++k) { if (k) oss << ","; oss << er.e_preds[k]; }
        oss << "],\"reasons\":[";
        for (size_t k = 0; k < er.reasons.size(); ++k) { if (k) oss << ","; oss << jstr(er.reasons[k]); }
        oss << "]}";
        std::cout << oss.str() << "\n";
        return er.solved ? 0 : 1;
    }

    if (jobs <= 1 || puzzles.size() <= 1) {
        std::ofstream fout;
        std::ostream* os = &std::cout;
        if (!out_path.empty()) { fout.open(out_path); os = &fout; }
        for (const auto& pz : puzzles) {
            auto res = solve_one(pz, hub, seconds, threads, seed, init_for(pz.id), polish_only, relay_waves);
            (*os) << result_to_json(pz, res) << "\n" << std::flush;
        }
        return 0;
    }

    // Fork-parallel worker pool: 100% lock-free across Vienna1/Vienna2/NuPACK globals!
    std::string tmp_dir = out_path.empty() ? "/tmp/rnanvil_out" : (out_path + ".parts");
    std::string mk = "rm -rf " + tmp_dir + " && mkdir -p " + tmp_dir;
    if (system(mk.c_str()) != 0) { std::cerr << "Failed mkdir " << tmp_dir << "\n"; return 1; }

    size_t idx = 0;
    size_t active = 0;
    std::map<pid_t, size_t> pid_to_idx;
    while (idx < puzzles.size() || active > 0) {
        while (idx < puzzles.size() && static_cast<int>(active) < jobs) {
            size_t cur_i = idx++;
            pid_t pid = fork();
            if (pid == 0) {
                hub.reset_after_fork();
                auto res = solve_one(puzzles[cur_i], hub, seconds, threads, seed, init_for(puzzles[cur_i].id), polish_only, relay_waves);
                std::string pfile = tmp_dir + "/" + std::to_string(cur_i) + ".json";
                std::ofstream pf(pfile);
                pf << result_to_json(puzzles[cur_i], res) << "\n";
                pf.close();
                _exit(0);
            } else if (pid > 0) {
                pid_to_idx[pid] = cur_i;
                ++active;
            } else {
                std::cerr << "fork failed at index " << cur_i << "\n";
                return 1;
            }
        }
        if (active > 0) {
            int st = 0;
            pid_t w = waitpid(-1, &st, 0);
            if (w > 0) {
                --active;
                auto it = pid_to_idx.find(w);
                if (it != pid_to_idx.end()) {
                    size_t ci = it->second;
                    pid_to_idx.erase(it);
                    if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) {
                        std::string pfile = tmp_dir + "/" + std::to_string(ci) + ".json";
                        std::ifstream check(pfile);
                        if (!check.good()) {
                            SolveOutcome crash;
                            crash.stage = "crashed";
                            crash.bp = puzzles[ci].n;
                            crash.elapsed_s = seconds;
                            crash.reasons.push_back(WIFSIGNALED(st)
                                ? ("child killed by signal " + std::to_string(WTERMSIG(st)))
                                : ("child exit " + std::to_string(WEXITSTATUS(st))));
                            std::ofstream pf(pfile);
                            pf << result_to_json(puzzles[ci], crash) << "\n";
                        }
                    }
                }
            }
        }
    }

    std::ofstream fout;
    std::ostream* os = &std::cout;
    if (!out_path.empty()) { fout.open(out_path); os = &fout; }
    for (size_t i = 0; i < puzzles.size(); ++i) {
        std::string pfile = tmp_dir + "/" + std::to_string(i) + ".json";
        std::ifstream pf(pfile);
        std::string ln;
        if (std::getline(pf, ln)) (*os) << ln << "\n";
    }
    if (!out_path.empty()) fout.close();
    std::string rm = "rm -rf " + tmp_dir;
    if (system(rm.c_str()) != 0) {}
    return 0;
}
