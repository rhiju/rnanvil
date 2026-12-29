#pragma once
// In-process exact Pearlmutter dual-number adjoint EternaFold/EternaFoldThreshknot solver.
// Portable across native OpenMP and Emscripten WebAssembly (no subprocesses, no filesystem).

#include "efadj/repeats.hpp"
#include "efadj/search.hpp"
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace rnanvil {
namespace ef_adjoint_omni {

using ::efadj::Chain;
using ::efadj::Config;
using ::efadj::Continuous;
using ::efadj::Design;
using ::efadj::Engine;
using ::efadj::Eval;
using ::efadj::Hits;
using ::efadj::Matrix;
using ::efadj::Params;
using ::efadj::Problem;
using ::efadj::RNG;
using ::efadj::Ranking;
using ::efadj::Repeats;
using ::efadj::Result;
using ::efadj::Score;
using ::efadj::Trial;
using ::efadj::boundary_loss;
using ::efadj::edge;
using ::efadj::objective;
using ::omp_get_thread_num;
using ::omp_get_wtime;
using ::efadj::pick;
using ::efadj::uniform;

class Solver {
    const rnanvil::Puzzle& pz;
    const Problem& a;
    const Params& P;
    const Config& cfg;
    rnanvil::EngineHub& hub;
    std::atomic<bool>& stop_flag;
    double start, deadline, wall_start;
    std::vector<Eval> workers;
    std::vector<Chain> pop;
    std::vector<Continuous> adam;
    std::vector<std::unique_ptr<Engine>> eng;
    RNG rng;
    long evals = 0, adj = 0, softsteps = 0, iterations = 0;
    int base_evals = 0;
    Design best, guide;
    bool solved = false;
    std::unordered_set<std::string> rejected;

    bool expired() const {
        return stop_flag.load(std::memory_order_relaxed) || omp_get_wtime() >= deadline;
    }

    void report_progress(bool force = false) const {
        if (best.s.empty()) return;
        std::string tag = "ef_adjoint:" + (best.method.empty() ? std::string("search") : best.method);
        rnanvil::emit_wasm_progress(
            base_evals + static_cast<int>(evals), best.bp, best.gap, wall_start, tag.c_str(), best.s, force);
    }

    bool certify(const std::string& s) {
        if (!a.legal(s) || rejected.count(s)) return false;
        Eval verify;
        Score q = verify.score(a, P, s);
        ++evals;
        if (q.bp || rnanvil::constraint_violation_count(a.p, s, q.pred)) return false;
        rnanvil::EvalResult er = hub.evaluate(pz, s, false);
        if (!er.solved) {
            rejected.insert(s);
            return false;
        }
        return true;
    }

    static Design design(const Trial& t) { return {t.score, t.s, t.method}; }

    void evaluate(std::vector<Trial>& trials) {
        int done = 0;
        #pragma omp parallel for num_threads(cfg.threads) schedule(dynamic) reduction(+:done)
        for (int i = 0; i < static_cast<int>(trials.size()); ++i) {
            if (i >= cfg.threads && expired()) continue;
            auto& t = trials[i];
            t.score = workers[omp_get_thread_num()].score(a, P, t.s);
            ++done;
        }
        evals += done;
        for (auto& t : trials) {
            if (t.score.pred.empty()) continue;
            if (!t.score.bp) {
                if (certify(t.s)) {
                    solved = true;
                    best = design(t);
                    stop_flag.store(true, std::memory_order_relaxed);
                    report_progress(true);
                    return;
                }
                if (rejected.count(t.s)) t.score.loss += 1;
            }
            if (value(t.score, 0) < value(guide, 0)) {
                guide = design(t);
            }
            if (t.score.better(best)) {
                best = design(t);
                report_progress(true);
            }
        }
    }

    double value(const Score& q, int k) const {
        double w = a.tk ? (k % 3 == 0 ? 0.04 : k % 3 == 1 ? 0.18 : 0.55) : (k % 2 ? 0.12 : 0.025);
        if (!a.tk) {
            double weight = k % 3 == 0 ? 0.08 : k % 3 == 1 ? 0.55 : 0.016;
            return q.gap + (k % 3 == 2 ? 0.018 : 0.0) * q.bp + weight * q.defect;
        }
        if (k == 0) return q.boundary + 0.006 * q.bp;
        if (k == 3) return q.boundary + 0.02 * q.loss + 0.07 * q.bp;
        if (k % 3 == 2) return 0.20 * q.loss + 0.80 * q.defect + w * q.bp;
        if (k % 3 == 1) return 0.48 * q.loss + 0.52 * q.defect + w * q.bp;
        return q.loss + w * q.bp;
    }

    void combine(Design parent) {
        auto& engine = *eng[0];
        auto& f = workers[0].f;
        f.run(P, parent.s);
        ++evals;
        auto p = f.dense(a.n);
        Matrix g;
        boundary_loss(a, p, &g, 0.003);
        auto mixed = engine.discrete(parent.s, g, true);
        ++adj;
        Ranking ranks(a, parent.s, mixed.dx, &P, &mixed);
        auto moves = ranks.candidates(a, parent.s, 2048);
        std::vector<int> edges;
        for (int i : a.pairs) edges.push_back(i * a.n + a.pt[i]);
        for (auto [i, j, v] : f.hits) {
            if (v > 0.075 && a.pt[i - 1] != j - 1) edges.push_back((i - 1) * a.n + j - 1);
        }
        std::vector<Trial> list;
        std::unordered_set<std::string> seen;
        int limit = std::min(400, std::max(96, 2 * a.n));
        for (auto m : moves) {
            if (m.j >= 0 && static_cast<int>(list.size()) >= limit / 2) continue;
            auto s = parent.s;
            m.apply(a, s);
            if (a.legal(s) && seen.insert(s).second) list.push_back({s, "screen", 0, {}});
            if (static_cast<int>(list.size()) >= limit) break;
        }
        int k = static_cast<int>(list.size());
        if (k < 2 || expired()) return;
        std::vector<Matrix> factors(k);
        auto odds = [](double pv) {
            return std::clamp(pv, 1.e-50, 0.999999999) / (1.0 - std::min(pv, 0.999999999));
        };
        for (int q : edges) p[q] = 1.0 / odds(p[q]);
        int done = 0;
        #pragma omp parallel for num_threads(cfg.threads) schedule(dynamic) reduction(+:done)
        for (int i = 0; i < k; ++i) {
            if (expired()) continue;
            auto& ev = workers[omp_get_thread_num()];
            list[i].score = ev.score(a, P, list[i].s);
            factors[i].reserve(edges.size());
            for (int q : edges) factors[i].push_back(odds(ev.prob[q]));
            ++done;
        }
        evals += done;
        for (auto& t : list) {
            if (t.score.pred.empty()) continue;
            if (t.score.bp == 0) {
                if (certify(t.s)) {
                    best = design(t);
                    solved = true;
                    stop_flag.store(true, std::memory_order_relaxed);
                    report_progress(true);
                    return;
                }
                t.score.loss += 1;
            }
            if (t.score.better(best)) {
                best = design(t);
                report_progress(true);
            }
            if (value(t.score, 0) < value(guide, 0)) guide = design(t);
        }
        if (expired() || done < k) return;
        std::vector<std::vector<std::tuple<double, int, int>>> rows(k);
        #pragma omp parallel num_threads(cfg.threads)
        {
            Matrix pred(static_cast<size_t>(a.n) * a.n);
            #pragma omp for schedule(dynamic)
            for (int i = 0; i < k; ++i) {
                for (int j = i + 1; j < k; ++j) {
                    bool conflict = false;
                    for (int b = 0; b < a.n; ++b) {
                        if (list[i].s[b] != parent.s[b] && list[j].s[b] != parent.s[b]) {
                            conflict = true;
                            break;
                        }
                    }
                    if (conflict) continue;
                    for (size_t z = 0; z < edges.size(); ++z) {
                        int q = edges[z];
                        double o = factors[i][z] * factors[j][z] * p[q];
                        pred[q] = o / (1.0 + o);
                    }
                    double d = 0;
                    for (int h : a.pairs) {
                        double v = pred[h * a.n + a.pt[h]];
                        if (v < 0.153) d += std::log(0.153 / (v + 1e-130));
                    }
                    for (size_t z = a.pairs.size(); z < edges.size(); ++z) {
                        int q = edges[z], b = q / a.n, c = q % a.n;
                        if (pred[q] < 0.147) continue;
                        double cutoff = 0.147;
                        for (int h : {b, c}) {
                            if (a.pt[h] >= 0) {
                                cutoff = std::max(cutoff, pred[edge(h, a.pt[h], a.n)] - 0.003);
                            }
                        }
                        if (a.pt[b] < 0 && a.pt[c] < 0) {
                            double l = (b && c + 1 < a.n) ? pred[q - a.n + 1] : 0.0;
                            double r = (c - b >= 6) ? pred[q + a.n - 1] : 0.0;
                            if (std::max(l, r) < 0.147) continue;
                        }
                        d += 4.0 * std::max(0.0, pred[q] - cutoff);
                    }
                    rows[i].emplace_back(d, i, j);
                }
            }
        }
        std::vector<std::tuple<double, int, int>> top;
        for (auto& row : rows) top.insert(top.end(), row.begin(), row.end());
        std::sort(top.begin(), top.end());
        std::vector<Trial> pairs;
        for (auto [loss, i, j] : top) {
            (void)loss;
            auto s = list[i].s;
            for (int b = 0; b < a.n; ++b) {
                if (list[j].s[b] != parent.s[b]) s[b] = list[j].s[b];
            }
            if (a.legal(s) && seen.insert(s).second) pairs.push_back({std::move(s), "joint", 0, {}});
            if (static_cast<int>(pairs.size()) >= limit / 2) break;
        }
        if (!expired()) evaluate(pairs);
        if (value(guide, 0) < value(pop[0].cur, 0)) pop[0].reset(guide);
    }

    std::vector<Design> pool;
    void archive(const std::vector<Trial>& trials, const Repeats& rep) {
        double limit = pool.size() < 48 ? 1e100 : pool.back().boundary + 0.004 * pool.back().bp;
        for (auto& t : trials) {
            if (!t.score.pred.empty() && t.score.boundary + 0.004 * t.score.bp < limit) {
                pool.push_back(design(t));
            }
        }
        auto cost = [](const Design& x) { return x.boundary + 0.004 * x.bp; };
        std::sort(pool.begin(), pool.end(), [&](const Design& x, const Design& y) { return cost(x) < cost(y); });
        std::vector<Design> keep;
        std::unordered_set<std::string> unique;
        std::map<std::string, int> occurrences;
        for (auto& d : pool) {
            if (!unique.insert(d.s).second) continue;
            std::string key;
            for (auto& g : rep.groups) {
                int i = g.sites[0];
                key += d.s[i];
                key += d.s[a.pt[i]];
            }
            if (++occurrences[key] > 5) continue;
            keep.push_back(std::move(d));
            if (keep.size() >= 48) break;
        }
        pool.swap(keep);
    }

    void evolve(const Repeats& rep, int count, std::vector<Trial>& trials) {
        if (pool.empty()) return;
        for (int k = 0; k < count; ++k) {
            const auto& p = pool[static_cast<size_t>(std::pow(uniform(rng), 2) * pool.size()) % pool.size()];
            const auto& other = pick(rng, pool);
            std::string s = p.s;
            double z = uniform(rng);
            if (z < 0.45) {
                int st = rng() % a.n, len = 2 + rng() % std::max(2, a.n / 2);
                for (int i : a.free) {
                    if ((i - st + a.n) % a.n < len) s[i] = other.s[i];
                }
            } else if (z < 0.60) {
                for (int i : a.pairs) a.put(s, i, a.id(other.s, i));
            } else if (z < 0.80) {
                rep.vary(rng, s);
            } else if (z < 0.84) {
                s = rep.seed(rng, k + static_cast<int>(iterations));
            }
            if (s.empty()) continue;
            if (!a.free.empty()) {
                int num = 1 + rng() % 3;
                for (int r = 0; r < num; ++r) {
                    int i = pick(rng, a.free);
                    s[i] = uniform(rng) < 0.25 ? other.s[i] : rnanvil::code_base(rng() % 4);
                }
            }
            if (s != p.s && a.repair(s, rng)) trials.push_back({std::move(s), "population", 0, {}});
        }
    }

    void merge_changes(std::vector<Trial>& list) {
        std::vector<Trial> merged;
        for (int k = 0; k < static_cast<int>(pop.size()); ++k) {
            const auto& parent = pop[k].cur;
            std::vector<int> good;
            for (int i = 0; i < static_cast<int>(list.size()); ++i) {
                if (list[i].chain == k && value(list[i].score, k) < value(parent, k)) {
                    good.push_back(i);
                }
            }
            if (good.size() < 2) continue;
            std::sort(good.begin(), good.end(), [&](int i, int j) {
                return value(list[i].score, k) < value(list[j].score, k);
            });
            for (int it = 0; it < cfg.threads; ++it) {
                auto s = parent.s;
                int used = 0;
                for (int q : good) {
                    const auto& t = list[q].s;
                    bool conflict = false;
                    int size = 0;
                    for (int i = 0; i < a.n; ++i) {
                        if (t[i] != parent.s[i]) {
                            conflict |= (s[i] != parent.s[i]);
                            ++size;
                        }
                    }
                    if (conflict || size > 16) continue;
                    for (int i = 0; i < a.n; ++i) {
                        if (t[i] != parent.s[i]) s[i] = t[i];
                    }
                    if (++used >= 2 + it % 6) break;
                }
                if (used > 1 && a.legal(s) && pop[k].tabu.insert(s).second) {
                    merged.push_back({std::move(s), "merge", k, {}});
                }
                if (it % 3 == 0) std::shuffle(good.begin(), good.end(), rng);
            }
        }
        if (!merged.empty() && !expired()) {
            evaluate(merged);
            for (auto& t : merged) list.push_back(std::move(t));
        }
    }

    static constexpr size_t beam_width = 128;

    bool compact_neighborhood(const std::string& s) const {
        size_t moves = 3 * a.free.size();
        auto counts = a.counts(s);
        for (int i : a.pairs) {
            int old = a.id(s, i);
            for (int t : a.opts[i]) {
                if (t != old) {
                    int x = old / 2, y = t / 2;
                    moves += (x == y || (counts[x] > a.lo[x] && counts[y] < a.hi[y]));
                }
            }
        }
        return moves <= 3 * beam_width;
    }

    void polish(Design seed, double fraction = 0.55) {
        if (!cfg.rank || !a.tk || seed.bp > 6 || a.n > 800 || a.sites.empty() || expired()) return;
        double begin = omp_get_wtime();
        double dur = fraction * (deadline - begin);
        if (cfg.threads == 1) dur = std::min(dur, 2.5);
        double stop = begin + dur;
        auto& f = workers.front().f;
        f.run(P, seed.s);
        ++evals;
        Matrix g;
        boundary_loss(a, f.dense(a.n), &g, 0.002);
        auto r = Engine(P).discrete(seed.s, g, true);
        ++adj;
        auto moves = Ranking(a, seed.s, r.dx, &P, &r).candidates(a, seed.s, 0);
        std::vector<std::string> parents{seed.s};
        std::unordered_set<std::string> seen{seed.s};
        std::vector<Trial> batch, beam;
        for (int depth = 0; depth < 24 && !parents.empty(); ++depth) {
            auto score = [&](const Trial& t) {
                const auto& q = t.score;
                if (depth % 3 == 1) return 0.12 * q.boundary + 0.006 * q.bp + 6.0 * q.gap;
                if (depth % 3 == 2) return 0.5 * q.boundary + 0.0005 * q.bp + 2.0 * q.gap;
                return q.boundary + 0.003 * q.bp + 4.0 * q.gap;
            };
            auto trim = [&]() {
                evaluate(batch);
                for (auto& t : batch) {
                    if (!t.score.pred.empty()) beam.push_back(std::move(t));
                }
                batch.clear();
                std::sort(beam.begin(), beam.end(), [&](const Trial& x, const Trial& y) {
                    return score(x) < score(y);
                });
                if (beam.size() > beam_width) beam.resize(beam_width);
            };
            beam.clear();
            for (auto& s : parents) {
                for (auto m : moves) {
                    if (stop_flag.load(std::memory_order_relaxed) || omp_get_wtime() > stop) return;
                    if (a.id(s, m.i) == m.t) continue;
                    auto u = s;
                    m.apply(a, u);
                    if (a.legal(u) && seen.insert(u).second) batch.push_back({std::move(u), "polish", 0, {}});
                    if (static_cast<int>(batch.size()) >= 16 * cfg.threads) trim();
                    if (solved) return;
                }
            }
            if (!batch.empty()) trim();
            if (solved) return;
            if (depth == 0) {
                moves.clear();
                for (auto& t : beam) {
                    for (int i : a.sites) {
                        if (a.id(t.s, i) != a.id(seed.s, i)) {
                            moves.push_back({score(t), i, a.id(t.s, i)});
                        }
                    }
                    if (moves.size() >= 100) break;
                }
            }
            parents.clear();
            for (auto& t : beam) {
                parents.push_back(t.s);
                if (parents.size() >= 80) break;
            }
        }
    }

    void advance(Chain& z, std::vector<Trial>& trials, int k) {
        Trial* top = nullptr;
        for (auto& t : trials) {
            if (t.chain == k && !t.score.pred.empty() &&
                (!top || value(t.score, k) < value(top->score, k))) {
                top = &t;
            }
        }
        ++z.stall;
        if (!top) return;
        double d = value(top->score, k) - value(z.cur, k);
        double temp = a.tk ? (k % 3 == 0 ? 0.005 : 0.03) : 0.04;
        temp *= 1.0 + (k % 3) * 1.6 + std::min(z.stall, 20) * 0.15;
        if (d <= 0 || uniform(z.rng) < std::exp(-d / temp) || z.stall % 9 == 0) z.cur = design(*top);
        if (value(z.cur, k) < value(z.elite, k) - 1.e-7) {
            z.stall = 0;
            z.elite = z.cur;
        }
        if (z.stall > 12 && z.stall % 7 == 0) z.cur = z.elite;
        if (z.tabu.size() > 16000) z.tabu.clear();
    }

public:
    Solver(const rnanvil::Puzzle& pz, const Problem& a, const Params& p,
           const Config& cfg, rnanvil::EngineHub& hub, std::atomic<bool>& stop_flag,
           double budget_s, double wall_start, int base_evals = 0)
        : pz(pz), a(a), P(p), cfg(cfg), hub(hub), stop_flag(stop_flag),
          start(omp_get_wtime()), deadline(start + std::max(0.05, budget_s)),
          wall_start(wall_start), workers(cfg.threads), rng(cfg.seed), base_evals(base_evals) {}

    bool is_solved() const { return solved; }
    const Design& best_design() const { return best; }
    long total_evals() const { return evals; }
    long total_adj() const { return adj; }

    void run() {
        Repeats repeats(a);
        bool big = a.n > 800;
        bool patterned = a.tk && repeats.period && !big;
        int islands = std::min(big ? 3 : 6, std::max(big ? 2 : 3, cfg.threads / 3));
        int lanes = cfg.cont ? (big ? 1 : std::min(3, std::max(1, cfg.threads / 6))) : 0;
        int batch = big ? std::max(8, cfg.threads) : std::max(cfg.threads == 1 ? 16 : 20, 8 * cfg.threads / islands);
        std::vector<Trial> trials;
        for (auto s : cfg.init) {
            if (static_cast<int>(s.size()) != a.n || s.find_first_not_of("ACGU") != std::string::npos) continue;
            if (a.legal(s) || a.repair(s, rng)) trials.push_back({s, "warm", -1, {}});
        }
        if (!trials.empty()) {
            evaluate(trials);
            if (solved || expired()) return;
            polish(best);
            if (solved || expired()) return;
        }
        int open_n = big ? cfg.threads : std::max(12, cfg.threads * 3);
        int count = big ? cfg.threads : (repeats.period ? std::max(open_n + 12, cfg.threads * 24) : open_n);
        std::vector<Trial> seeds;
        for (int i = 0; i < count && (!expired() || seeds.empty()); ++i) {
            auto s = i >= open_n ? repeats.seed(rng, i) : a.opening(rng, i);
            if (!s.empty()) seeds.push_back({std::move(s), "opening", -1, {}});
        }
        evaluate(seeds);
        if (solved) return;
        trials.insert(trials.end(), seeds.begin(), seeds.end());
        if (best.s.empty() || expired() || a.sites.empty()) return;
        if (patterned) archive(trials, repeats);
        std::sort(trials.begin(), trials.end(), [&](const Trial& x, const Trial& y) {
            return value(x.score, 0) < value(y.score, 0);
        });
        for (int k = 0; k < islands; ++k) {
            pop.emplace_back(rng());
            pop.back().reset(k == 0 ? best : design(trials[k % trials.size()]));
        }
        for (int k = 0; k < lanes; ++k) adam.emplace_back(rng());
        for (int k = 0; k < islands + lanes; ++k) eng.push_back(std::make_unique<Engine>(P));
        int period = big ? 10 : 42;
        int prevbp = best.bp, last = 0;
        double last_begin = 0, predict = 0;
        std::unordered_set<std::string> screened, polished;
        while (!expired()) {
            double now = omp_get_wtime();
            if (last_begin > 0) predict = std::max(predict * 0.85, now - last_begin);
            if (big && deadline - now < predict) break;
            last_begin = now;
            ++iterations;
            report_progress(false);
            if (a.tk && !big && cfg.rank && iterations % 24 == 0) {
                auto& parent = (iterations % 48) ? guide : best;
                if (screened.insert(parent.s).second) combine(parent);
                if (solved || expired()) return;
            }
            std::vector<std::vector<Trial>> groups(islands + lanes);
            bool use = cfg.rank && (iterations <= 4 || iterations % (big ? 4 : 3) == 1);
            std::vector<Design> parents;
            for (auto& z : pop) parents.push_back(z.elite);
            if (prevbp != best.bp) {
                last = static_cast<int>(iterations);
                prevbp = best.bp;
            }
            if (a.tk && cfg.rank && !big && best.bp <= 6 && iterations - last >= 40 &&
                iterations % 16 == 0 && polished.size() < 4 && compact_neighborhood(best.s) &&
                polished.insert(best.s).second) {
                polish(best, std::clamp(36.0 / a.sites.size(), 0.12, cfg.threads == 1 ? 0.22 : 0.40));
                if (solved || expired()) return;
                pop.front().reset(guide);
                last = static_cast<int>(iterations);
            }
            if (iterations - last > 60 && iterations % 20 == 0) use = cfg.rank;
            int grads = 0, nf = 0, steps = 0;
            #pragma omp parallel for schedule(dynamic) num_threads(cfg.threads) reduction(+:grads,nf,steps)
            for (int k = 0; k < islands + lanes; ++k) {
                auto& local = groups[k];
                if (k >= islands) {
                    if (big && iterations % 5 != 1) continue;
                    auto& opt = adam[k - islands];
                    if (opt.z.empty() || opt.step >= period) {
                        auto init = uniform(opt.rng) < 0.25 ? a.opening(opt.rng, static_cast<int>(iterations))
                                                            : (k % 2 ? best : guide).s;
                        opt.reset(a, init.empty() ? best.s : init,
                                  1.8 + uniform(opt.rng) * 2.6 + (a.tk && k % 2 == 0 ? 1.8 : 0.0));
                    }
                    auto s = opt.advance(a, *eng[k], period, k % 2 == 0);
                    ++grads;
                    ++nf;
                    ++steps;
                    if (!s.empty()) local.push_back({s, "continuous", k - islands, {}});
                    continue;
                }
                auto& z = pop[k];
                bool is_explorer = (islands >= 3 && !big && k == islands - 1);
                if (is_explorer && (z.stall >= 22 || (iterations % 32 == 0 && z.stall >= 12))) {
                    int rv = (z.rng() % 2 == 0) ? 0 : (static_cast<int>(iterations) * 13 + k + 7);
                    std::string fs = a.opening(z.rng, rv);
                    if (!fs.empty()) {
                        Score sc = workers[omp_get_thread_num()].score(a, P, fs);
                        ++nf;
                        Design fresh{sc, fs, "restart"};
                        z.reset(fresh);
                        z.tabu.clear();
                        if (sc.bp == 0) {
                            local.push_back({fs, "restart", k, {}});
                            continue;
                        }
                    }
                } else if (!is_explorer && (z.stall > 32 || iterations % 64 == 0)) {
                    z.reset(k % 3 == 0 ? guide : k % 3 == 1 ? parents[k] : best);
                    for (int q = 0; q < batch / 4; ++q) {
                        auto s = z.cur.s;
                        z.mutate(a, s, 2 + z.rng() % 6, q % 2);
                        if (a.repair(s, z.rng)) local.push_back({s, "hop", k, {}});
                    }
                    if (a.tk && k % 3 == 1 && !local.empty()) {
                        z.stall = 8;
                        continue;
                    }
                    if (k > 0 && uniform(z.rng) < 0.25) {
                        auto s = a.opening(z.rng, k + static_cast<int>(iterations));
                        if (!s.empty()) local.push_back({s, "restart", k, {}});
                    }
                }
                Result mixed;
                if (use) {
                    auto& f = workers[omp_get_thread_num()].f;
                    f.run(P, z.cur.s);
                    ++nf;
                    auto p = f.dense(a.n);
                    Matrix g;
                    if (a.tk && k % 3 == 0) boundary_loss(a, p, &g, 0.0015 + 0.004 * uniform(z.rng));
                    else objective(a, p, &g, a.tk ? 0.17 + 0.05 * uniform(z.rng) : 0.80, &z.cur.pred);
                    mixed = eng[k]->discrete(z.cur.s, g, k % 2 == 0);
                    ++grads;
                }
                if (repeats.period && k % 2 == 0) {
                    for (int q = 0; q < batch / 5; ++q) {
                        std::string s = z.cur.s;
                        repeats.vary(z.rng, s);
                        if (s != z.cur.s && a.repair(s, z.rng) && z.tabu.insert(s).second) {
                            local.push_back({s, "repeat", k, {}});
                        }
                    }
                }
                z.proposals(a, local, batch, k, P, use ? &mixed : nullptr, k % 2 ? best : pick(z.rng, parents));
            }
            adj += grads;
            evals += nf;
            softsteps += steps;
            trials.clear();
            for (auto& g : groups) {
                for (auto& t : g) trials.push_back(std::move(t));
            }
            if (expired()) break;
            if (patterned) evolve(repeats, cfg.threads * 2, trials);
            evaluate(trials);
            if (solved) return;
            if (patterned) archive(trials, repeats);
            if (big) merge_changes(trials);
            if (solved) return;
            for (int k = 0; k < islands; ++k) advance(pop[k], trials, k);
            if (iterations % 23 == 0) {
                int sync_n = (islands >= 3 && !big) ? (islands - 1) : islands;
                int k = static_cast<int>((iterations / 23) % sync_n);
                auto& src = (k % 2 == 0) ? guide : best;
                if (value(src, k) < value(pop[k].cur, k)) pop[k].reset(src);
            }
            if (trials.empty() && !lanes) break;
        }
    }
};

inline void solve_ef_adjoint_worker(
    const rnanvil::Puzzle& pz, const rnanvil::TargetGraph& /*g*/, rnanvil::EngineHub& hub,
    double deadline, std::atomic<bool>& stop_flag,
    int worker_id, int seed, rnanvil::SolveOutcome& out,
    const std::vector<std::string>& init_seqs = {},
    int internal_threads = 1,
    int base_evals = 0) {
    double t0 = rnanvil::now_sec();
    double rem = deadline - t0;
    if (rem <= 0.1 || stop_flag.load(std::memory_order_relaxed) || !hub.ef.loaded) return;
    if (pz.states.size() != 1) return;

    try {
        Problem a(pz);
        Config cfg;
        cfg.seconds = rem;
        cfg.seed = static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL +
                   static_cast<uint64_t>(worker_id) * 2654435761ULL + 42ULL;
        cfg.threads = std::max(1, internal_threads);
        cfg.init = init_seqs;
        cfg.cont = true;
        cfg.rank = true;
        cfg.verbose = false;

        Solver solver(pz, a, hub.ef, cfg, hub, stop_flag, rem, t0, base_evals);
        solver.run();
        out.evals += static_cast<int>(solver.total_evals());
        const auto& b = solver.best_design();
        if (!b.s.empty()) {
            rnanvil::EvalResult er = hub.evaluate(pz, b.s, false);
            bool better = out.seq.empty() ||
                          (er.solved && !out.solved) ||
                          (!out.solved && (er.bp < out.bp || (er.bp == out.bp && er.gap < out.gap)));
            if (better) {
                out.solved = er.solved;
                out.seq = b.s;
                out.bp = er.bp;
                out.gap = er.gap;
                out.reasons = er.reasons;
                out.stage = "ef_adjoint:" + (b.method.empty() ? std::string("search") : b.method);
            }
            if (er.solved) {
                stop_flag.store(true, std::memory_order_relaxed);
            }
        }
    } catch (const std::exception& e) {
        if (out.seq.empty()) {
            out.stage = "ef_adjoint:error";
            out.reasons.push_back(e.what());
        }
    } catch (...) {
        if (out.seq.empty()) {
            out.stage = "ef_adjoint:error";
        }
    }
}

}  // namespace ef_adjoint_omni
}  // namespace rnanvil
