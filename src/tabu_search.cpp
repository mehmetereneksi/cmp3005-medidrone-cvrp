#include "tabu_search.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

namespace cvrp {

namespace {

enum class MoveType {
    NONE,
    RELOCATE,
    SWAP,
    TWO_OPT,
    TWO_OPT_STAR
};

struct Move {
    MoveType type = MoveType::NONE;
    int r1 = -1;
    int r2 = -1;
    int i1 = -1;
    int i2 = -1;
    int u = -1;
    int v = -1;
    double delta_dist = 0.0;
    int delta_overload = 0;
    double delta_obj = std::numeric_limits<double>::infinity();
};

int route_overload(int load, int Q) {
    return std::max(0, load - Q);
}

}

Solution TabuSearch::solve(const Instance& inst, const Solution& initial_sol,
                           const TSParams& params,
                           std::vector<std::pair<double, double>>* convergence_trace,
                           int* iterations_run) {
    auto t0 = std::chrono::high_resolution_clock::now();
    std::mt19937 rng(params.seed);

    Solution cur_sol = initial_sol;
    cur_sol.evaluate(inst);

    while (static_cast<int>(cur_sol.routes.size()) > inst.K) {
        int min_r = 0;
        for (size_t r = 1; r < cur_sol.routes.size(); ++r) {
            if (cur_sol.routes[r].load < cur_sol.routes[min_r].load) {
                min_r = static_cast<int>(r);
            }
        }
        std::vector<int> orphans = cur_sol.routes[min_r].customers;
        cur_sol.routes.erase(cur_sol.routes.begin() + min_r);

        for (int u : orphans) {
            int best_r = 0;
            size_t best_pos = 0;
            double best_score = std::numeric_limits<double>::infinity();
            for (size_t r = 0; r < cur_sol.routes.size(); ++r) {
                const auto& seq = cur_sol.routes[r].customers;
                int new_ov = route_overload(cur_sol.routes[r].load + inst.nodes[u].demand, inst.Q)
                           - route_overload(cur_sol.routes[r].load, inst.Q);
                for (size_t p = 0; p <= seq.size(); ++p) {
                    int prev = (p == 0) ? 0 : seq[p - 1];
                    int next = (p == seq.size()) ? 0 : seq[p];
                    double ins_d = inst.dist[prev][u] + inst.dist[u][next] - inst.dist[prev][next];
                    double sc = ins_d + new_ov * params.penalty_lambda;
                    if (sc < best_score) {
                        best_score = sc;
                        best_r = static_cast<int>(r);
                        best_pos = p;
                    }
                }
            }
            cur_sol.routes[best_r].customers.insert(
                cur_sol.routes[best_r].customers.begin() + best_pos, u);
            cur_sol.routes[best_r].load += inst.nodes[u].demand;
        }
        cur_sol.evaluate(inst);
    }

    while (static_cast<int>(cur_sol.routes.size()) < inst.K) {
        cur_sol.routes.push_back(Route{});
    }

    int total_overload = 0;
    for (const auto& rt : cur_sol.routes) {
        total_overload += route_overload(rt.load, inst.Q);
    }

    Solution best_sol = cur_sol;
    double best_feasible_cost = (total_overload == 0)
        ? cur_sol.total_cost
        : std::numeric_limits<double>::infinity();

    if (convergence_trace != nullptr && total_overload == 0) {
        double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        convergence_trace->push_back({el, best_feasible_cost});
    }

    int n = inst.n;
    int num_routes = static_cast<int>(cur_sol.routes.size());
    std::vector<int> tabu_until(n + 1, 0);
    std::uniform_int_distribution<int> tenure_dist(params.tenure_min, params.tenure_max);

    double lambda = params.penalty_lambda;
    int feasible_streak = 0;
    int infeasible_streak = 0;

    std::vector<std::vector<int>> pref_load(num_routes);
    auto update_prefix_loads = [&](int r) {
        const auto& seq = cur_sol.routes[r].customers;
        pref_load[r].resize(seq.size() + 1, 0);
        for (size_t i = 0; i < seq.size(); ++i) {
            pref_load[r][i + 1] = pref_load[r][i] + inst.nodes[seq[i]].demand;
        }
    };
    for (int r = 0; r < num_routes; ++r) {
        update_prefix_loads(r);
    }

    int iter = 0;
    int no_improve_iters = 0;

    while (iter < params.max_iterations) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t0).count();
        if (elapsed >= params.time_limit_sec) break;
        iter++;

        Move best_move;

        auto consider_move = [&](const Move& mv, bool is_tabu) {
            int new_overload = total_overload + mv.delta_overload;
            if (!params.allow_infeasible && new_overload > 0) return;

            double new_dist = cur_sol.total_cost + mv.delta_dist;
            bool aspires = (new_overload == 0 && new_dist < best_feasible_cost - 1e-6);
            if (is_tabu && !aspires) return;

            double delta_obj = mv.delta_dist + lambda * mv.delta_overload;
            if (delta_obj < best_move.delta_obj - 1e-7) {
                best_move = mv;
                best_move.delta_obj = delta_obj;
            }
        };

        for (int r1 = 0; r1 < num_routes; ++r1) {
            const auto& seq1 = cur_sol.routes[r1].customers;
            int m1 = static_cast<int>(seq1.size());
            if (m1 == 0) continue;

            int old_ov1 = route_overload(cur_sol.routes[r1].load, inst.Q);

            for (int i1 = 0; i1 < m1; ++i1) {
                int u = seq1[i1];
                int q_u = inst.nodes[u].demand;
                int prev1 = (i1 == 0) ? 0 : seq1[i1 - 1];
                int next1 = (i1 == m1 - 1) ? 0 : seq1[i1 + 1];
                double rem_dist = inst.dist[prev1][next1] - inst.dist[prev1][u] - inst.dist[u][next1];
                int new_ov1 = route_overload(cur_sol.routes[r1].load - q_u, inst.Q);
                bool u_tabu = (tabu_until[u] > iter);

                for (int r2 = 0; r2 < num_routes; ++r2) {
                    const auto& seq2 = cur_sol.routes[r2].customers;
                    int m2 = static_cast<int>(seq2.size());

                    int d_ov = 0;
                    if (r1 != r2) {
                        int old_ov2 = route_overload(cur_sol.routes[r2].load, inst.Q);
                        int new_ov2 = route_overload(cur_sol.routes[r2].load + q_u, inst.Q);
                        d_ov = (new_ov1 - old_ov1) + (new_ov2 - old_ov2);
                        if (!params.allow_infeasible && total_overload + d_ov > 0) continue;
                    }

                    if (m2 == 0 && r2 > 0 && cur_sol.routes[r2 - 1].customers.empty()) continue;

                    for (int i2 = 0; i2 <= m2; ++i2) {
                        if (r1 == r2 && (i2 == i1 || i2 == i1 + 1)) continue;
                        int prev2 = (i2 == 0) ? 0 : seq2[i2 - 1];
                        int next2 = (i2 == m2) ? 0 : seq2[i2];
                        double ins_dist = inst.dist[prev2][u] + inst.dist[u][next2] - inst.dist[prev2][next2];

                        Move mv;
                        mv.type = MoveType::RELOCATE;
                        mv.r1 = r1;
                        mv.r2 = r2;
                        mv.i1 = i1;
                        mv.i2 = i2;
                        mv.u = u;
                        mv.delta_dist = rem_dist + ins_dist;
                        mv.delta_overload = d_ov;
                        consider_move(mv, u_tabu);
                    }
                }
            }
        }

        for (int r1 = 0; r1 < num_routes; ++r1) {
            const auto& seq1 = cur_sol.routes[r1].customers;
            int m1 = static_cast<int>(seq1.size());
            if (m1 == 0) continue;
            int old_ov1 = route_overload(cur_sol.routes[r1].load, inst.Q);

            for (int r2 = r1 + 1; r2 < num_routes; ++r2) {
                const auto& seq2 = cur_sol.routes[r2].customers;
                int m2 = static_cast<int>(seq2.size());
                if (m2 == 0) continue;
                int old_ov2 = route_overload(cur_sol.routes[r2].load, inst.Q);

                for (int i1 = 0; i1 < m1; ++i1) {
                    int u = seq1[i1];
                    int q_u = inst.nodes[u].demand;
                    int prev1 = (i1 == 0) ? 0 : seq1[i1 - 1];
                    int next1 = (i1 == m1 - 1) ? 0 : seq1[i1 + 1];

                    for (int i2 = 0; i2 < m2; ++i2) {
                        int v = seq2[i2];
                        int q_v = inst.nodes[v].demand;

                        int new_ov1 = route_overload(cur_sol.routes[r1].load - q_u + q_v, inst.Q);
                        int new_ov2 = route_overload(cur_sol.routes[r2].load - q_v + q_u, inst.Q);
                        int d_ov = (new_ov1 - old_ov1) + (new_ov2 - old_ov2);
                        if (!params.allow_infeasible && total_overload + d_ov > 0) continue;

                        int prev2 = (i2 == 0) ? 0 : seq2[i2 - 1];
                        int next2 = (i2 == m2 - 1) ? 0 : seq2[i2 + 1];

                        double d1 = (inst.dist[prev1][v] + inst.dist[v][next1])
                                  - (inst.dist[prev1][u] + inst.dist[u][next1]);
                        double d2 = (inst.dist[prev2][u] + inst.dist[u][next2])
                                  - (inst.dist[prev2][v] + inst.dist[v][next2]);

                        Move mv;
                        mv.type = MoveType::SWAP;
                        mv.r1 = r1;
                        mv.r2 = r2;
                        mv.i1 = i1;
                        mv.i2 = i2;
                        mv.u = u;
                        mv.v = v;
                        mv.delta_dist = d1 + d2;
                        mv.delta_overload = d_ov;
                        bool is_tabu = (tabu_until[u] > iter) && (tabu_until[v] > iter);
                        consider_move(mv, is_tabu);
                    }
                }
            }
        }

        for (int r1 = 0; r1 < num_routes; ++r1) {
            const auto& seq = cur_sol.routes[r1].customers;
            int m = static_cast<int>(seq.size());
            if (m < 2) continue;

            for (int i1 = 0; i1 < m - 1; ++i1) {
                int prev1 = (i1 == 0) ? 0 : seq[i1 - 1];
                int u = seq[i1];
                for (int i2 = i1 + 1; i2 < m; ++i2) {
                    int v = seq[i2];
                    int next2 = (i2 == m - 1) ? 0 : seq[i2 + 1];

                    double d_dist = (inst.dist[prev1][v] + inst.dist[u][next2])
                                  - (inst.dist[prev1][u] + inst.dist[v][next2]);

                    Move mv;
                    mv.type = MoveType::TWO_OPT;
                    mv.r1 = r1;
                    mv.r2 = r1;
                    mv.i1 = i1;
                    mv.i2 = i2;
                    mv.u = u;
                    mv.v = v;
                    mv.delta_dist = d_dist;
                    mv.delta_overload = 0;
                    bool is_tabu = (tabu_until[u] > iter) && (tabu_until[v] > iter);
                    consider_move(mv, is_tabu);
                }
            }
        }

        for (int r1 = 0; r1 < num_routes; ++r1) {
            const auto& seq1 = cur_sol.routes[r1].customers;
            int m1 = static_cast<int>(seq1.size());
            if (m1 == 0) continue;
            int old_ov1 = route_overload(cur_sol.routes[r1].load, inst.Q);

            for (int r2 = r1 + 1; r2 < num_routes; ++r2) {
                const auto& seq2 = cur_sol.routes[r2].customers;
                int m2 = static_cast<int>(seq2.size());
                if (m2 == 0) continue;
                int old_ov2 = route_overload(cur_sol.routes[r2].load, inst.Q);

                for (int i1 = 1; i1 < m1; ++i1) {
                    int a1 = seq1[i1 - 1];
                    int b1 = seq1[i1];
                    int head1_load = pref_load[r1][i1];
                    int tail1_load = pref_load[r1][m1] - head1_load;

                    for (int i2 = 1; i2 < m2; ++i2) {
                        int a2 = seq2[i2 - 1];
                        int b2 = seq2[i2];
                        int head2_load = pref_load[r2][i2];
                        int tail2_load = pref_load[r2][m2] - head2_load;

                        int new_load1 = head1_load + tail2_load;
                        int new_load2 = head2_load + tail1_load;
                        int new_ov1 = route_overload(new_load1, inst.Q);
                        int new_ov2 = route_overload(new_load2, inst.Q);
                        int d_ov = (new_ov1 - old_ov1) + (new_ov2 - old_ov2);
                        if (!params.allow_infeasible && total_overload + d_ov > 0) continue;

                        double d_dist = (inst.dist[a1][b2] + inst.dist[a2][b1])
                                      - (inst.dist[a1][b1] + inst.dist[a2][b2]);

                        Move mv;
                        mv.type = MoveType::TWO_OPT_STAR;
                        mv.r1 = r1;
                        mv.r2 = r2;
                        mv.i1 = i1;
                        mv.i2 = i2;
                        mv.u = b1;
                        mv.v = b2;
                        mv.delta_dist = d_dist;
                        mv.delta_overload = d_ov;
                        bool is_tabu = (tabu_until[b1] > iter) && (tabu_until[b2] > iter);
                        consider_move(mv, is_tabu);
                    }
                }
            }
        }

        if (best_move.type == MoveType::NONE) {
            break;
        }

        int tenure = tenure_dist(rng);
        if (best_move.type == MoveType::RELOCATE) {
            auto& seq1 = cur_sol.routes[best_move.r1].customers;
            auto& seq2 = cur_sol.routes[best_move.r2].customers;
            int u = best_move.u;
            int q_u = inst.nodes[u].demand;

            if (best_move.r1 == best_move.r2) {
                seq1.erase(seq1.begin() + best_move.i1);
                int target = (best_move.i2 > best_move.i1) ? (best_move.i2 - 1) : best_move.i2;
                seq1.insert(seq1.begin() + target, u);
                update_prefix_loads(best_move.r1);
            } else {
                seq1.erase(seq1.begin() + best_move.i1);
                seq2.insert(seq2.begin() + best_move.i2, u);
                cur_sol.routes[best_move.r1].load -= q_u;
                cur_sol.routes[best_move.r2].load += q_u;
                update_prefix_loads(best_move.r1);
                update_prefix_loads(best_move.r2);
            }
            tabu_until[u] = iter + tenure;
        } else if (best_move.type == MoveType::SWAP) {
            auto& seq1 = cur_sol.routes[best_move.r1].customers;
            auto& seq2 = cur_sol.routes[best_move.r2].customers;
            int u = best_move.u;
            int v = best_move.v;
            std::swap(seq1[best_move.i1], seq2[best_move.i2]);
            int dq = inst.nodes[v].demand - inst.nodes[u].demand;
            cur_sol.routes[best_move.r1].load += dq;
            cur_sol.routes[best_move.r2].load -= dq;
            update_prefix_loads(best_move.r1);
            update_prefix_loads(best_move.r2);
            tabu_until[u] = iter + tenure;
            tabu_until[v] = iter + tenure;
        } else if (best_move.type == MoveType::TWO_OPT) {
            auto& seq = cur_sol.routes[best_move.r1].customers;
            std::reverse(seq.begin() + best_move.i1, seq.begin() + best_move.i2 + 1);
            update_prefix_loads(best_move.r1);
            tabu_until[best_move.u] = iter + tenure;
            tabu_until[best_move.v] = iter + tenure;
        } else if (best_move.type == MoveType::TWO_OPT_STAR) {
            auto& seq1 = cur_sol.routes[best_move.r1].customers;
            auto& seq2 = cur_sol.routes[best_move.r2].customers;
            std::vector<int> tail1(seq1.begin() + best_move.i1, seq1.end());
            std::vector<int> tail2(seq2.begin() + best_move.i2, seq2.end());
            seq1.erase(seq1.begin() + best_move.i1, seq1.end());
            seq2.erase(seq2.begin() + best_move.i2, seq2.end());
            seq1.insert(seq1.end(), tail2.begin(), tail2.end());
            seq2.insert(seq2.end(), tail1.begin(), tail1.end());

            update_prefix_loads(best_move.r1);
            update_prefix_loads(best_move.r2);
            cur_sol.routes[best_move.r1].load = pref_load[best_move.r1].back();
            cur_sol.routes[best_move.r2].load = pref_load[best_move.r2].back();
            tabu_until[best_move.u] = iter + tenure;
            tabu_until[best_move.v] = iter + tenure;
        }

        cur_sol.total_cost += best_move.delta_dist;
        total_overload += best_move.delta_overload;

        if (total_overload == 0) {
            feasible_streak++;
            infeasible_streak = 0;
            if (feasible_streak >= 10) {
                lambda = std::max(1.0, lambda / 1.25);
                feasible_streak = 0;
            }
        } else {
            infeasible_streak++;
            feasible_streak = 0;
            if (infeasible_streak >= 10) {
                lambda = std::min(10000.0, lambda * 1.25);
                infeasible_streak = 0;
            }
        }

        if (total_overload == 0 && cur_sol.total_cost < best_feasible_cost - 1e-6) {
            best_sol = cur_sol;
            best_sol.evaluate(inst);
            best_feasible_cost = best_sol.total_cost;
            no_improve_iters = 0;

            if (convergence_trace != nullptr) {
                double t_el = std::chrono::duration<double>(
                    std::chrono::high_resolution_clock::now() - t0).count();
                convergence_trace->push_back({t_el, best_feasible_cost});
            }
        } else {
            no_improve_iters++;
            if (no_improve_iters >= 400 && best_feasible_cost < std::numeric_limits<double>::infinity()) {
                cur_sol = best_sol;
                while (static_cast<int>(cur_sol.routes.size()) < inst.K) {
                    cur_sol.routes.push_back(Route{});
                }
                total_overload = 0;
                for (int r = 0; r < num_routes; ++r) {
                    update_prefix_loads(r);
                }
                no_improve_iters = 0;
            }
        }
    }

    if (iterations_run != nullptr) {
        *iterations_run = iter;
    }

    best_sol.routes.erase(
        std::remove_if(best_sol.routes.begin(), best_sol.routes.end(),
                       [](const Route& r) { return r.customers.empty(); }),
        best_sol.routes.end());
    best_sol.evaluate(inst);
    best_sol.algorithm_name = "Tabu-Search";
    best_sol.elapsed_seconds = std::chrono::duration<double>(
        std::chrono::high_resolution_clock::now() - t0).count();
    if (convergence_trace != nullptr) {
        convergence_trace->push_back({best_sol.elapsed_seconds, best_sol.total_cost});
    }
    return best_sol;
}

}
