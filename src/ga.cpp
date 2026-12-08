#include "ga.hpp"
#include "clarke_wright.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

namespace cvrp {

Solution GeneticAlgorithm::split_dp(const Instance& inst, const std::vector<int>& giant_tour) {
    int n = static_cast<int>(giant_tour.size());
    const double INF = std::numeric_limits<double>::infinity();

    std::vector<double> V(n + 1, INF);
    std::vector<int> pred(n + 1, -1);
    std::vector<int> routes_count(n + 1, 0);
    V[0] = 0.0;

    for (int i = 0; i < n; ++i) {
        if (V[i] == INF) continue;
        int load = 0;
        double route_dist = 0.0;

        for (int j = i + 1; j <= n; ++j) {
            int u = giant_tour[j - 1];
            load += inst.nodes[u].demand;
            if (load > inst.Q) {
                break;
            }

            if (j == i + 1) {
                route_dist = inst.dist[0][u] + inst.dist[u][0];
            } else {
                int prev = giant_tour[j - 2];
                route_dist = route_dist - inst.dist[prev][0] + inst.dist[prev][u] + inst.dist[u][0];
            }

            double cand = V[i] + route_dist;
            if (cand < V[j] - 1e-9) {
                V[j] = cand;
                pred[j] = i;
                routes_count[j] = routes_count[i] + 1;
            }
        }
    }

    if (routes_count[n] <= inst.K) {
        Solution sol;
        sol.algorithm_name = "GA-Split";
        int cur = n;
        while (cur > 0) {
            int prev = pred[cur];
            Route rt;
            int load = 0;
            for (int k = prev + 1; k <= cur; ++k) {
                int c = giant_tour[k - 1];
                rt.customers.push_back(c);
                load += inst.nodes[c].demand;
            }
            rt.load = load;
            sol.routes.push_back(std::move(rt));
            cur = prev;
        }
        std::reverse(sol.routes.begin(), sol.routes.end());
        sol.evaluate(inst);
        return sol;
    }

    int max_k = inst.K;
    std::vector<std::vector<double>> V2(max_k + 1, std::vector<double>(n + 1, INF));
    std::vector<std::vector<int>> pred2(max_k + 1, std::vector<int>(n + 1, -1));
    V2[0][0] = 0.0;

    for (int k = 1; k <= max_k; ++k) {
        for (int i = k - 1; i < n; ++i) {
            if (V2[k - 1][i] == INF) continue;
            int load = 0;
            double route_dist = 0.0;

            for (int j = i + 1; j <= n; ++j) {
                int u = giant_tour[j - 1];
                load += inst.nodes[u].demand;
                if (load > inst.Q) break;

                if (j == i + 1) {
                    route_dist = inst.dist[0][u] + inst.dist[u][0];
                } else {
                    int prev = giant_tour[j - 2];
                    route_dist = route_dist - inst.dist[prev][0] + inst.dist[prev][u] + inst.dist[u][0];
                }

                double cand = V2[k - 1][i] + route_dist;
                if (cand < V2[k][j] - 1e-9) {
                    V2[k][j] = cand;
                    pred2[k][j] = i;
                }
            }
        }
    }

    int best_k = -1;
    double best_val = INF;
    for (int k = 1; k <= max_k; ++k) {
        if (V2[k][n] < best_val) {
            best_val = V2[k][n];
            best_k = k;
        }
    }

    Solution sol;
    sol.algorithm_name = "GA-Split";
    if (best_k != -1) {
        int cur = n;
        int k = best_k;
        while (cur > 0 && k > 0) {
            int prev = pred2[k][cur];
            Route rt;
            for (int idx = prev + 1; idx <= cur; ++idx) {
                rt.customers.push_back(giant_tour[idx - 1]);
            }
            sol.routes.push_back(std::move(rt));
            cur = prev;
            k--;
        }
        std::reverse(sol.routes.begin(), sol.routes.end());
    } else {
        int cur = n;
        while (cur > 0) {
            int prev = pred[cur];
            Route rt;
            for (int idx = prev + 1; idx <= cur; ++idx) {
                rt.customers.push_back(giant_tour[idx - 1]);
            }
            sol.routes.push_back(std::move(rt));
            cur = prev;
        }
        std::reverse(sol.routes.begin(), sol.routes.end());
    }

    sol.evaluate(inst);
    return sol;
}

void GeneticAlgorithm::apply_intra_route_2opt(const Instance& inst, Solution& sol) {
    for (auto& rt : sol.routes) {
        int m = static_cast<int>(rt.customers.size());
        if (m < 2) continue;

        bool improved = true;
        while (improved) {
            improved = false;
            for (int i = 0; i < m - 1; ++i) {
                int prev_i = (i == 0) ? 0 : rt.customers[i - 1];
                int u = rt.customers[i];
                for (int j = i + 1; j < m; ++j) {
                    int v = rt.customers[j];
                    int next_j = (j == m - 1) ? 0 : rt.customers[j + 1];

                    double old_edges = inst.dist[prev_i][u] + inst.dist[v][next_j];
                    double new_edges = inst.dist[prev_i][v] + inst.dist[u][next_j];
                    if (new_edges < old_edges - 1e-6) {
                        std::reverse(rt.customers.begin() + i, rt.customers.begin() + j + 1);
                        improved = true;
                        u = rt.customers[i];
                    }
                }
            }
        }
    }

    int num_r = static_cast<int>(sol.routes.size());
    bool inter_improved = true;
    int passes = 0;
    while (inter_improved && passes < 3) {
        inter_improved = false;
        passes++;

        for (int r1 = 0; r1 < num_r; ++r1) {
            for (int r2 = 0; r2 < num_r; ++r2) {
                if (r1 == r2) continue;
                auto& seq1 = sol.routes[r1].customers;
                auto& seq2 = sol.routes[r2].customers;

                for (size_t i = 0; i < seq1.size(); ++i) {
                    int u = seq1[i];
                    int q_u = inst.nodes[u].demand;
                    if (sol.routes[r2].load + q_u > inst.Q) continue;

                    int prev1 = (i == 0) ? 0 : seq1[i - 1];
                    int next1 = (i + 1 == seq1.size()) ? 0 : seq1[i + 1];
                    double rem_delta = inst.dist[prev1][next1] - inst.dist[prev1][u] - inst.dist[u][next1];

                    size_t best_pos = 0;
                    double best_ins = std::numeric_limits<double>::infinity();
                    for (size_t j = 0; j <= seq2.size(); ++j) {
                        int prev2 = (j == 0) ? 0 : seq2[j - 1];
                        int next2 = (j == seq2.size()) ? 0 : seq2[j];
                        double ins_delta = inst.dist[prev2][u] + inst.dist[u][next2] - inst.dist[prev2][next2];
                        if (ins_delta < best_ins) {
                            best_ins = ins_delta;
                            best_pos = j;
                        }
                    }

                    if (rem_delta + best_ins < -1e-6) {
                        seq1.erase(seq1.begin() + i);
                        seq2.insert(seq2.begin() + best_pos, u);
                        sol.routes[r1].load -= q_u;
                        sol.routes[r2].load += q_u;
                        inter_improved = true;
                        break;
                    }
                }
            }
        }
    }

    sol.routes.erase(
        std::remove_if(sol.routes.begin(), sol.routes.end(),
                       [](const Route& r) { return r.customers.empty(); }),
        sol.routes.end());
    sol.evaluate(inst);
}

namespace {

struct Individual {
    std::vector<int> chrom;
    Solution decoded;
    double fitness = std::numeric_limits<double>::infinity();

    bool operator<(const Individual& other) const {
        return fitness < other.fitness;
    }
};

std::vector<int> solution_to_giant_tour(const Solution& sol) {
    std::vector<int> gt;
    for (const auto& rt : sol.routes) {
        for (int c : rt.customers) {
            gt.push_back(c);
        }
    }
    return gt;
}

std::vector<int> order_crossover(const std::vector<int>& p1,
                                 const std::vector<int>& p2,
                                 std::mt19937& rng) {
    int n = static_cast<int>(p1.size());
    std::uniform_int_distribution<int> dist(0, n - 1);
    int a = dist(rng);
    int b = dist(rng);
    if (a > b) std::swap(a, b);

    std::vector<int> child(n, 0);
    std::vector<bool> used(n + 1, false);

    for (int i = a; i <= b; ++i) {
        child[i] = p1[i];
        used[p1[i]] = true;
    }

    int write_idx = (b + 1) % n;
    for (int step = 0; step < n; ++step) {
        int cand = p2[(b + 1 + step) % n];
        if (!used[cand]) {
            child[write_idx] = cand;
            used[cand] = true;
            write_idx = (write_idx + 1) % n;
        }
    }
    return child;
}

void mutate_permutation(std::vector<int>& chrom, std::mt19937& rng) {
    int n = static_cast<int>(chrom.size());
    if (n < 2) return;
    std::uniform_int_distribution<int> pos_dist(0, n - 1);
    std::uniform_int_distribution<int> type_dist(0, 3);

    int i = pos_dist(rng);
    int j = pos_dist(rng);
    while (i == j) j = pos_dist(rng);
    if (i > j) std::swap(i, j);

    int op = type_dist(rng);
    if (op <= 1) {
        std::reverse(chrom.begin() + i, chrom.begin() + j + 1);
    } else if (op == 2) {
        std::swap(chrom[i], chrom[j]);
    } else {
        int val = chrom[j];
        chrom.erase(chrom.begin() + j);
        chrom.insert(chrom.begin() + i, val);
    }
}

double compute_fitness(const Instance& inst, const Solution& sol) {
    int excess_routes = std::max(0, static_cast<int>(sol.routes.size()) - inst.K);
    return sol.total_cost + excess_routes * 5000.0;
}

bool is_duplicate_fitness(const std::vector<Individual>& pop, double fit) {
    for (const auto& ind : pop) {
        if (std::abs(ind.fitness - fit) < 1e-4) {
            return true;
        }
    }
    return false;
}

}

Solution GeneticAlgorithm::solve(const Instance& inst, const GAParams& params,
                                 std::vector<std::pair<double, double>>* convergence_trace,
                                 int* generations_run) {
    auto t0 = std::chrono::high_resolution_clock::now();
    std::mt19937 rng(params.seed);

    int n = inst.n;
    int pop_size = std::max(10, params.pop_size);
    std::vector<Individual> pop;
    pop.reserve(pop_size);

    auto eval_individual = [&](Individual& ind, bool do_memetic) {
        ind.decoded = split_dp(inst, ind.chrom);
        if (do_memetic) {
            apply_intra_route_2opt(inst, ind.decoded);
            ind.chrom = solution_to_giant_tour(ind.decoded);
        }
        ind.fitness = compute_fitness(inst, ind.decoded);
    };

    {
        Solution cw = ClarkeWright::solve(inst);
        Individual ind;
        ind.chrom = solution_to_giant_tour(cw);
        eval_individual(ind, params.memetic_2opt);
        pop.push_back(std::move(ind));
    }

    {
        Individual ind;
        ind.chrom.resize(n);
        std::iota(ind.chrom.begin(), ind.chrom.end(), 1);
        double dx0 = inst.nodes[0].x;
        double dy0 = inst.nodes[0].y;
        std::sort(ind.chrom.begin(), ind.chrom.end(), [&](int a, int b) {
            double ang_a = std::atan2(inst.nodes[a].y - dy0, inst.nodes[a].x - dx0);
            double ang_b = std::atan2(inst.nodes[b].y - dy0, inst.nodes[b].x - dx0);
            return ang_a < ang_b;
        });
        eval_individual(ind, params.memetic_2opt);
        if (!is_duplicate_fitness(pop, ind.fitness)) {
            pop.push_back(std::move(ind));
        }
    }

    {
        Individual ind;
        std::vector<bool> vis(n + 1, false);
        int cur = 0;
        for (int step = 0; step < n; ++step) {
            int best_next = -1;
            double best_d = std::numeric_limits<double>::infinity();
            for (int c = 1; c <= n; ++c) {
                if (!vis[c] && inst.dist[cur][c] < best_d) {
                    best_d = inst.dist[cur][c];
                    best_next = c;
                }
            }
            vis[best_next] = true;
            ind.chrom.push_back(best_next);
            cur = best_next;
        }
        eval_individual(ind, params.memetic_2opt);
        if (!is_duplicate_fitness(pop, ind.fitness)) {
            pop.push_back(std::move(ind));
        }
    }

    std::vector<int> base_perm(n);
    std::iota(base_perm.begin(), base_perm.end(), 1);
    int attempts = 0;
    while (static_cast<int>(pop.size()) < pop_size && attempts < pop_size * 4) {
        attempts++;
        Individual ind;
        ind.chrom = base_perm;
        std::shuffle(ind.chrom.begin(), ind.chrom.end(), rng);
        eval_individual(ind, params.memetic_2opt);
        if (!is_duplicate_fitness(pop, ind.fitness) || attempts >= pop_size * 2) {
            pop.push_back(std::move(ind));
        }
    }

    std::sort(pop.begin(), pop.end());

    if (convergence_trace != nullptr) {
        double el = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        convergence_trace->push_back({el, pop[0].decoded.total_cost});
    }

    std::uniform_real_distribution<double> prob(0.0, 1.0);
    std::uniform_int_distribution<int> tour_pick(0, static_cast<int>(pop.size()) - 1);
    std::uniform_int_distribution<int> worse_half(static_cast<int>(pop.size()) / 2,
                                                  static_cast<int>(pop.size()) - 1);

    int gen = 0;
    double best_recorded = pop[0].fitness;

    while (gen < params.max_generations) {
        auto now = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double>(now - t0).count();
        if (elapsed >= params.time_limit_sec) break;
        gen++;

        auto select_parent = [&]() -> const Individual& {
            int i1 = tour_pick(rng);
            int i2 = tour_pick(rng);
            return (pop[i1].fitness <= pop[i2].fitness) ? pop[i1] : pop[i2];
        };

        const Individual& p1 = select_parent();
        const Individual& p2 = select_parent();

        Individual child;
        if (prob(rng) < params.crossover_rate) {
            child.chrom = order_crossover(p1.chrom, p2.chrom, rng);
        } else {
            child.chrom = p1.chrom;
        }

        if (prob(rng) < params.mutation_rate) {
            mutate_permutation(child.chrom, rng);
        }

        eval_individual(child, params.memetic_2opt);

        if (!is_duplicate_fitness(pop, child.fitness)) {
            int victim = worse_half(rng);
            if (child.fitness < pop[victim].fitness) {
                pop[victim] = std::move(child);
                std::sort(pop.begin(), pop.end());

                if (pop[0].fitness < best_recorded - 1e-6) {
                    best_recorded = pop[0].fitness;
                    if (convergence_trace != nullptr) {
                        double t_el = std::chrono::duration<double>(
                            std::chrono::high_resolution_clock::now() - t0).count();
                        convergence_trace->push_back({t_el, pop[0].decoded.total_cost});
                    }
                }
            }
        }
    }

    if (generations_run != nullptr) {
        *generations_run = gen;
    }

    Solution best_sol = pop[0].decoded;
    best_sol.algorithm_name = params.memetic_2opt ? "Memetic-GA" : "GA";
    best_sol.elapsed_seconds = std::chrono::duration<double>(
        std::chrono::high_resolution_clock::now() - t0).count();
    if (convergence_trace != nullptr) {
        convergence_trace->push_back({best_sol.elapsed_seconds, best_sol.total_cost});
    }
    return best_sol;
}

}
