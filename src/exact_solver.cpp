#include "exact_solver.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <stdexcept>
#include <vector>

namespace cvrp {

Solution ExactSolver::solve(const Instance& inst) {
    auto t0 = std::chrono::high_resolution_clock::now();

    int n = inst.n;
    if (n <= 0 || n > 18) {
        throw std::invalid_argument("ExactSolver supports 1 <= n <= 18 customers.");
    }

    const int num_masks = 1 << n;
    const double INF = std::numeric_limits<double>::infinity();

    std::vector<int> subset_demand(num_masks, 0);
    for (int mask = 1; mask < num_masks; ++mask) {
        int lsb = __builtin_ctz(mask);
        int prev_mask = mask ^ (1 << lsb);
        subset_demand[mask] = subset_demand[prev_mask] + inst.nodes[lsb + 1].demand;
    }

    std::vector<std::vector<double>> tsp_dp(num_masks, std::vector<double>(n, INF));
    std::vector<std::vector<int>> tsp_parent(num_masks, std::vector<int>(n, -1));

    for (int u = 0; u < n; ++u) {
        int mask = 1 << u;
        if (subset_demand[mask] <= inst.Q) {
            tsp_dp[mask][u] = inst.dist[0][u + 1];
        }
    }

    for (int mask = 1; mask < num_masks; ++mask) {
        if (subset_demand[mask] > inst.Q) continue;
        for (int u = 0; u < n; ++u) {
            if (!(mask & (1 << u))) continue;
            double cur = tsp_dp[mask][u];
            if (cur == INF) continue;

            for (int v = 0; v < n; ++v) {
                if (mask & (1 << v)) continue;
                int next_mask = mask | (1 << v);
                if (subset_demand[next_mask] > inst.Q) continue;
                double cand = cur + inst.dist[u + 1][v + 1];
                if (cand < tsp_dp[next_mask][v]) {
                    tsp_dp[next_mask][v] = cand;
                    tsp_parent[next_mask][v] = u;
                }
            }
        }
    }

    std::vector<double> route_cost(num_masks, INF);
    std::vector<int> route_last(num_masks, -1);
    for (int mask = 1; mask < num_masks; ++mask) {
        if (subset_demand[mask] > inst.Q) continue;
        for (int u = 0; u < n; ++u) {
            if (!(mask & (1 << u))) continue;
            if (tsp_dp[mask][u] == INF) continue;
            double total_rt = tsp_dp[mask][u] + inst.dist[u + 1][0];
            if (total_rt < route_cost[mask]) {
                route_cost[mask] = total_rt;
                route_last[mask] = u;
            }
        }
    }

    int max_k = std::min(inst.K, n);
    std::vector<std::vector<double>> part_dp(max_k + 1, std::vector<double>(num_masks, INF));
    std::vector<std::vector<int>> part_choice(max_k + 1, std::vector<int>(num_masks, 0));
    part_dp[0][0] = 0.0;

    for (int k = 1; k <= max_k; ++k) {
        part_dp[k][0] = 0.0;
        for (int mask = 1; mask < num_masks; ++mask) {
            part_dp[k][mask] = part_dp[k - 1][mask];
            part_choice[k][mask] = 0;

            int anchor_bit = mask & -mask;
            for (int sub = mask; sub > 0; sub = (sub - 1) & mask) {
                if (!(sub & anchor_bit)) continue;
                if (route_cost[sub] == INF) continue;
                int rem = mask ^ sub;
                if (part_dp[k - 1][rem] == INF) continue;
                double cand = part_dp[k - 1][rem] + route_cost[sub];
                if (cand < part_dp[k][mask] - 1e-9) {
                    part_dp[k][mask] = cand;
                    part_choice[k][mask] = sub;
                }
            }
        }
    }

    Solution sol;
    sol.algorithm_name = "Exact-DP";
    int full_mask = num_masks - 1;
    int cur_k = max_k;
    int cur_mask = full_mask;

    while (cur_mask > 0 && cur_k > 0) {
        int sub = part_choice[cur_k][cur_mask];
        if (sub == 0) {
            cur_k--;
            continue;
        }
        Route rt;
        int u = route_last[sub];
        int m = sub;
        while (u != -1) {
            rt.customers.push_back(u + 1);
            int p = tsp_parent[m][u];
            m ^= (1 << u);
            u = p;
        }
        std::reverse(rt.customers.begin(), rt.customers.end());
        sol.routes.push_back(std::move(rt));

        cur_mask ^= sub;
        cur_k--;
    }

    sol.evaluate(inst);
    auto t1 = std::chrono::high_resolution_clock::now();
    sol.elapsed_seconds = std::chrono::duration<double>(t1 - t0).count();
    return sol;
}

}
