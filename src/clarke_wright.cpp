#include "clarke_wright.hpp"

#include <algorithm>
#include <chrono>
#include <vector>

namespace cvrp {

namespace {
struct SavingPair {
    int i;
    int j;
    double saving;
    bool operator<(const SavingPair& other) const {
        if (saving != other.saving) return saving > other.saving;
        if (i != other.i) return i < other.i;
        return j < other.j;
    }
};
}

Solution ClarkeWright::solve(const Instance& inst) {
    auto t0 = std::chrono::high_resolution_clock::now();

    int n = inst.n;
    std::vector<std::vector<int>> routes(n + 1);
    std::vector<int> route_load(n + 1, 0);
    std::vector<int> cust_route(n + 1, 0);

    for (int i = 1; i <= n; ++i) {
        routes[i] = {i};
        route_load[i] = inst.nodes[i].demand;
        cust_route[i] = i;
    }

    std::vector<SavingPair> savings;
    savings.reserve(static_cast<size_t>(n) * (n - 1) / 2);
    for (int i = 1; i <= n; ++i) {
        for (int j = i + 1; j <= n; ++j) {
            double s = inst.dist[0][i] + inst.dist[0][j] - inst.dist[i][j];
            if (s > 0.0) {
                savings.push_back({i, j, s});
            }
        }
    }

    std::sort(savings.begin(), savings.end());

    for (const auto& sp : savings) {
        int r_i = cust_route[sp.i];
        int r_j = cust_route[sp.j];
        if (r_i == r_j) continue;

        if (route_load[r_i] + route_load[r_j] > inst.Q) continue;

        auto& seq_i = routes[r_i];
        auto& seq_j = routes[r_j];

        bool i_first = (seq_i.front() == sp.i);
        bool i_last  = (seq_i.back() == sp.i);
        bool j_first = (seq_j.front() == sp.j);
        bool j_last  = (seq_j.back() == sp.j);

        if ((!i_first && !i_last) || (!j_first && !j_last)) continue;

        if (i_first && !i_last) {
            std::reverse(seq_i.begin(), seq_i.end());
        }
        if (j_last && !j_first) {
            std::reverse(seq_j.begin(), seq_j.end());
        }

        seq_i.insert(seq_i.end(), seq_j.begin(), seq_j.end());
        route_load[r_i] += route_load[r_j];
        for (int c : seq_j) {
            cust_route[c] = r_i;
        }
        seq_j.clear();
        route_load[r_j] = 0;
    }

    Solution sol;
    sol.algorithm_name = "Clarke-Wright";
    for (int r = 1; r <= n; ++r) {
        if (!routes[r].empty()) {
            Route rt;
            rt.customers = std::move(routes[r]);
            sol.routes.push_back(std::move(rt));
        }
    }
    sol.evaluate(inst);

    auto t1 = std::chrono::high_resolution_clock::now();
    sol.elapsed_seconds = std::chrono::duration<double>(t1 - t0).count();
    return sol;
}

}
