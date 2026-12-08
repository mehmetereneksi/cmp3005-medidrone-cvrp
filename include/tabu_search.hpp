#pragma once

#include "instance.hpp"
#include "solution.hpp"
#include <utility>
#include <vector>

namespace cvrp {

struct TSParams {
    int tenure_min = 8;
    int tenure_max = 18;
    double penalty_lambda = 100.0;
    bool allow_infeasible = true;
    double time_limit_sec = 5.0;
    int max_iterations = 200000;
    unsigned int seed = 4932;
};

class TabuSearch {
public:
    static Solution solve(const Instance& inst, const Solution& initial_sol,
                          const TSParams& params,
                          std::vector<std::pair<double, double>>* convergence_trace = nullptr,
                          int* iterations_run = nullptr);
};

}
