#pragma once

#include "instance.hpp"
#include "solution.hpp"
#include <utility>
#include <vector>

namespace cvrp {

struct GAParams {
    int pop_size = 50;
    double crossover_rate = 0.90;
    double mutation_rate = 0.25;
    bool memetic_2opt = true;
    double time_limit_sec = 5.0;
    int max_generations = 100000;
    unsigned int seed = 4932;
};

class GeneticAlgorithm {
public:
    static Solution split_dp(const Instance& inst, const std::vector<int>& giant_tour);

    static void apply_intra_route_2opt(const Instance& inst, Solution& sol);

    static Solution solve(const Instance& inst, const GAParams& params,
                          std::vector<std::pair<double, double>>* convergence_trace = nullptr,
                          int* generations_run = nullptr);
};

}
