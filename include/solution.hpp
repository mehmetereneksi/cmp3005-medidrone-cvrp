#pragma once

#include "instance.hpp"
#include <string>
#include <vector>

namespace cvrp {

struct Route {
    std::vector<int> customers;
    int load = 0;
    double distance = 0.0;
};

struct ValidationReport {
    bool is_feasible = false;
    bool all_visited_once = false;
    bool capacity_respected = false;
    bool fleet_size_respected = false;
    bool cost_matches = false;
    int num_routes = 0;
    int bosphorus_crossings = 0;
    int routes_crossing_strait = 0;
    int mixed_side_routes = 0;
    double recomputed_cost = 0.0;
    std::string message;
};

struct Solution {
    std::vector<Route> routes;
    double total_cost = 0.0;
    double elapsed_seconds = 0.0;
    std::string algorithm_name;

    void evaluate(const Instance& inst);

    static Solution load_sol(const Instance& inst, const std::string& filepath);

    bool save_sol(const std::string& filepath) const;

    std::vector<std::vector<int>> raw_routes() const;

    ValidationReport verify(const Instance& inst, bool check_fleet_limit = true) const;
};

}
