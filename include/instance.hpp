#pragma once

#include <string>
#include <vector>

namespace cvrp {

struct Node {
    int id;
    double x;
    double y;
    int demand;
    int side;
    int cluster;
};

class Instance {
public:
    std::string name;
    int n = 0;
    int K = 0;
    int Q = 0;
    double bosphorus_penalty = 0.0;
    bool round_distances = true;
    double bks = 0.0;

    std::vector<Node> nodes;
    std::vector<std::vector<double>> dist;

    Instance() = default;

    static Instance load_vrp(const std::string& filepath, double bks_val = 0.0);

    static Instance generate_medidrone(unsigned int seed = 4932, int num_customers = 100,
                                       int capacity = 100, double penalty = 150.0,
                                       bool round_dist = false);

    static Instance generate_tiny(int num_customers, unsigned int seed);

    void compute_distances();

    int total_demand() const;

    bool save_csv(const std::string& filepath) const;
    bool save_vrp(const std::string& filepath) const;

    bool save_svg(const std::string& filepath,
                  const std::vector<std::vector<int>>* routes = nullptr,
                  const std::string& title = "") const;
};

}
