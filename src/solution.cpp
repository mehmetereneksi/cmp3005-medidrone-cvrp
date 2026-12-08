#include "solution.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace cvrp {

Solution Solution::load_sol(const Instance& inst, const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        throw std::runtime_error("Cannot open SOL file: " + filepath);
    }

    Solution sol;
    sol.algorithm_name = "BKS";
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        auto colon_pos = line.find(':');
        if (line.rfind("Route", 0) == 0 && colon_pos != std::string::npos) {
            std::stringstream ss(line.substr(colon_pos + 1));
            Route rt;
            int cust;
            while (ss >> cust) {
                if (cust >= 1 && cust <= inst.n) {
                    rt.customers.push_back(cust);
                }
            }
            if (!rt.customers.empty()) {
                sol.routes.push_back(std::move(rt));
            }
        }
    }
    sol.evaluate(inst);
    return sol;
}

bool Solution::save_sol(const std::string& filepath) const {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;
    int r_idx = 1;
    for (const auto& rt : routes) {
        if (rt.customers.empty()) continue;
        out << "Route #" << r_idx++ << ":";
        for (int c : rt.customers) {
            out << " " << c;
        }
        out << "\n";
    }
    out << "Cost " << std::fixed << std::setprecision(2) << total_cost << "\n";
    return true;
}

void Solution::evaluate(const Instance& inst) {
    total_cost = 0.0;
    for (auto& rt : routes) {
        rt.load = 0;
        rt.distance = 0.0;
        if (rt.customers.empty()) continue;

        int prev = 0;
        for (int c : rt.customers) {
            rt.load += inst.nodes[c].demand;
            rt.distance += inst.dist[prev][c];
            prev = c;
        }
        rt.distance += inst.dist[prev][0];
        total_cost += rt.distance;
    }
}

std::vector<std::vector<int>> Solution::raw_routes() const {
    std::vector<std::vector<int>> res;
    for (const auto& rt : routes) {
        if (!rt.customers.empty()) {
            res.push_back(rt.customers);
        }
    }
    return res;
}

ValidationReport Solution::verify(const Instance& inst, bool check_fleet_limit) const {
    ValidationReport rep;
    std::vector<int> visit_count(inst.n + 1, 0);
    rep.capacity_respected = true;
    rep.recomputed_cost = 0.0;
    rep.num_routes = 0;
    rep.bosphorus_crossings = 0;
    rep.routes_crossing_strait = 0;
    rep.mixed_side_routes = 0;

    std::ostringstream err;

    for (size_t r = 0; r < routes.size(); ++r) {
        const auto& rt = routes[r];
        if (rt.customers.empty()) continue;
        rep.num_routes++;

        int route_load = 0;
        double route_dist = 0.0;
        int prev = 0;
        int route_crossings = 0;
        bool has_euro = false;
        bool has_asia = false;

        for (int c : rt.customers) {
            if (c < 1 || c > inst.n) {
                err << "Invalid customer ID " << c << " in route " << r << "; ";
                continue;
            }
            visit_count[c]++;
            route_load += inst.nodes[c].demand;
            route_dist += inst.dist[prev][c];
            if (inst.nodes[c].side == 0) has_euro = true;
            else has_asia = true;
            if (inst.nodes[prev].side != inst.nodes[c].side) {
                rep.bosphorus_crossings++;
                route_crossings++;
            }
            prev = c;
        }
        route_dist += inst.dist[prev][0];
        if (inst.nodes[prev].side != inst.nodes[0].side) {
            rep.bosphorus_crossings++;
            route_crossings++;
        }
        if (route_crossings > 0) {
            rep.routes_crossing_strait++;
        }
        if (has_euro && has_asia) {
            rep.mixed_side_routes++;
        }

        if (route_load > inst.Q) {
            rep.capacity_respected = false;
            err << "Route " << r << " exceeds capacity (" << route_load << " > " << inst.Q << "); ";
        }
        rep.recomputed_cost += route_dist;
    }

    rep.all_visited_once = true;
    for (int i = 1; i <= inst.n; ++i) {
        if (visit_count[i] != 1) {
            rep.all_visited_once = false;
            err << "Customer " << i << " visited " << visit_count[i] << " times; ";
        }
    }

    rep.fleet_size_respected = (!check_fleet_limit) || (rep.num_routes <= inst.K);
    if (!rep.fleet_size_respected) {
        err << "Number of routes (" << rep.num_routes << ") exceeds fleet size K=" << inst.K << "; ";
    }

    rep.cost_matches = (std::abs(rep.recomputed_cost - total_cost) < 1e-4);
    if (!rep.cost_matches) {
        err << "Reported cost (" << total_cost << ") != recomputed cost (" << rep.recomputed_cost << "); ";
    }

    rep.is_feasible = rep.all_visited_once && rep.capacity_respected && rep.fleet_size_respected && rep.cost_matches;
    rep.message = rep.is_feasible ? "FEASIBLE (All checks passed)" : ("INFEASIBLE: " + err.str());
    return rep;
}

}
