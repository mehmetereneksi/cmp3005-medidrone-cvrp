#include "clarke_wright.hpp"
#include "exact_solver.hpp"
#include "experiments.hpp"
#include "ga.hpp"
#include "instance.hpp"
#include "solution.hpp"
#include "tabu_search.hpp"

#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char* argv[]) {
    unsigned int seed = 4932;
    std::string mode = "all";
    double budget_scale = 1.0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--demo" || arg == "--task6" || arg == "--task7" || arg == "--all") {
            mode = arg.substr(2);
        } else if (arg == "--fast") {
            budget_scale = 0.25;
        } else if (arg == "--full-budget") {
            budget_scale = 1.0;
        } else {
            try {
                seed = static_cast<unsigned int>(std::stoul(arg));
            } catch (...) {}
        }
    }

    std::filesystem::create_directories("data");
    std::filesystem::create_directories("data/benchmarks");
    std::filesystem::create_directories("data/tiny");
    std::filesystem::create_directories("plots");
    std::filesystem::create_directories("results");

    std::cout << "====================================================================================\n";
    std::cout << " CMP 3005 Term Project - MediDrone Istanbul CVRP Framework (CW + GA + Tabu Search)\n";
    std::cout << "====================================================================================\n";
    std::cout << "Team Random Seed : " << seed << " | Mode : " << mode << "\n";

    cvrp::Instance medidrone = cvrp::Instance::generate_medidrone(seed, 100, 100, 150.0, false);
    medidrone.save_csv("data/medidrone_" + std::to_string(seed) + ".csv");
    medidrone.save_vrp("data/medidrone_" + std::to_string(seed) + ".vrp");
    medidrone.save_svg("plots/medidrone_" + std::to_string(seed) + "_instance.svg", nullptr,
                       "MediDrone Istanbul Instance (Seed = " + std::to_string(seed) +
                       ", n = 100, Q = 100, K = " + std::to_string(medidrone.K) + ")");

    cvrp::Solution cw_medi = cvrp::ClarkeWright::solve(medidrone);
    cvrp::ValidationReport rep_cw = cw_medi.verify(medidrone, true);
    auto raw_cw = cw_medi.raw_routes();
    medidrone.save_svg("plots/medidrone_" + std::to_string(seed) + "_clarke_wright.svg", &raw_cw,
                       "MediDrone Clarke-Wright Baseline (Cost = " +
                       std::to_string(static_cast<int>(std::round(cw_medi.total_cost))) +
                       ", Routes = " + std::to_string(rep_cw.num_routes) +
                       ", Crossings = " + std::to_string(rep_cw.bosphorus_crossings) + ")");

    if (mode == "demo") {
        cvrp::Instance a32 = cvrp::Instance::load_vrp("data/benchmarks/A-n32-k5.vrp", 784.0);
        cvrp::Solution cw_a32 = cvrp::ClarkeWright::solve(a32);
        cvrp::GAParams gap;
        gap.time_limit_sec = 1.5;
        gap.seed = seed;
        cvrp::Solution ga_a32 = cvrp::GeneticAlgorithm::solve(a32, gap);
        cvrp::TSParams tsp;
        tsp.time_limit_sec = 1.5;
        tsp.seed = seed;
        cvrp::Solution ts_a32 = cvrp::TabuSearch::solve(a32, cw_a32, tsp);
        std::cout << "\n[Milestone 2 Demo on A-n32-k5 (BKS = 784)]\n"
                  << "  Clarke-Wright : " << cw_a32.total_cost << "\n"
                  << "  Memetic GA    : " << ga_a32.total_cost << " (" << ga_a32.verify(a32).message << ")\n"
                  << "  Tabu Search   : " << ts_a32.total_cost << " (" << ts_a32.verify(a32).message << ")\n";
        return 0;
    }

    if (mode == "task6" || mode == "all") {
        cvrp::Experiments::run_task6_complexity_study(seed);
    }

    if (mode == "task7" || mode == "all") {
        cvrp::Experiments::run_task7_full_experiments(seed, budget_scale);
    }

    std::cout << "\n====================================================================================\n";
    std::cout << " All experiments completed! CSVs saved to results/ and SVG plots saved to plots/.\n";
    std::cout << "====================================================================================\n";
    return 0;
}
