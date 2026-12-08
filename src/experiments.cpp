#include "experiments.hpp"
#include "clarke_wright.hpp"
#include "exact_solver.hpp"
#include "ga.hpp"
#include "instance.hpp"
#include "plotter.hpp"
#include "solution.hpp"
#include "tabu_search.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

namespace cvrp {

namespace {

double compute_loglog_slope(const std::vector<std::pair<double, double>>& pts, size_t start_idx = 0) {
    if (pts.size() <= start_idx + 1) return 0.0;
    int m = static_cast<int>(pts.size() - start_idx);
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    for (size_t idx = start_idx; idx < pts.size(); ++idx) {
        double lx = std::log10(std::max(pts[idx].first, 1e-12));
        double ly = std::log10(std::max(pts[idx].second, 1e-12));
        sum_x += lx;
        sum_y += ly;
        sum_xx += lx * lx;
        sum_xy += lx * ly;
    }
    double denom = m * sum_xx - sum_x * sum_x;
    if (std::abs(denom) < 1e-12) return 0.0;
    return (m * sum_xy - sum_x * sum_y) / denom;
}

double measure_naive_full_eval_ts_step_ms(const Instance& inst, const Solution& sol) {
    auto t0 = std::chrono::high_resolution_clock::now();
    volatile double sink = 0.0;
    int num_r = static_cast<int>(sol.routes.size());

    for (int r1 = 0; r1 < num_r; ++r1) {
        const auto& seq1 = sol.routes[r1].customers;
        for (size_t i1 = 0; i1 < seq1.size(); ++i1) {
            for (int r2 = 0; r2 < num_r; ++r2) {
                if (r1 == r2) continue;
                const auto& seq2 = sol.routes[r2].customers;
                for (size_t i2 = 0; i2 <= seq2.size(); ++i2) {
                    double total_d = 0.0;
                    for (int r = 0; r < num_r; ++r) {
                        int prev = 0;
                        for (int c : sol.routes[r].customers) {
                            total_d += inst.dist[prev][c];
                            prev = c;
                        }
                        total_d += inst.dist[prev][0];
                    }
                    sink += total_d * 1e-9;
                }
            }
        }
    }
    (void)sink;
    auto t1 = std::chrono::high_resolution_clock::now();
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

struct WilcoxonResult {
    double w_stat = 0.0;
    double p_value = 1.0;
    int non_zero_pairs = 0;
    std::string winner = "Tie";
};

WilcoxonResult wilcoxon_signed_rank(const std::vector<double>& x, const std::vector<double>& y) {
    struct DiffItem {
        double abs_d;
        int sign;
        double rank;
    };
    std::vector<DiffItem> diffs;
    for (size_t i = 0; i < x.size() && i < y.size(); ++i) {
        double d = x[i] - y[i];
        if (std::abs(d) > 1e-6) {
            diffs.push_back({std::abs(d), (d > 0.0 ? 1 : -1), 0.0});
        }
    }

    WilcoxonResult res;
    res.non_zero_pairs = static_cast<int>(diffs.size());
    if (diffs.empty()) return res;

    std::sort(diffs.begin(), diffs.end(), [](const DiffItem& a, const DiffItem& b) {
        return a.abs_d < b.abs_d;
    });

    size_t i = 0;
    while (i < diffs.size()) {
        size_t j = i;
        while (j + 1 < diffs.size() && std::abs(diffs[j + 1].abs_d - diffs[i].abs_d) < 1e-6) {
            j++;
        }
        double avg_rank = 0.5 * (static_cast<double>(i + 1) + static_cast<double>(j + 1));
        for (size_t k = i; k <= j; ++k) {
            diffs[k].rank = avg_rank;
        }
        i = j + 1;
    }

    double w_plus = 0.0;
    double w_minus = 0.0;
    for (const auto& item : diffs) {
        if (item.sign > 0) w_plus += item.rank;
        else w_minus += item.rank;
    }

    res.w_stat = std::min(w_plus, w_minus);
    double n_eff = static_cast<double>(diffs.size());
    double mean_w = n_eff * (n_eff + 1.0) / 4.0;
    double var_w = n_eff * (n_eff + 1.0) * (2.0 * n_eff + 1.0) / 24.0;
    if (var_w > 0.0) {
        double z = (std::abs(res.w_stat - mean_w) - 0.5) / std::sqrt(var_w);
        res.p_value = std::erfc(std::max(0.0, z) / std::sqrt(2.0));
    }
    if (w_minus > w_plus) res.winner = (res.p_value < 0.05) ? "GA (p<0.05)" : "GA (ns)";
    else if (w_plus > w_minus) res.winner = (res.p_value < 0.05) ? "TS (p<0.05)" : "TS (ns)";
    return res;
}

}

void Experiments::run_task6_complexity_study(unsigned int seed) {
    std::filesystem::create_directories("results");
    std::filesystem::create_directories("plots");

    std::cout << "\n====================================================================================\n";
    std::cout << " [Task 6] Empirical Complexity Analysis & Delta Evaluation Speedup (Log-Log Study)\n";
    std::cout << "====================================================================================\n";

    {
        Instance warm = Instance::generate_medidrone(seed, 120, 100, 150.0, false);
        warm.K = 120;
        std::vector<int> wp(120);
        std::iota(wp.begin(), wp.end(), 1);
        volatile double wsum = 0.0;
        for (int r = 0; r < 1500; ++r) {
            std::swap(wp[r % 120], wp[(r * 13 + 5) % 120]);
            Solution s = GeneticAlgorithm::split_dp(warm, wp);
            wsum += s.total_cost * 1e-9;
        }
        (void)wsum;
    }

    std::vector<int> sizes = {50, 100, 150, 200, 300, 400, 600};
    DataSeries s_split{"Pure GA Step (Split DP, O(n*L))", "#16a34a", {}, false};
    DataSeries s_memetic{"Memetic GA Step (Split+LS, O(n^2))", "#2563eb", {}, false};
    DataSeries s_ts_delta{"TS Iter w/ O(1) Delta Eval (O(n^2))", "#dc2626", {}, false};
    DataSeries s_ts_naive{"TS Iter w/ Naive O(n) Eval (O(n^3))", "#9333ea", {}, true};

    std::ofstream csv("results/task6_complexity_scaling.csv");
    csv << "n,pure_ga_ms,memetic_ga_ms,ts_delta_ms,ts_naive_ms,delta_speedup_factor\n";

    std::cout << std::left << std::setw(8) << "Size(n)"
              << std::right << std::setw(15) << "PureGA(ms)"
              << std::setw(16) << "MemeticGA(ms)"
              << std::setw(16) << "TS_Delta(ms)"
              << std::setw(16) << "TS_Naive(ms)"
              << std::setw(15) << "Speedup(x)\n";
    std::cout << "------------------------------------------------------------------------------------\n";

    for (int n : sizes) {
        Instance inst = Instance::generate_medidrone(seed + n, n, 100, 150.0, false);
        Solution cw = ClarkeWright::solve(inst);
        inst.K = static_cast<int>(cw.routes.size());

        Instance split_inst = inst;
        split_inst.K = n;
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 1);
        std::mt19937 rng(seed);
        int reps_split = (n <= 200) ? 5000 : 2000;
        volatile double split_sink = 0.0;
        auto t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < reps_split; ++r) {
            std::swap(perm[r % n], perm[(r * 7 + 3) % n]);
            Solution s = GeneticAlgorithm::split_dp(split_inst, perm);
            split_sink += s.total_cost * 1e-9;
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        (void)split_sink;
        double pure_ga_ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / reps_split;

        int reps_mem = (n <= 200) ? 40 : 12;
        t0 = std::chrono::high_resolution_clock::now();
        for (int r = 0; r < reps_mem; ++r) {
            std::shuffle(perm.begin(), perm.end(), rng);
            Solution s = GeneticAlgorithm::split_dp(split_inst, perm);
            GeneticAlgorithm::apply_intra_route_2opt(split_inst, s);
        }
        t1 = std::chrono::high_resolution_clock::now();
        double mem_ga_ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / reps_mem;

        TSParams tsp;
        tsp.max_iterations = (n <= 200) ? 40 : 12;
        tsp.time_limit_sec = 30.0;
        tsp.seed = seed;
        int iters_done = 0;
        t0 = std::chrono::high_resolution_clock::now();
        TabuSearch::solve(inst, cw, tsp, nullptr, &iters_done);
        t1 = std::chrono::high_resolution_clock::now();
        double ts_delta_ms = std::chrono::duration<double, std::milli>(t1 - t0).count() / std::max(1, iters_done);

        double ts_naive_ms = measure_naive_full_eval_ts_step_ms(inst, cw);
        double speedup = ts_naive_ms / std::max(1e-6, ts_delta_ms);

        s_split.points.push_back({static_cast<double>(n), pure_ga_ms});
        s_memetic.points.push_back({static_cast<double>(n), mem_ga_ms});
        s_ts_delta.points.push_back({static_cast<double>(n), ts_delta_ms});
        s_ts_naive.points.push_back({static_cast<double>(n), ts_naive_ms});

        csv << n << "," << std::fixed << std::setprecision(5)
            << pure_ga_ms << "," << mem_ga_ms << "," << ts_delta_ms << ","
            << ts_naive_ms << "," << std::setprecision(1) << speedup << "\n";

        std::cout << std::left << std::setw(8) << n
                  << std::right << std::fixed << std::setprecision(4)
                  << std::setw(15) << pure_ga_ms
                  << std::setw(16) << mem_ga_ms
                  << std::setw(16) << ts_delta_ms
                  << std::setw(16) << ts_naive_ms
                  << std::setprecision(1) << std::setw(14) << speedup << "x\n";
    }

    double slope_split_all = compute_loglog_slope(s_split.points, 0);
    double slope_mem_all = compute_loglog_slope(s_memetic.points, 0);
    double slope_ts_delta_all = compute_loglog_slope(s_ts_delta.points, 0);
    double slope_ts_naive_all = compute_loglog_slope(s_ts_naive.points, 0);

    double slope_split_asym = compute_loglog_slope(s_split.points, 2);
    double slope_mem_asym = compute_loglog_slope(s_memetic.points, 2);
    double slope_ts_delta_asym = compute_loglog_slope(s_ts_delta.points, 2);
    double slope_ts_naive_asym = compute_loglog_slope(s_ts_naive.points, 2);

    std::cout << "------------------------------------------------------------------------------------\n";
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Empirical Log-Log Slopes (OLS Beta: full [50..600] / asymptotic [150..600]):\n";
    std::cout << "  - Pure GA (Split DP)          : Beta = " << slope_split_all << " / " << slope_split_asym << " (Theoretical: O(n*L) ~ 1.00)\n";
    std::cout << "  - Memetic GA (Split + LS)     : Beta = " << slope_mem_all << " / " << slope_mem_asym << " (Theoretical: O(n^2) ~ 2.00)\n";
    std::cout << "  - Tabu Search (O(1) Delta)    : Beta = " << slope_ts_delta_all << " / " << slope_ts_delta_asym << " (Theoretical: O(n^2) ~ 2.00)\n";
    std::cout << "  - Tabu Search (Naive O(n))    : Beta = " << slope_ts_naive_all << " / " << slope_ts_naive_asym << " (Theoretical: O(n^3) ~ 3.00)\n";

    Plotter::save_line_chart_svg(
        "plots/task6_loglog_complexity.svg",
        "Task 6: Empirical Time per Iteration vs. Problem Size n (Log-Log Scale)",
        "Number of Customers n (log10 scale)",
        "Time per Iteration in ms (log10 scale)",
        {s_split, s_memetic, s_ts_delta, s_ts_naive},
        true, true);
}

void Experiments::run_task7_full_experiments(unsigned int base_seed, double budget_scale) {
    std::filesystem::create_directories("results");
    std::filesystem::create_directories("plots");

    std::cout << "\n====================================================================================\n";
    std::cout << " [Task 7A] Tiny Instances (n = 7, 8, 9) - 10-Seed Optimality Verification\n";
    std::cout << "====================================================================================\n";

    std::ofstream tiny_csv("results/task7_tiny_10seeds.csv");
    tiny_csv << "instance,n,exact_opt,cw_cost,ga_best,ga_mean,ga_opt_hits,ts_best,ts_mean,ts_opt_hits\n";

    for (int tn : {7, 8, 9}) {
        unsigned int iseed = base_seed + (tn - 7);
        Instance tinst = Instance::generate_tiny(tn, iseed);
        Solution opt_sol = ExactSolver::solve(tinst);
        Solution cw_sol = ClarkeWright::solve(tinst);

        int ga_hits = 0, ts_hits = 0;
        double ga_sum = 0.0, ts_sum = 0.0;
        double ga_best = 1e18, ts_best = 1e18;

        for (int s = 0; s < 10; ++s) {
            unsigned int run_seed = base_seed + s * 17;
            GAParams gap;
            gap.pop_size = 30;
            gap.time_limit_sec = 0.10;
            gap.max_generations = 1000000;
            gap.seed = run_seed;
            Solution ga_s = GeneticAlgorithm::solve(tinst, gap);
            ga_sum += ga_s.total_cost;
            ga_best = std::min(ga_best, ga_s.total_cost);
            if (std::abs(ga_s.total_cost - opt_sol.total_cost) < 1e-3) ga_hits++;

            TSParams tsp;
            tsp.time_limit_sec = 0.10;
            tsp.max_iterations = 1000000;
            tsp.seed = run_seed;
            Solution ts_s = TabuSearch::solve(tinst, cw_sol, tsp);
            ts_sum += ts_s.total_cost;
            ts_best = std::min(ts_best, ts_s.total_cost);
            if (std::abs(ts_s.total_cost - opt_sol.total_cost) < 1e-3) ts_hits++;
        }

        tiny_csv << tinst.name << "," << tn << "," << std::fixed << std::setprecision(2)
                 << opt_sol.total_cost << "," << cw_sol.total_cost << ","
                 << ga_best << "," << (ga_sum / 10.0) << "," << ga_hits << "/10,"
                 << ts_best << "," << (ts_sum / 10.0) << "," << ts_hits << "/10\n";

        std::cout << std::left << std::setw(18) << tinst.name
                  << " | Exact Opt: " << std::fixed << std::setprecision(2) << opt_sol.total_cost
                  << " | GA Hits: " << ga_hits << "/10 (Mean=" << (ga_sum / 10.0) << ")"
                  << " | TS Hits: " << ts_hits << "/10 (Mean=" << (ts_sum / 10.0) << ")\n";
    }

    std::cout << "\n====================================================================================\n";
    std::cout << " [Task 7B] 10-Seed Benchmark Protocol (Equal Budgets, Runtime, Gaps & Wilcoxon Test)\n";
    std::cout << "====================================================================================\n";
    std::cout << std::left << std::setw(24) << "Instance"
              << std::right << std::setw(6) << "Budg"
              << std::setw(8) << "Ref"
              << std::setw(8) << "CW"
              << std::setw(9) << "GA_Best"
              << std::setw(9) << "GA_Mean"
              << std::setw(7) << "GA_Gap"
              << std::setw(9) << "TS_Best"
              << std::setw(9) << "TS_Mean"
              << std::setw(7) << "TS_Gap"
              << "  Wilcoxon\n";
    std::cout << "------------------------------------------------------------------------------------\n";

    struct BenchSpec {
        std::string name;
        Instance inst;
        bool has_bks;
        double bks;
        double time_budget;
    };

    std::vector<BenchSpec> suite;
    suite.push_back({"A-n32-k5", Instance::load_vrp("data/benchmarks/A-n32-k5.vrp", 784.0), true, 784.0, 1.0 * budget_scale});
    suite.push_back({"A-n45-k6", Instance::load_vrp("data/benchmarks/A-n45-k6.vrp", 944.0), true, 944.0, 1.0 * budget_scale});
    suite.push_back({"A-n60-k9", Instance::load_vrp("data/benchmarks/A-n60-k9.vrp", 1354.0), true, 1354.0, 2.0 * budget_scale});
    suite.push_back({"A-n80-k10", Instance::load_vrp("data/benchmarks/A-n80-k10.vrp", 1763.0), true, 1763.0, 2.0 * budget_scale});

    Instance medi = Instance::generate_medidrone(base_seed, 100, 100, 150.0, false);
    suite.push_back({medi.name, medi, false, 0.0, 2.0 * budget_scale});

    std::ofstream raw_csv("results/task7_raw_runs.csv");
    raw_csv << "instance,algorithm,seed,cost,routes,routes_crossing_strait,mixed_side_routes,edge_crossings,gap_pct,time_sec,iterations,feasible\n";

    std::ofstream sum_csv("results/task7_summary_table.csv");
    sum_csv << "instance,n,K,budget_s,ref_type,ref_cost,cw_cost,cw_gap_pct,"
            << "ga_best,ga_mean,ga_std,ga_best_gap_pct,ga_mean_gap_pct,ga_mean_time_s,"
            << "ts_best,ts_mean,ts_std,ts_best_gap_pct,ts_mean_gap_pct,ts_mean_time_s,"
            << "wilcoxon_W,wilcoxon_p,winner\n";

    std::ofstream conv_csv("results/task7_convergence_traces.csv");
    conv_csv << "instance,algorithm,time_sec,best_cost\n";

    struct RawRunRow {
        std::string algo;
        unsigned int seed;
        double cost;
        ValidationReport rep;
        double elapsed;
        int iters;
    };

    for (const auto& bspec : suite) {
        const Instance& inst = bspec.inst;
        Solution cw_sol = ClarkeWright::solve(inst);

        std::vector<double> ga_costs, ts_costs;
        std::vector<double> ga_times, ts_times;
        std::vector<RawRunRow> buffered_rows;
        Solution best_ga_sol, best_ts_sol;
        best_ga_sol.total_cost = 1e18;
        best_ts_sol.total_cost = 1e18;

        std::vector<std::pair<double, double>> trace_ga, trace_ts;

        for (int s = 0; s < 10; ++s) {
            unsigned int rseed = base_seed + s;

            GAParams gap;
            gap.pop_size = 45;
            gap.crossover_rate = 0.90;
            gap.mutation_rate = 0.25;
            gap.memetic_2opt = true;
            gap.time_limit_sec = bspec.time_budget;
            gap.max_generations = 10000000;
            gap.seed = rseed;
            int ga_gens = 0;
            std::vector<std::pair<double, double>>* ga_tr_ptr = (s == 0) ? &trace_ga : nullptr;
            Solution ga_s = GeneticAlgorithm::solve(inst, gap, ga_tr_ptr, &ga_gens);
            ValidationReport ga_rep = ga_s.verify(inst, true);

            ga_costs.push_back(ga_s.total_cost);
            ga_times.push_back(ga_s.elapsed_seconds);
            if (ga_s.total_cost < best_ga_sol.total_cost) best_ga_sol = ga_s;
            buffered_rows.push_back({"Memetic-GA", rseed, ga_s.total_cost, ga_rep, ga_s.elapsed_seconds, ga_gens});

            TSParams tsp;
            tsp.tenure_min = 8;
            tsp.tenure_max = 18;
            tsp.penalty_lambda = 100.0;
            tsp.allow_infeasible = true;
            tsp.time_limit_sec = bspec.time_budget;
            tsp.max_iterations = 10000000;
            tsp.seed = rseed;
            int ts_iters = 0;
            std::vector<std::pair<double, double>>* ts_tr_ptr = (s == 0) ? &trace_ts : nullptr;
            Solution ts_s = TabuSearch::solve(inst, cw_sol, tsp, ts_tr_ptr, &ts_iters);
            ValidationReport ts_rep = ts_s.verify(inst, true);

            ts_costs.push_back(ts_s.total_cost);
            ts_times.push_back(ts_s.elapsed_seconds);
            if (ts_s.total_cost < best_ts_sol.total_cost) best_ts_sol = ts_s;
            buffered_rows.push_back({"Tabu-Search", rseed, ts_s.total_cost, ts_rep, ts_s.elapsed_seconds, ts_iters});
        }

        auto calc_stats = [](const std::vector<double>& v) {
            double best = *std::min_element(v.begin(), v.end());
            double mean = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
            double sq = 0.0;
            for (double x : v) sq += (x - mean) * (x - mean);
            double sd = std::sqrt(sq / v.size());
            return std::make_tuple(best, mean, sd);
        };

        auto [ga_best, ga_mean, ga_sd] = calc_stats(ga_costs);
        auto [ts_best, ts_mean, ts_sd] = calc_stats(ts_costs);
        double ga_t_mean = std::accumulate(ga_times.begin(), ga_times.end(), 0.0) / ga_times.size();
        double ts_t_mean = std::accumulate(ts_times.begin(), ts_times.end(), 0.0) / ts_times.size();

        double ref_cost = bspec.has_bks ? bspec.bks : std::min(ga_best, ts_best);
        std::string ref_type = bspec.has_bks ? "BKS" : "BestFound";

        for (const auto& row : buffered_rows) {
            raw_csv << bspec.name << "," << row.algo << "," << row.seed << ","
                    << std::fixed << std::setprecision(2) << row.cost << ","
                    << row.rep.num_routes << "," << row.rep.routes_crossing_strait << ","
                    << row.rep.mixed_side_routes << "," << row.rep.bosphorus_crossings << ","
                    << (100.0 * (row.cost - ref_cost) / ref_cost) << ","
                    << std::setprecision(4) << row.elapsed << ","
                    << row.iters << "," << (row.rep.is_feasible ? "YES" : "NO") << "\n";
        }

        double cw_gap = 100.0 * (cw_sol.total_cost - ref_cost) / ref_cost;
        double ga_best_gap = 100.0 * (ga_best - ref_cost) / ref_cost;
        double ga_mean_gap = 100.0 * (ga_mean - ref_cost) / ref_cost;
        double ts_best_gap = 100.0 * (ts_best - ref_cost) / ref_cost;
        double ts_mean_gap = 100.0 * (ts_mean - ref_cost) / ref_cost;

        WilcoxonResult wil = wilcoxon_signed_rank(ga_costs, ts_costs);

        sum_csv << bspec.name << "," << inst.n << "," << inst.K << ","
                << std::fixed << std::setprecision(2) << bspec.time_budget << ","
                << ref_type << "," << ref_cost << "," << cw_sol.total_cost << "," << cw_gap << ","
                << ga_best << "," << ga_mean << "," << ga_sd << "," << ga_best_gap << "," << ga_mean_gap << "," << ga_t_mean << ","
                << ts_best << "," << ts_mean << "," << ts_sd << "," << ts_best_gap << "," << ts_mean_gap << "," << ts_t_mean << ","
                << wil.w_stat << "," << std::setprecision(4) << wil.p_value << "," << wil.winner << "\n";

        std::cout << std::left << std::setw(24) << bspec.name
                  << std::right << std::fixed << std::setprecision(1)
                  << std::setw(5) << bspec.time_budget << "s"
                  << std::setw(8) << ref_cost
                  << std::setw(8) << cw_sol.total_cost
                  << std::setw(9) << ga_best
                  << std::setw(9) << ga_mean
                  << std::setprecision(2) << std::setw(6) << ga_best_gap << "%"
                  << std::setprecision(1) << std::setw(9) << ts_best
                  << std::setw(9) << ts_mean
                  << std::setprecision(2) << std::setw(6) << ts_best_gap << "%"
                  << "  " << wil.winner << " (W=" << std::setprecision(1) << wil.w_stat
                  << ", p=" << std::setprecision(4) << wil.p_value << ")\n";

        for (const auto& [t, c] : trace_ga) {
            conv_csv << bspec.name << ",Memetic-GA," << t << "," << c << "\n";
        }
        for (const auto& [t, c] : trace_ts) {
            conv_csv << bspec.name << ",Tabu-Search," << t << "," << c << "\n";
        }

        if (bspec.name == "A-n45-k6" || bspec.name == "A-n60-k9" || bspec.name == medi.name) {
            std::string safe_name = bspec.name;
            std::replace(safe_name.begin(), safe_name.end(), '-', '_');
            std::string rlabel = bspec.has_bks
                ? ("BKS = " + std::to_string(static_cast<int>(std::round(ref_cost))))
                : ("Best Found = " + std::to_string(static_cast<int>(std::round(ref_cost))));
            Plotter::save_line_chart_svg(
                "plots/task7_convergence_" + safe_name + ".svg",
                "Convergence Curve on " + bspec.name + " (Equal Budget = " +
                std::to_string(static_cast<int>(bspec.time_budget)) + "s)",
                "Wall-Clock Time (seconds)",
                "Best Solution Cost (Distance)",
                {
                    {"Memetic GA (Giant Tour + Split DP)", "#2563eb", trace_ga, false},
                    {"Tabu Search (O(1) Delta Eval)", "#dc2626", trace_ts, false}
                },
                false, false, ref_cost, rlabel);
        }

        if (bspec.name == medi.name) {
            auto r_ga = best_ga_sol.raw_routes();
            auto r_ts = best_ts_sol.raw_routes();
            ValidationReport v_ga = best_ga_sol.verify(inst, true);
            ValidationReport v_ts = best_ts_sol.verify(inst, true);

            inst.save_svg("plots/medidrone_" + std::to_string(base_seed) + "_ga.svg", &r_ga,
                          "MediDrone Best Memetic GA (Cost = " +
                          std::to_string(static_cast<int>(std::round(best_ga_sol.total_cost))) +
                          ", Routes = " + std::to_string(v_ga.num_routes) +
                          ", Crossing Rts = " + std::to_string(v_ga.routes_crossing_strait) +
                          ", Mixed = " + std::to_string(v_ga.mixed_side_routes) + ")");
            inst.save_svg("plots/medidrone_" + std::to_string(base_seed) + "_ts.svg", &r_ts,
                          "MediDrone Best Tabu Search (Cost = " +
                          std::to_string(static_cast<int>(std::round(best_ts_sol.total_cost))) +
                          ", Routes = " + std::to_string(v_ts.num_routes) +
                          ", Crossing Rts = " + std::to_string(v_ts.routes_crossing_strait) +
                          ", Mixed = " + std::to_string(v_ts.mixed_side_routes) + ")");
        }
    }

    std::cout << "\n====================================================================================\n";
    std::cout << " [Task 7D] Bosphorus Crossing Penalty Impact (P = 0 vs P = 150 on MediDrone)\n";
    std::cout << "====================================================================================\n";

    Instance medi_p0 = Instance::generate_medidrone(base_seed, 100, 100, 0.0, false);
    Solution cw_p0 = ClarkeWright::solve(medi_p0);
    GAParams gap_bosp;
    gap_bosp.pop_size = 45;
    gap_bosp.time_limit_sec = 2.0 * budget_scale;
    gap_bosp.max_generations = 10000000;
    gap_bosp.seed = base_seed;
    TSParams tsp_bosp;
    tsp_bosp.time_limit_sec = 2.0 * budget_scale;
    tsp_bosp.max_iterations = 10000000;
    tsp_bosp.seed = base_seed;

    Solution ga_p0 = GeneticAlgorithm::solve(medi_p0, gap_bosp);
    Solution ts_p0 = TabuSearch::solve(medi_p0, cw_p0, tsp_bosp);
    ValidationReport rep_cw_p0 = cw_p0.verify(medi_p0, true);
    ValidationReport rep_ga_p0 = ga_p0.verify(medi_p0, true);
    ValidationReport rep_ts_p0 = ts_p0.verify(medi_p0, true);

    Solution cw_p150 = ClarkeWright::solve(medi);
    Solution ga_p150 = GeneticAlgorithm::solve(medi, gap_bosp);
    Solution ts_p150 = TabuSearch::solve(medi, cw_p150, tsp_bosp);
    ValidationReport rep_cw_p150 = cw_p150.verify(medi, true);
    ValidationReport rep_ga_p150 = ga_p150.verify(medi, true);
    ValidationReport rep_ts_p150 = ts_p150.verify(medi, true);

    auto raw_ga_p0 = ga_p0.raw_routes();
    medi_p0.save_svg("plots/medidrone_" + std::to_string(base_seed) + "_P0_routes.svg", &raw_ga_p0,
                     "MediDrone Without Penalty P=0 (Cost = " +
                     std::to_string(static_cast<int>(std::round(ga_p0.total_cost))) +
                     ", Crossing Rts = " + std::to_string(rep_ga_p0.routes_crossing_strait) +
                     ", Mixed Rts = " + std::to_string(rep_ga_p0.mixed_side_routes) + ")");

    std::ofstream bosp_csv("results/task7_bosphorus_study.csv");
    bosp_csv << "penalty_P,algorithm,total_cost,euclidean_only_cost,routes,routes_crossing_strait,mixed_side_routes,edge_crossings\n";

    auto write_bosp_row = [&](double p, const std::string& alg, const Solution& sol, const ValidationReport& rep) {
        double euc = sol.total_cost - p * rep.bosphorus_crossings;
        bosp_csv << static_cast<int>(p) << "," << alg << "," << std::fixed << std::setprecision(2)
                 << sol.total_cost << "," << euc << "," << rep.num_routes << ","
                 << rep.routes_crossing_strait << "," << rep.mixed_side_routes << ","
                 << rep.bosphorus_crossings << "\n";
        std::cout << "  P=" << std::setw(3) << static_cast<int>(p) << " | " << std::left << std::setw(14) << alg
                  << " | Total=" << std::right << std::setw(8) << std::fixed << std::setprecision(1) << sol.total_cost
                  << " | Euc=" << std::setw(8) << euc
                  << " | Routes=" << std::setw(2) << rep.num_routes
                  << " | CrossingRts=" << std::setw(2) << rep.routes_crossing_strait
                  << " | MixedRts=" << std::setw(2) << rep.mixed_side_routes
                  << " | EdgeCross=" << std::setw(2) << rep.bosphorus_crossings << "\n";
    };

    write_bosp_row(0, "Clarke-Wright", cw_p0, rep_cw_p0);
    write_bosp_row(0, "Memetic-GA", ga_p0, rep_ga_p0);
    write_bosp_row(0, "Tabu-Search", ts_p0, rep_ts_p0);
    write_bosp_row(150, "Clarke-Wright", cw_p150, rep_cw_p150);
    write_bosp_row(150, "Memetic-GA", ga_p150, rep_ga_p150);
    write_bosp_row(150, "Tabu-Search", ts_p150, rep_ts_p150);

    std::cout << "\n====================================================================================\n";
    std::cout << " [Task 7E] Parameter Sensitivity Study on A-n60-k9 (BKS = 1354, 5 seeds each)\n";
    std::cout << "====================================================================================\n";

    Instance a60 = Instance::load_vrp("data/benchmarks/A-n60-k9.vrp", 1354.0);
    Solution cw_a60 = ClarkeWright::solve(a60);

    std::ofstream sens_csv("results/task7_parameter_sensitivity.csv");
    sens_csv << "parameter_type,param_value,mean_cost,best_cost,std_cost,mean_gap_pct\n";

    DataSeries s_tenure{"TS: Tabu Tenure vs Mean Gap (%)", "#dc2626", {}, false};
    std::vector<int> tenures = {3, 6, 12, 20, 35, 55};
    for (int t_val : tenures) {
        std::vector<double> vals;
        for (int s = 0; s < 5; ++s) {
            TSParams tsp;
            tsp.tenure_min = std::max(1, t_val - 2);
            tsp.tenure_max = t_val + 2;
            tsp.time_limit_sec = 0.8 * budget_scale;
            tsp.max_iterations = 10000000;
            tsp.seed = base_seed + s;
            Solution sol = TabuSearch::solve(a60, cw_a60, tsp);
            vals.push_back(sol.total_cost);
        }
        double mean_c = std::accumulate(vals.begin(), vals.end(), 0.0) / vals.size();
        double best_c = *std::min_element(vals.begin(), vals.end());
        double sq = 0.0;
        for (double v : vals) sq += (v - mean_c) * (v - mean_c);
        double sd = std::sqrt(sq / vals.size());
        double mean_gap = 100.0 * (mean_c - 1354.0) / 1354.0;
        s_tenure.points.push_back({static_cast<double>(t_val), mean_gap});
        sens_csv << "tabu_tenure," << t_val << "," << std::fixed << std::setprecision(2)
                 << mean_c << "," << best_c << "," << sd << "," << mean_gap << "\n";
        std::cout << "  [TS Tenure = " << std::setw(2) << t_val << "] Mean="
                  << std::fixed << std::setprecision(1) << mean_c
                  << " (SD=" << sd << ", Best=" << best_c << ") | Mean Gap = "
                  << std::setprecision(2) << mean_gap << "%\n";
    }

    DataSeries s_mut{"Memetic GA: Mutation Rate vs Mean Gap (%)", "#2563eb", {}, false};
    std::vector<double> mut_rates = {0.0, 0.05, 0.15, 0.25, 0.45, 0.70};
    for (double mr : mut_rates) {
        std::vector<double> vals;
        for (int s = 0; s < 5; ++s) {
            GAParams gap;
            gap.pop_size = 45;
            gap.crossover_rate = 0.90;
            gap.mutation_rate = mr;
            gap.memetic_2opt = true;
            gap.time_limit_sec = 0.8 * budget_scale;
            gap.max_generations = 10000000;
            gap.seed = base_seed + s;
            Solution sol = GeneticAlgorithm::solve(a60, gap);
            vals.push_back(sol.total_cost);
        }
        double mean_c = std::accumulate(vals.begin(), vals.end(), 0.0) / vals.size();
        double best_c = *std::min_element(vals.begin(), vals.end());
        double sq = 0.0;
        for (double v : vals) sq += (v - mean_c) * (v - mean_c);
        double sd = std::sqrt(sq / vals.size());
        double mean_gap = 100.0 * (mean_c - 1354.0) / 1354.0;
        s_mut.points.push_back({mr, mean_gap});
        sens_csv << "ga_mutation_rate," << mr << "," << std::fixed << std::setprecision(2)
                 << mean_c << "," << best_c << "," << sd << "," << mean_gap << "\n";
        std::cout << "  [GA MutRate = " << std::setw(4) << std::setprecision(2) << mr << "] Mean="
                  << std::fixed << std::setprecision(1) << mean_c
                  << " (SD=" << sd << ", Best=" << best_c << ") | Mean Gap = "
                  << std::setprecision(2) << mean_gap << "%\n";
    }

    Plotter::save_line_chart_svg(
        "plots/task7_sensitivity_ts_tenure.svg",
        "Parameter Sensitivity on A-n60-k9: Tabu Tenure vs. Mean Gap to BKS",
        "Tabu Tenure Center (Theta)",
        "Mean Gap to BKS (%)",
        {s_tenure},
        false, false);

    Plotter::save_line_chart_svg(
        "plots/task7_sensitivity_ga_mutation.svg",
        "Parameter Sensitivity on A-n60-k9: Memetic GA Mutation Rate vs. Mean Gap",
        "Mutation Rate (p_m)",
        "Mean Gap to BKS (%)",
        {s_mut},
        false, false);
}

}
