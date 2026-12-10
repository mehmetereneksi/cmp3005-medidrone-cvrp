# CMP 3005 – Analysis of Algorithms (Fall 2026–2027)
## Drones, Deadlines and NP-Hardness: Metaheuristics for a Capacitated Medical Delivery Network

**Student:** Mehmet Eren Ekşi (`2364932`)  
**Team Seed:** `4932` (last 4 digits of student ID `2364932` $\rightarrow 4932$)

---

## 1. Repository Structure

```text
├── include/
│   ├── instance.hpp        # CVRPLIB parser, MediDrone & Tiny generators, SVG route visualizer
│   ├── solution.hpp        # Route/Solution representation & independent Feasibility Checker
│   ├── clarke_wright.hpp   # Task 3: Constructive Clarke-Wright Savings baseline
│   ├── exact_solver.hpp    # Task 2(c): Held-Karp + Subset Partition Exact Bitmask DP solver
│   ├── ga.hpp              # Task 4: Memetic Genetic Algorithm (Giant Tour + Exact Split DP)
│   ├── tabu_search.hpp     # Task 5: Tabu Search (Relocate, Swap, 2-opt, 2-opt* with O(1) Delta Eval)
│   ├── plotter.hpp         # Publication-quality SVG line & log-log chart generator
│   └── experiments.hpp     # Task 6 & Task 7 automated experimental & statistical suite
├── src/
│   ├── instance.cpp
│   ├── solution.cpp
│   ├── clarke_wright.cpp
│   ├── exact_solver.cpp
│   ├── ga.cpp
│   ├── tabu_search.cpp
│   ├── plotter.cpp
│   ├── experiments.cpp
│   └── main.cpp            # Unified CLI entry point
├── data/
│   ├── medidrone_4932.vrp  # Team-specific MediDrone Istanbul instance (n=100, Q=100, K=16, P=150)
│   ├── medidrone_4932.csv
│   ├── benchmarks/         # Official CVRPLIB Augerat Set A instances (A-n32-k5, A-n45-k6, A-n60-k9, A-n80-k10)
│   └── tiny/               # Tiny instances (n=7, 8, 9) and their exact optimal .sol files
├── results/                # Raw and aggregated CSV results for all experiments
├── plots/                  # Generated SVG route visualizations, convergence, sensitivity & log-log plots
├── Makefile                # Standard build targets for Linux/macOS/MinGW
└── docs/
    ├── Final_Report.pdf         # Final Report PDF (11 pages, Tasks 1-7 + Appendices A & B)
    └── Presentation_Slides.pptx # Presentation Slides (10 slides)
```

---

## 2. Build Instructions

Requires a C++17 compiler (GCC `g++` via MSYS2 UCRT64 on Windows, or standard `g++`/`clang++` on Linux/macOS):

```powershell
# Windows (MSYS2 UCRT64)
C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Iinclude src/instance.cpp src/solution.cpp src/clarke_wright.cpp src/exact_solver.cpp src/ga.cpp src/tabu_search.cpp src/plotter.cpp src/experiments.cpp src/main.cpp -o cvrp_solver.exe

# Linux / macOS / Make
make
```

---

## 3. Exact Commands to Reproduce Every Table and Figure

1. **Quick Demo (`A-n32-k5` with Clarke–Wright, Memetic GA, and Tabu Search):**
   ```powershell
   .\cvrp_solver.exe --demo
   ```

2. **Task 6 – Complexity Analysis & Empirical Log–Log Validation:**
   ```powershell
   .\cvrp_solver.exe --task6
   ```
   - Produces: `results/task6_complexity_scaling.csv` and `plots/task6_loglog_complexity.svg`.

3. **Task 7 – Full 10-Seed Experimental Protocol, Convergence Curves, Bosphorus Route Study, Parameter Sensitivity & Wilcoxon Test:**
   ```powershell
   .\cvrp_solver.exe --task7
   ```
   - Produces:
     - `results/task7_tiny_10seeds.csv` (10-seed exact optimality verification on $n = 7, 8, 9$)
     - `results/task7_raw_runs.csv` (all 100 individual benchmark & MediDrone runs)
     - `results/task7_summary_table.csv` (Best, Mean, SD, Runtime, Gaps, Wilcoxon Signed-Rank $W$ and $p$-values)
     - `results/task7_convergence_traces.csv` & `plots/task7_convergence_*.svg`
     - `results/task7_bosphorus_study.csv` & `plots/medidrone_4932_P0_routes.svg`
     - `results/task7_parameter_sensitivity.csv`, `plots/task7_sensitivity_ts_tenure.svg` & `plots/task7_sensitivity_ga_mutation.svg`
     - `plots/medidrone_4932_instance.svg`, `plots/medidrone_4932_clarke_wright.svg`, `plots/medidrone_4932_ga.svg`, `plots/medidrone_4932_ts.svg`

4. **Run Everything End-to-End (Tasks 2–7):**
   ```powershell
   .\cvrp_solver.exe --all
   ```
