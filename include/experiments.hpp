#pragma once

namespace cvrp {

class Experiments {
public:
    static void run_task6_complexity_study(unsigned int seed = 4932);

    static void run_task7_full_experiments(unsigned int base_seed = 4932, double budget_scale = 1.0);
};

}
