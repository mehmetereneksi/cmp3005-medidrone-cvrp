#pragma once

#include "instance.hpp"
#include "solution.hpp"

namespace cvrp {

class ExactSolver {
public:
    static Solution solve(const Instance& inst);
};

}
