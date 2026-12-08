#pragma once

#include "instance.hpp"
#include "solution.hpp"

namespace cvrp {

class ClarkeWright {
public:
    static Solution solve(const Instance& inst);
};

}
