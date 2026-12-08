#pragma once

#include <string>
#include <utility>
#include <vector>

namespace cvrp {

struct DataSeries {
    std::string label;
    std::string color;
    std::vector<std::pair<double, double>> points;
    bool dashed = false;
};

class Plotter {
public:
    static bool save_line_chart_svg(const std::string& filepath,
                                    const std::string& title,
                                    const std::string& x_label,
                                    const std::string& y_label,
                                    const std::vector<DataSeries>& series,
                                    bool log_x = false,
                                    bool log_y = false,
                                    double ref_line_y = -1.0,
                                    const std::string& ref_label = "");
};

}
