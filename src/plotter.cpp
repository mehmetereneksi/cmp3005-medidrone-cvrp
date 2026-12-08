#include "plotter.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace cvrp {

bool Plotter::save_line_chart_svg(const std::string& filepath,
                                  const std::string& title,
                                  const std::string& x_label,
                                  const std::string& y_label,
                                  const std::vector<DataSeries>& series,
                                  bool log_x,
                                  bool log_y,
                                  double ref_line_y,
                                  const std::string& ref_label) {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;

    const int width = 880;
    const int height = 560;
    const int pad_left = 95;
    const int pad_right = 45;
    const int pad_top = 60;
    const int pad_bottom = 95;
    const int plot_w = width - pad_left - pad_right;
    const int plot_h = height - pad_top - pad_bottom;

    double min_x = std::numeric_limits<double>::infinity();
    double max_x = -std::numeric_limits<double>::infinity();
    double min_y = std::numeric_limits<double>::infinity();
    double max_y = -std::numeric_limits<double>::infinity();

    auto tx = [&](double x) { return log_x ? std::log10(std::max(x, 1e-9)) : x; };
    auto ty = [&](double y) { return log_y ? std::log10(std::max(y, 1e-9)) : y; };

    for (const auto& s : series) {
        for (const auto& [x, y] : s.points) {
            if (log_x && x <= 0.0) continue;
            if (log_y && y <= 0.0) continue;
            min_x = std::min(min_x, tx(x));
            max_x = std::max(max_x, tx(x));
            min_y = std::min(min_y, ty(y));
            max_y = std::max(max_y, ty(y));
        }
    }

    if (ref_line_y > 0.0) {
        min_y = std::min(min_y, ty(ref_line_y));
        max_y = std::max(max_y, ty(ref_line_y));
    }

    if (min_x >= max_x) { min_x -= 1.0; max_x += 1.0; }
    if (min_y >= max_y) { min_y -= 1.0; max_y += 1.0; }

    double dy_pad = (max_y - min_y) * 0.08;
    min_y -= dy_pad;
    max_y += dy_pad;

    auto map_px = [&](double raw_x) {
        double v = tx(raw_x);
        return pad_left + ((v - min_x) / (max_x - min_x)) * plot_w;
    };
    auto map_py = [&](double raw_y) {
        double v = ty(raw_y);
        return pad_top + plot_h - ((v - min_y) / (max_y - min_y)) * plot_h;
    };

    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width << " " << height
        << "\" width=\"" << width << "\" height=\"" << height << "\">\n";
    out << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n";
    out << "<rect x=\"" << pad_left << "\" y=\"" << pad_top << "\" width=\"" << plot_w
        << "\" height=\"" << plot_h << "\" fill=\"#f8fafc\" stroke=\"#94a3b8\" stroke-width=\"1.5\"/>\n";

    out << "<text x=\"" << (pad_left + plot_w / 2.0) << "\" y=\"34\" font-family=\"Arial, sans-serif\" "
        << "font-size=\"17\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#0f172a\">" << title << "</text>\n";

    const int num_ticks = 5;
    for (int i = 0; i <= num_ticks; ++i) {
        double frac = static_cast<double>(i) / num_ticks;
        double gx = pad_left + frac * plot_w;
        double gy = pad_top + plot_h - frac * plot_h;

        out << "<line x1=\"" << gx << "\" y1=\"" << pad_top << "\" x2=\"" << gx
            << "\" y2=\"" << (pad_top + plot_h) << "\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>\n";
        out << "<line x1=\"" << pad_left << "\" y1=\"" << gy << "\" x2=\"" << (pad_left + plot_w)
            << "\" y2=\"" << gy << "\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>\n";

        double xv = min_x + frac * (max_x - min_x);
        double yv = min_y + frac * (max_y - min_y);

        std::ostringstream xss, yss;
        if (log_x) {
            xss << std::fixed << std::setprecision(0) << std::pow(10.0, xv);
        } else {
            xss << std::fixed << std::setprecision((max_x - min_x < 5.0) ? 2 : 1) << xv;
        }
        if (log_y) {
            yss << "10^" << std::fixed << std::setprecision(1) << yv;
        } else {
            yss << std::fixed << std::setprecision((max_y - min_y < 10.0) ? 2 : 0) << yv;
        }

        out << "<text x=\"" << gx << "\" y=\"" << (pad_top + plot_h + 20)
            << "\" font-family=\"Arial, sans-serif\" font-size=\"11\" text-anchor=\"middle\" fill=\"#334155\">"
            << xss.str() << "</text>\n";
        out << "<text x=\"" << (pad_left - 10) << "\" y=\"" << (gy + 4)
            << "\" font-family=\"Arial, sans-serif\" font-size=\"11\" text-anchor=\"end\" fill=\"#334155\">"
            << yss.str() << "</text>\n";
    }

    if (ref_line_y > 0.0) {
        double ry = map_py(ref_line_y);
        out << "<line x1=\"" << pad_left << "\" y1=\"" << ry << "\" x2=\"" << (pad_left + plot_w)
            << "\" y2=\"" << ry << "\" stroke=\"#16a34a\" stroke-width=\"2\" stroke-dasharray=\"6,4\"/>\n";
        out << "<text x=\"" << (pad_left + plot_w - 8) << "\" y=\"" << (ry - 6)
            << "\" font-family=\"Arial, sans-serif\" font-size=\"12\" font-weight=\"bold\" text-anchor=\"end\" fill=\"#15803d\">"
            << ref_label << "</text>\n";
    }

    for (const auto& s : series) {
        if (s.points.empty()) continue;
        out << "<polyline fill=\"none\" stroke=\"" << s.color << "\" stroke-width=\"2.4\"";
        if (s.dashed) {
            out << " stroke-dasharray=\"7,5\"";
        }
        out << " points=\"";
        for (const auto& [x, y] : s.points) {
            if (log_x && x <= 0.0) continue;
            if (log_y && y <= 0.0) continue;
            out << map_px(x) << "," << map_py(y) << " ";
        }
        out << "\"/>\n";

        for (const auto& [x, y] : s.points) {
            if (log_x && x <= 0.0) continue;
            if (log_y && y <= 0.0) continue;
            out << "<circle cx=\"" << map_px(x) << "\" cy=\"" << map_py(y)
                << "\" r=\"3.8\" fill=\"" << s.color << "\" stroke=\"#ffffff\" stroke-width=\"1\"/>\n";
        }
    }

    out << "<text x=\"" << (pad_left + plot_w / 2.0) << "\" y=\"" << (pad_top + plot_h + 45)
        << "\" font-family=\"Arial, sans-serif\" font-size=\"13\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#0f172a\">"
        << x_label << "</text>\n";
    out << "<text transform=\"translate(22," << (pad_top + plot_h / 2.0)
        << ") rotate(-90)\" font-family=\"Arial, sans-serif\" font-size=\"13\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#0f172a\">"
        << y_label << "</text>\n";

    double leg_x = pad_left;
    double leg_y = (series.size() > 2) ? (height - 32) : (height - 20);
    for (size_t idx = 0; idx < series.size(); ++idx) {
        const auto& s = series[idx];
        if (series.size() > 2 && idx == 2) {
            leg_x = pad_left;
            leg_y = height - 12;
        }
        out << "<line x1=\"" << leg_x << "\" y1=\"" << (leg_y - 4) << "\" x2=\"" << (leg_x + 22)
            << "\" y2=\"" << (leg_y - 4) << "\" stroke=\"" << s.color << "\" stroke-width=\"3\"/>\n";
        out << "<text x=\"" << (leg_x + 28) << "\" y=\"" << leg_y
            << "\" font-family=\"Arial, sans-serif\" font-size=\"11.5\" font-weight=\"bold\" fill=\"#1e293b\">"
            << s.label << "</text>\n";
        leg_x += (series.size() > 2) ? 385.0 : (38.0 + s.label.size() * 7.2);
    }

    out << "</svg>\n";
    return true;
}

}
