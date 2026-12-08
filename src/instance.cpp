#include "instance.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>

namespace cvrp {

void Instance::compute_distances() {
    int total_nodes = static_cast<int>(nodes.size());
    dist.assign(total_nodes, std::vector<double>(total_nodes, 0.0));
    for (int i = 0; i < total_nodes; ++i) {
        for (int j = i + 1; j < total_nodes; ++j) {
            double dx = nodes[i].x - nodes[j].x;
            double dy = nodes[i].y - nodes[j].y;
            double d = std::sqrt(dx * dx + dy * dy);
            if (round_distances) {
                d = std::round(d);
            }
            if (bosphorus_penalty > 0.0 && nodes[i].side != nodes[j].side) {
                d += bosphorus_penalty;
            }
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
}

int Instance::total_demand() const {
    int sum = 0;
    for (size_t i = 1; i < nodes.size(); ++i) {
        sum += nodes[i].demand;
    }
    return sum;
}

Instance Instance::load_vrp(const std::string& filepath, double bks_val) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        throw std::runtime_error("Cannot open VRP file: " + filepath);
    }

    Instance inst;
    inst.bks = bks_val;
    inst.round_distances = true;
    inst.bosphorus_penalty = 0.0;

    std::string line;
    int dimension = 0;
    enum Section { NONE, COORDS, DEMANDS, DEPOT } section = NONE;

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        std::stringstream ss(line);
        std::string token;
        ss >> token;
        if (token.empty()) continue;

        if (token == "NAME" || token == "NAME:") {
            if (token == "NAME") ss >> token;
            ss >> inst.name;
            auto kpos = inst.name.rfind("-k");
            if (kpos != std::string::npos) {
                try {
                    inst.K = std::stoi(inst.name.substr(kpos + 2));
                } catch (...) {}
            }
        } else if (token == "DIMENSION" || token == "DIMENSION:") {
            if (token == "DIMENSION") ss >> token;
            ss >> dimension;
            inst.n = dimension - 1;
            inst.nodes.resize(dimension);
        } else if (token == "CAPACITY" || token == "CAPACITY:") {
            if (token == "CAPACITY") ss >> token;
            ss >> inst.Q;
        } else if (token == "NODE_COORD_SECTION") {
            section = COORDS;
        } else if (token == "DEMAND_SECTION") {
            section = DEMANDS;
        } else if (token == "DEPOT_SECTION") {
            section = DEPOT;
        } else if (token == "EOF") {
            break;
        } else {
            if (section == COORDS) {
                int idx = std::stoi(token);
                double x, y;
                ss >> x >> y;
                int internal_idx = idx - 1;
                if (internal_idx >= 0 && internal_idx < dimension) {
                    inst.nodes[internal_idx].id = internal_idx;
                    inst.nodes[internal_idx].x = x;
                    inst.nodes[internal_idx].y = y;
                    inst.nodes[internal_idx].side = (x < 500.0) ? 0 : 1;
                    inst.nodes[internal_idx].cluster = 0;
                }
            } else if (section == DEMANDS) {
                int idx = std::stoi(token);
                int q;
                ss >> q;
                int internal_idx = idx - 1;
                if (internal_idx >= 0 && internal_idx < dimension) {
                    inst.nodes[internal_idx].demand = q;
                }
            }
        }
    }

    if (inst.K <= 0 && inst.Q > 0) {
        int tot_q = inst.total_demand();
        inst.K = (tot_q + inst.Q - 1) / inst.Q + 1;
    }

    inst.compute_distances();
    return inst;
}

Instance Instance::generate_medidrone(unsigned int seed, int num_customers,
                                      int capacity, double penalty, bool round_dist) {
    Instance inst;
    inst.name = "MediDrone-n" + std::to_string(num_customers) + "-seed" + std::to_string(seed);
    inst.n = num_customers;
    inst.Q = capacity;
    inst.bosphorus_penalty = penalty;
    inst.round_distances = round_dist;
    inst.nodes.resize(num_customers + 1);

    inst.nodes[0] = Node{0, 500.0, 500.0, 0, 1, 0};

    std::mt19937 rng(seed);

    int num_clusters = 5;
    std::uniform_real_distribution<double> euro_x_dist(120.0, 400.0);
    std::uniform_real_distribution<double> asia_x_dist(600.0, 880.0);
    std::uniform_real_distribution<double> center_y_dist(150.0, 850.0);

    struct ClusterCenter {
        double cx;
        double cy;
        int side;
    };
    std::vector<ClusterCenter> centers(num_clusters);
    for (int c = 0; c < num_clusters; ++c) {
        if (c < 3) {
            centers[c] = {euro_x_dist(rng), center_y_dist(rng), 0};
        } else {
            centers[c] = {asia_x_dist(rng), center_y_dist(rng), 1};
        }
    }

    int num_clustered = static_cast<int>(std::round(0.80 * num_customers));
    std::normal_distribution<double> cluster_offset(0.0, 45.0);
    std::uniform_real_distribution<double> uniform_coord(20.0, 980.0);
    std::uniform_int_distribution<int> demand_dist(1, 30);

    for (int i = 1; i <= num_customers; ++i) {
        double x = 0.0, y = 0.0;
        int cluster_id = -1;

        if (i <= num_clustered) {
            int c = (i - 1) % num_clusters;
            cluster_id = c + 1;
            x = centers[c].cx + cluster_offset(rng);
            y = centers[c].cy + cluster_offset(rng);
            if (centers[c].side == 0) {
                x = std::clamp(x, 15.0, 485.0);
            } else {
                x = std::clamp(x, 515.0, 985.0);
            }
            y = std::clamp(y, 15.0, 985.0);
        } else {
            cluster_id = -1;
            x = uniform_coord(rng);
            y = uniform_coord(rng);
        }

        int q = demand_dist(rng);
        int side = (x < 500.0) ? 0 : 1;
        inst.nodes[i] = Node{i, x, y, q, side, cluster_id};
    }

    int sum_q = inst.total_demand();
    inst.K = (sum_q + inst.Q - 1) / inst.Q + 1;
    inst.compute_distances();
    return inst;
}

Instance Instance::generate_tiny(int num_customers, unsigned int seed) {
    Instance inst = generate_medidrone(seed, num_customers, 50, 150.0, false);
    inst.name = "Tiny-n" + std::to_string(num_customers) + "-seed" + std::to_string(seed);
    return inst;
}

bool Instance::save_csv(const std::string& filepath) const {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;
    out << "id,x,y,demand,side,side_name,cluster\n";
    out << std::fixed << std::setprecision(2);
    for (const auto& nd : nodes) {
        out << nd.id << ","
            << nd.x << ","
            << nd.y << ","
            << nd.demand << ","
            << nd.side << ","
            << (nd.side == 0 ? "European" : "Asian") << ","
            << nd.cluster << "\n";
    }
    return true;
}

bool Instance::save_vrp(const std::string& filepath) const {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;
    out << "NAME : " << name << "\n";
    out << "COMMENT : (MediDrone Istanbul CVRP Instance, Fleet K=" << K
        << ", Bosphorus Penalty P=" << bosphorus_penalty << ")\n";
    out << "TYPE : CVRP\n";
    out << "DIMENSION : " << (n + 1) << "\n";
    out << "EDGE_WEIGHT_TYPE : EUC_2D\n";
    out << "CAPACITY : " << Q << "\n";
    out << "NODE_COORD_SECTION\n";
    out << std::fixed << std::setprecision(2);
    for (const auto& nd : nodes) {
        out << (nd.id + 1) << " " << nd.x << " " << nd.y << "\n";
    }
    out << "DEMAND_SECTION\n";
    for (const auto& nd : nodes) {
        out << (nd.id + 1) << " " << nd.demand << "\n";
    }
    out << "DEPOT_SECTION\n 1\n -1\nEOF\n";
    return true;
}

bool Instance::save_svg(const std::string& filepath,
                        const std::vector<std::vector<int>>* routes,
                        const std::string& title) const {
    std::ofstream out(filepath);
    if (!out.is_open()) return false;

    const int width = 920;
    const int height = 820;
    const int pad_left = 70;
    const int pad_top = 60;
    const int plot_size = 700;

    auto map_x = [&](double x) {
        return pad_left + (x / 1000.0) * plot_size;
    };
    auto map_y = [&](double y) {
        return pad_top + ((1000.0 - y) / 1000.0) * plot_size;
    };

    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width << " " << height
        << "\" width=\"" << width << "\" height=\"" << height << "\">\n";
    out << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n";

    out << "<rect x=\"" << pad_left << "\" y=\"" << pad_top << "\" width=\"" << (plot_size / 2.0)
        << "\" height=\"" << plot_size << "\" fill=\"#f0f7ff\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n";
    out << "<rect x=\"" << (pad_left + plot_size / 2.0) << "\" y=\"" << pad_top << "\" width=\"" << (plot_size / 2.0)
        << "\" height=\"" << plot_size << "\" fill=\"#fff7ed\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n";

    double bosphorus_x = map_x(500.0);
    out << "<line x1=\"" << bosphorus_x << "\" y1=\"" << pad_top
        << "\" x2=\"" << bosphorus_x << "\" y2=\"" << (pad_top + plot_size)
        << "\" stroke=\"#0284c7\" stroke-width=\"3\" stroke-dasharray=\"8,6\"/>\n";

    std::string plot_title = title.empty() ? (name + " (n=" + std::to_string(n) + ", Q=" + std::to_string(Q) + ", K=" + std::to_string(K) + ")") : title;
    out << "<text x=\"" << (pad_left + plot_size / 2.0) << "\" y=\"32\" font-family=\"Arial, sans-serif\" font-size=\"18\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#0f172a\">"
        << plot_title << "</text>\n";
    out << "<text x=\"" << (pad_left + plot_size * 0.25) << "\" y=\"" << (pad_top + 25)
        << "\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#1e40af\">European Side (x &lt; 500)</text>\n";
    out << "<text x=\"" << (pad_left + plot_size * 0.75) << "\" y=\"" << (pad_top + 25)
        << "\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\" text-anchor=\"middle\" fill=\"#9a3412\">Asian Side (x &gt;= 500)</text>\n";
    out << "<text x=\"" << (bosphorus_x + 8) << "\" y=\"" << (pad_top + plot_size - 15)
        << "\" font-family=\"Arial, sans-serif\" font-size=\"12\" font-weight=\"bold\" fill=\"#0284c7\">Bosphorus (x = 500, P = 150)</text>\n";

    const std::vector<std::string> palette = {
        "#2563eb", "#dc2626", "#16a34a", "#9333ea", "#ea580c",
        "#0891b2", "#ca8a04", "#db2777", "#4f46e5", "#059669",
        "#7c3aed", "#b91c1c", "#0d9488", "#d97706", "#6366f1",
        "#15803d", "#be123c", "#1d4ed8", "#a21caf", "#4338ca"
    };

    if (routes != nullptr) {
        for (size_t r = 0; r < routes->size(); ++r) {
            const auto& rt = (*routes)[r];
            if (rt.empty()) continue;
            std::string col = palette[r % palette.size()];
            int prev = 0;
            for (int cust : rt) {
                out << "<line x1=\"" << map_x(nodes[prev].x) << "\" y1=\"" << map_y(nodes[prev].y)
                    << "\" x2=\"" << map_x(nodes[cust].x) << "\" y2=\"" << map_y(nodes[cust].y)
                    << "\" stroke=\"" << col << "\" stroke-width=\"1.8\" stroke-opacity=\"0.78\"/>\n";
                prev = cust;
            }
            out << "<line x1=\"" << map_x(nodes[prev].x) << "\" y1=\"" << map_y(nodes[prev].y)
                << "\" x2=\"" << map_x(nodes[0].x) << "\" y2=\"" << map_y(nodes[0].y)
                << "\" stroke=\"" << col << "\" stroke-width=\"1.8\" stroke-opacity=\"0.78\"/>\n";
        }
    }

    for (int i = 1; i <= n; ++i) {
        double cx = map_x(nodes[i].x);
        double cy = map_y(nodes[i].y);
        double radius = 4.0 + (nodes[i].demand / 30.0) * 4.5;
        std::string fill_col = "#64748b";
        if (nodes[i].cluster > 0) {
            fill_col = palette[(nodes[i].cluster - 1) % palette.size()];
        }
        out << "<circle cx=\"" << cx << "\" cy=\"" << cy << "\" r=\"" << radius
            << "\" fill=\"" << fill_col << "\" stroke=\"#ffffff\" stroke-width=\"1.2\"/>\n";
    }

    double dx = map_x(nodes[0].x);
    double dy = map_y(nodes[0].y);
    out << "<rect x=\"" << (dx - 8) << "\" y=\"" << (dy - 8)
        << "\" width=\"16\" height=\"16\" fill=\"#facc15\" stroke=\"#0f172a\" stroke-width=\"2.2\"/>\n";
    out << "<text x=\"" << (dx + 12) << "\" y=\"" << (dy + 4)
        << "\" font-family=\"Arial, sans-serif\" font-size=\"12\" font-weight=\"bold\" fill=\"#0f172a\">Depot (500,500)</text>\n";

    for (int val = 0; val <= 1000; val += 250) {
        double tx = map_x(val);
        double ty = map_y(val);
        out << "<text x=\"" << tx << "\" y=\"" << (pad_top + plot_size + 22)
            << "\" font-family=\"Arial, sans-serif\" font-size=\"11\" text-anchor=\"middle\" fill=\"#334155\">" << val << "</text>\n";
        out << "<text x=\"" << (pad_left - 12) << "\" y=\"" << (ty + 4)
            << "\" font-family=\"Arial, sans-serif\" font-size=\"11\" text-anchor=\"end\" fill=\"#334155\">" << val << "</text>\n";
    }

    int leg_y = pad_top + plot_size + 45;
    out << "<text x=\"" << pad_left << "\" y=\"" << leg_y
        << "\" font-family=\"Arial, sans-serif\" font-size=\"12\" fill=\"#334155\">"
        << "Legend: Yellow Square = Central Lab (Depot) | Colored Circles = Clustered Clinics (C1..C5) | Gray Circles = Uniform Random Clinics (20%) | Circle Size = Demand q_i</text>\n";

    out << "</svg>\n";
    return true;
}

}
