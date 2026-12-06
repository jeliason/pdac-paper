// Diagnostic-only replay of the matched original arm's CAF contribution to cancer growth capacity, in cells.
// Times are absolute CVODE seconds; the CSV is generated from one patient's
// matched original trajectory and diagnosis offset. No environment variable means
// the original model's support is used unchanged.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

inline double diagnostic_caf_growth_support(double t, double original_gate) {
    static const std::vector<std::pair<double,double>> reference = [] {
        std::vector<std::pair<double,double>> values;
        const char* path = std::getenv("PDAC_CAF_GROWTH_SUPPORT_REFERENCE");
        if (!path || !*path) return values;
        std::ifstream input(path);
        if (!input) throw std::runtime_error("cannot open CAF-growth-support reference");
        double time, gate;
        while (input >> time >> gate) {
            if (!std::isfinite(time) || !std::isfinite(gate) || gate < 0 ||
                (!values.empty() && time <= values.back().first))
                throw std::runtime_error("invalid CAF-growth-support reference");
            values.emplace_back(time,gate);
        }
        if (!input.eof() || values.size() < 2)
            throw std::runtime_error("incomplete CAF-growth-support reference");
        return values;
    }();
    if (reference.empty()) return original_gate;
    // CVODE may probe slightly beyond the integration boundary.
    if (t <= reference.front().first) return reference.front().second;
    if (t >= reference.back().first) return reference.back().second;
    auto high = std::upper_bound(reference.begin(),reference.end(),t,
        [](double time,const std::pair<double,double>& point) {return time < point.first;});
    auto low = high - 1;
    const double weight = (t-low->first)/(high->first-low->first);
    return low->second + weight*(high->second-low->second);
}
