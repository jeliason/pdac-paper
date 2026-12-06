// Diagnostic-only replay of the paired GVAX control's chronic-antigen gate.
// Times are absolute CVODE seconds; the CSV is generated from one patient's
// original GVAX trajectory and diagnosis offset. No environment variable means
// the original model's gate is used unchanged.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

inline double diagnostic_antigen_gate(double t, double original_gate) {
    static const std::vector<std::pair<double,double>> reference = [] {
        std::vector<std::pair<double,double>> values;
        const char* path = std::getenv("PDAC_ANTIGEN_GATE_REFERENCE");
        if (!path || !*path) return values;
        std::ifstream input(path);
        if (!input) throw std::runtime_error("cannot open antigen-gate reference");
        double time, gate;
        while (input >> time >> gate) {
            if (!std::isfinite(time) || !std::isfinite(gate) || gate < 0 || gate > 1 ||
                (!values.empty() && time <= values.back().first))
                throw std::runtime_error("invalid antigen-gate reference");
            values.emplace_back(time,gate);
        }
        if (!input.eof() || values.size() < 2)
            throw std::runtime_error("incomplete antigen-gate reference");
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
