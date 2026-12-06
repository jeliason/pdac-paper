// Diagnostic progenitor renewal or effective supply from an unmodeled reservoir.
// Inputs/return: cells, cells, cells/day. No configured mode returns zero.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>

inline double diagnostic_pex_source(double progenitors, double capacity) {
    struct Config {int mode; double rate;};
    static const Config config=[] {
        const char* mode=std::getenv("PDAC_PEX_SOURCE_MODE");
        if (!mode || !*mode) return Config{0,0.0};
        int m=std::string(mode)=="renewal" ? 1 : std::string(mode)=="inflow" ? 2 : -1;
        const char* r=std::getenv("PDAC_PEX_SOURCE_RATE_DAY");
        if (m<0 || !r) throw std::runtime_error("invalid progenitor source configuration");
        char* end=nullptr;double rate=std::strtod(r,&end);
        if (end==r || *end || !std::isfinite(rate) || rate<0)
            throw std::runtime_error("invalid progenitor source rate");
        return Config{m,rate};
    }();
    if (config.mode==0) return 0.0;
    if (!(capacity>0)) throw std::runtime_error("nonpositive progenitor capacity");
    const double space=std::max(0.0,1.0-progenitors/capacity);
    return config.rate*(config.mode==1 ? std::max(0.0,progenitors) : capacity)*space;
}
