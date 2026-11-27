#pragma once

#include <algorithm>
#include <cmath>

namespace grmhd {

// Monotonized central slope on a uniform grid.
inline double mcLimiter(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    const double centered = 0.5 * (a + b);
    const double sign = (a > 0.0) ? 1.0 : -1.0;
    return sign * std::min(std::min(2.0 * std::fabs(a), 2.0 * std::fabs(b)),
                           std::fabs(centered));
}

}  // namespace grmhd
