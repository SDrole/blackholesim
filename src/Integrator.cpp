#include "Integrator.hpp"
#include <algorithm>
#include <cmath>

namespace bhsim {

double proposeStepFactor(double errorNorm, bool& accept, const StepControl& ctl) {
    accept = (errorNorm <= 1.0);

    double factor;
    if (errorNorm <= 1e-12) {
        factor = 5.0;                                  // negligible error: speed up
    } else {
        // Order 5  ->  exponent -1/5 on the error norm (target = 1).
        factor = ctl.safety * std::pow(errorNorm, -0.2);
    }
    return std::clamp(factor, 0.2, 5.0);
}

}  // namespace bhsim
