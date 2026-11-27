#pragma once
#include "MagneticFluid.hpp"

namespace grmhd {
struct MHDLimits {
    bool enabled=false;
    double minDensity=1e-9,minEnergy=1e-11,maxSigma=100,maxLorentz=50;
};
struct LimitCounts {
    long long density=0,energy=0,sigma=0,lorentz=0,energyRecovery=0;
    double massAdded=0,energyAdded=0;
    void add(const LimitCounts& c);
};
void validate(const MHDLimits& limits);
// Apply in the local Eulerian frame, keeping all magnetic components fixed.
bool applyLimits(MagneticPrimitive& p,const MHDLimits& limits,LimitCounts& counts);
// Repair only a finite sub-thermal energy at fixed D,S,B using a prescribed u/rho.
bool thermalBoundaryState(const MagneticConserved& q,const IdealGasEOS& eos,double eps,
                          MagneticPrimitive& p);
}
