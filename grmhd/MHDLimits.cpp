#include "MHDLimits.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace grmhd {
void LimitCounts::add(const LimitCounts& c) {
    density+=c.density; energy+=c.energy; sigma+=c.sigma; lorentz+=c.lorentz;
    energyRecovery+=c.energyRecovery; massAdded+=c.massAdded; energyAdded+=c.energyAdded;
}
void validate(const MHDLimits& l) {
    if (l.enabled && !(l.minDensity>0 && l.minEnergy>0 && l.maxSigma>0 && l.maxLorentz>=1 &&
        std::isfinite(l.minDensity+l.minEnergy+l.maxSigma+l.maxLorentz)))
        throw std::invalid_argument("Invalid MHD floor policy");
}
bool applyLimits(MagneticPrimitive& p,const MHDLimits& l,LimitCounts& c) {
    if (!l.enabled) return false;
    bool changed=false;
    auto& f=p.fluid;
    double W=lorentzFactor(f);
    if (W>l.maxLorentz) {
        const double scale=std::sqrt((l.maxLorentz*l.maxLorentz-1)/(W*W-1));
        for (double& x:f.utilde) x*=scale;
        W=lorentzFactor(f);
        ++c.lorentz; changed=true;
    }
    double B2=0,bu=0;
    for(int i=0;i<3;++i){B2+=p.B[i]*p.B[i];bu+=p.B[i]*f.utilde[i];}
    const double minRhoSigma=(B2+bu*bu)/(W*W*l.maxSigma);
    if(f.rho<l.minDensity){f.rho=l.minDensity;++c.density;changed=true;}
    if(f.rho<minRhoSigma){f.rho=minRhoSigma;++c.sigma;changed=true;}
    if(f.u<l.minEnergy){f.u=l.minEnergy;++c.energy;changed=true;}
    return changed;
}
bool thermalBoundaryState(const MagneticConserved& q,const IdealGasEOS& eos,double eps,
                          MagneticPrimitive& p) {
    const double D=q.fluid.D;
    if (!(D>0 && eps>0 && std::isfinite(eps) && std::isfinite(q.fluid.tau))) return false;
    double B2=0,sb=0,s2=0;
    for(int i=0;i<3;++i){B2+=q.B[i]*q.B[i];sb+=q.fluid.S[i]*q.B[i];s2+=q.fluid.S[i]*q.fluid.S[i];}
    const double Dh=D*(1+eos.gamma()*eps);
    double lo=Dh,hi=Dh+std::sqrt(s2);
    if (!std::isfinite(hi+B2+std::abs(sb))) return false;
    Field velocity{};
    auto inverseW=[&](double z) {
        double v2=0;
        for(int i=0;i<3;++i) {
            velocity[i]=(q.fluid.S[i]+sb/z*q.B[i])/(z+B2);
            v2+=velocity[i]*velocity[i];
        }
        return std::sqrt(std::max(0.,1-v2));
    };
    for(int i=0;i<96;++i) {
        const double mid=lo+.5*(hi-lo);
        if (mid==lo || mid==hi) break;
        if (mid*inverseW(mid)>=Dh) hi=mid; else lo=mid;
    }
    const double invW=inverseW(hi);
    if (!(invW>0 && std::abs(hi*invW/Dh-1)<1e-7)) return false;
    MagneticPrimitive candidate{};
    candidate.B=q.B;
    candidate.fluid.rho=D*invW;
    candidate.fluid.u=eps*candidate.fluid.rho;
    for(int i=0;i<3;++i) candidate.fluid.utilde[i]=velocity[i]/invW;
    MagneticConserved repaired;
    if (!magneticConserved(candidate,eos,repaired) || !(repaired.fluid.tau>q.fluid.tau)) return false;
    p=candidate;
    return true;
}
}
