#include "MagneticFluid.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace grmhd {
namespace {
double dot(const Field& a,const Field& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
Field cross(const Field& a,const Field& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
bool finite(const Field& b) {
    return std::isfinite(b[0]) && std::isfinite(b[1]) && std::isfinite(b[2]);
}
Field velocity(const PrimitiveState& p) {
    const double w=lorentzFactor(p);
    return {p.utilde[0]/w,p.utilde[1]/w,p.utilde[2]/w};
}
bool validGas(const IdealGasEOS& eos) { return eos.gamma()>1 && eos.gamma()<=2; }
}

bool magneticConserved(const MagneticPrimitive& p,const IdealGasEOS& eos,MagneticConserved& out) {
    if (!validGas(eos) || !(p.fluid.rho>0 && p.fluid.u>=0) || !finite(p.B)) return false;
    MagneticConserved q{primitiveToConserved(p.fluid,eos),p.B};
    const auto electric=cross(p.B,velocity(p.fluid));
    const auto poynting=cross(electric,p.B);
    for (int i=0;i<3;++i) q.fluid.S[i]+=poynting[i];
    q.fluid.tau+=0.5*(dot(p.B,p.B)+dot(electric,electric));
    if (!std::isfinite(q.fluid.D) || !std::isfinite(q.fluid.tau) ||
        !finite({q.fluid.S[0],q.fluid.S[1],q.fluid.S[2]})) return false;
    out=q;
    return true;
}

bool magneticPrimitive(const MagneticConserved& q,const IdealGasEOS& eos,MagneticPrimitive& out,
                       RecoveryStatus& st) {
    st={};
    auto fail=[&](RecoveryFailure reason){st.failure=reason; return false;};
    const double D=q.fluid.D, tau=q.fluid.tau;
    const Field S={q.fluid.S[0],q.fluid.S[1],q.fluid.S[2]};
    if (!finite(S) || !finite(q.B) || !std::isfinite(tau) || !std::isfinite(D))
        return fail(RecoveryFailure::NonFiniteInput);
    if (!(D>0)) return fail(RecoveryFailure::NonPositiveDensity);
    if (!validGas(eos)) return fail(RecoveryFailure::UnphysicalResult);
    const double b2=dot(q.B,q.B), sb=dot(S,q.B);
    MagneticPrimitive p{};
    p.B=q.B;
    if (q.B==Field{}) {
        if (!conservedToPrimitive(q.fluid,eos,p.fluid,st)) return false;
        out=p;
        return true;
    }
    if (!std::isfinite(b2) || !std::isfinite(sb)) return fail(RecoveryFailure::NonFiniteInput);
    if (tau<0.5*b2) return fail(RecoveryFailure::UnphysicalResult);

    // Z = rho h W^2. On the physical branch v^2 decreases and
    // h increases with Z. Superluminal or sub-cold trials lie below it.
    auto trial=[&](double z,double& residual) {
        Field v;
        for (int i=0;i<3;++i) v[i]=(S[i]+(sb/z)*q.B[i])/(z+b2);
        const double v2=dot(v,v);
        if (!(v2<1)) return false;
        const double invW=std::sqrt(1-v2);
        p.fluid.rho=D*invW;
        p.fluid.u=invW*(z*invW-D)/eos.gamma();
        const auto electric=cross(q.B,v);
        residual=(z-D)-eos.pressure(p.fluid.rho,p.fluid.u)
                 +0.5*dot(electric,electric)-(tau-0.5*b2);
        for (int i=0;i<3;++i) p.fluid.utilde[i]=v[i]/invW;
        return p.fluid.u>=0 && std::isfinite(residual);
    };
    double low=D, high=2*(D+tau);
    double f=0;
    if (!std::isfinite(high) || !trial(high,f) || f<0) return fail(RecoveryFailure::BracketFailed);
    st.usedBisection=true;
    for (int i=0;i<128;++i) {
        const double mid=low+0.5*(high-low);
        if (mid==low || mid==high) break;
        ++st.iterations;
        if (trial(mid,f) && f>=0) high=mid;
        else low=mid;
    }
    // A bracket can collapse on h=1 for an impossible energy. Check the
    // original energy equation before committing the candidate.
    if (!trial(high,f)) return fail(RecoveryFailure::UnphysicalResult);
    st.residual=std::abs(f);
    const double tolerance=64*std::numeric_limits<double>::epsilon()*(D+tau+high);
    if (st.residual>tolerance) return fail(RecoveryFailure::UnphysicalResult);
    st.lorentzFactor=lorentzFactor(p.fluid);
    st.coldAtMachinePrecision=p.fluid.u<=tolerance;
    st.converged=true;
    out=p;
    return true;
}

std::array<double,8> magneticFlux(const MagneticPrimitive& p,const MagneticConserved& q,
                                  const IdealGasEOS& eos,int dir) {
    if (dir<0 || dir>2) throw std::invalid_argument("Invalid flux direction");
    const Field v=velocity(p.fluid), e=cross(p.B,v);
    const double pressure=eos.pressure(p.fluid.rho,p.fluid.u);
    const double em=0.5*(dot(e,e)+dot(p.B,p.B));
    const double inertia=(p.fluid.rho+p.fluid.u+pressure)*lorentzFactor(p.fluid);
    std::array<double,8> f{};
    f[0]=q.fluid.D*v[dir];
    f[4]=q.fluid.S[dir]-f[0];
    for (int i=0;i<3;++i) {
        f[1+i]=inertia*p.fluid.utilde[i]*v[dir]-p.B[i]*p.B[dir]-e[i]*e[dir]
               +(i==dir?pressure+em:0);
        f[5+i]=v[dir]*p.B[i]-v[i]*p.B[dir];
    }
    return f;
}
}
