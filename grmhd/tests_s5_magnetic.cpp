#include "MagneticFluid.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using namespace grmhd;
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    std::ifstream input(argv[1]);
    std::string header;
    std::getline(input,header);
    const IdealGasEOS eos(4./3);
    int cases=0,hydro=0,iterations=0;
    double uErr=0,pErr=0,fErr=0,control=0,maxSigma=0;
    std::size_t flagged=0;
    MagneticPrimitive p;
    while (input>>p.fluid.rho>>p.fluid.u) {
        for (double& x:p.fluid.utilde) input>>x;
        for (double& x:p.B) input>>x;
        MagneticConserved oracle;
        oracle.B=p.B;
        input>>oracle.fluid.D;
        for (double& x:oracle.fluid.S) input>>x;
        input>>oracle.fluid.tau;
        std::array<double,8> referenceFlux;
        for (double& x:referenceFlux) input>>x;
        if (!input) return 2;
        MagneticConserved q;
        if (!magneticConserved(p,eos,q)) return 1;
        const double scale=oracle.fluid.D+oracle.fluid.tau;
        auto check=[scale](double x,double y){return std::abs(x-y)/scale;};
        uErr=std::max({uErr,check(q.fluid.tau,oracle.fluid.tau),check(q.fluid.D,oracle.fluid.D)});
        for (int i=0;i<3;++i) uErr=std::max(uErr,check(q.fluid.S[i],oracle.fluid.S[i]));
        const auto flux=magneticFlux(p,q,eos,0);
        for (int i=0;i<8;++i) fErr=std::max(fErr,check(flux[i],referenceFlux[i]));
        RecoveryStatus st;
        MagneticPrimitive recovered;
        if (!magneticPrimitive(oracle,eos,recovered,st) || recovered.B!=p.B) {
            std::cerr<<"Oracle inversion failed at "<<cases<<" "<<toString(st.failure)<<"\n";return 1;
        }
        pErr=std::max({pErr,std::abs(recovered.fluid.u/p.fluid.u-1),
                      std::abs(recovered.fluid.rho/p.fluid.rho-1)});
        const double w=lorentzFactor(p.fluid);
        double b2=0,bu=0;
        for (int i=0;i<3;++i) {
            pErr=std::max(pErr,std::abs(recovered.fluid.utilde[i]-p.fluid.utilde[i])/w);
            b2+=p.B[i]*p.B[i];
            bu+=p.B[i]*p.fluid.utilde[i];
        }
        if (w>60) maxSigma=std::max(maxSigma,(b2+bu*bu)/(w*w*p.fluid.rho));
        iterations=std::max(iterations,st.iterations);
        flagged+=st.coldAtMachinePrecision;
        if (p.B==Field{}) {
            const auto flat=primitiveToConserved(p.fluid,eos);
            if (q.fluid.D!=flat.D || q.fluid.tau!=flat.tau) return 1;
            for (int i=0;i<3;++i) if(q.fluid.S[i]!=flat.S[i]) return 1;
            ++hydro;
        } else {
            // Omit the electromagnetic momentum flux while keeping the same oracle.
            const double hydroStress=(p.fluid.rho+p.fluid.u*eos.gamma())*
                                     p.fluid.utilde[0]*p.fluid.utilde[1];
            control=std::max(control,check(hydroStress,referenceFlux[2]));
        }
        ++cases;
    }
    int rejected=0;
    // At fixed fluid state, both Maxwell contributions to S and tau are
    // quadratic in field amplitude. Follow that branch down to roundoff.
    MagneticPrimitive weak{{1,.5,{.3,-.4,.2}},{}};
    MagneticConserved zero;
    if (!magneticConserved(weak,eos,zero)) return 1;
    double deltaAtOne=0,weakError=0;
    for (double amplitude:{1.,.1,.01,.001,.0001,1e-6,1e-7}) {
        weak.B={amplitude,-2*amplitude,3*amplitude};
        MagneticConserved q;
        MagneticPrimitive restored;
        RecoveryStatus st;
        if (!magneticConserved(weak,eos,q) || !magneticPrimitive(q,eos,restored,st)) return 1;
        const double delta=q.fluid.tau-zero.fluid.tau;
        if (amplitude==1) deltaAtOne=delta;
        weakError=std::max(weakError,std::abs(delta-amplitude*amplitude*deltaAtOne));
        if (std::abs(restored.fluid.u/weak.fluid.u-1)>1e-13) return 1;
    }
    MagneticConserved bad;
    bad.fluid.D=1;bad.B={1,0,0};bad.fluid.tau=1;
    for (int i=0;i<5;++i) {
        auto trial=bad;
        if (i==0) trial.fluid.D=0;
        if (i==1) trial.fluid.tau=0.25;
        if (i==2) trial.fluid.S[1]=20;
        if (i==3) trial.B[2]=std::numeric_limits<double>::quiet_NaN();
        if (i==4) trial.fluid.S[0]=std::numeric_limits<double>::infinity();
        RecoveryStatus st;
        MagneticPrimitive saved;
        saved.fluid.rho=77; saved.B={3,2,1};
        if (!magneticPrimitive(trial,eos,saved,st) && st.failure!=RecoveryFailure::None &&
            saved.fluid.rho==77 && saved.B==Field{3,2,1}) ++rejected;
    }
    std::cout<<"cases="<<cases<<" B0="<<hydro<<" U_err="<<uErr<<" flux_err="<<fErr
             <<" primitive_err="<<pErr<<" max_sigma_at_W70="<<maxSigma<<" iterations="<<iterations
             <<" cold="<<flagged<<" rejected="<<rejected<<" no_Maxwell_shear="<<control
             <<" weak_field_abs="<<weakError<<"\n";
    return cases==900 && hydro==180 && rejected==5 && uErr<2e-14 && fErr<2e-14 &&
           pErr<2e-6 && control>0.1 && maxSigma>1e6 && flagged==0 && weakError<2e-14?0:1;
}

