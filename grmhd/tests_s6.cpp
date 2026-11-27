#include "FiniteVolumeMHD.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace grmhd;

int main() {
    try {
        MHDLimits limits{true,.01,.003,20,3};
        MagneticPrimitive raw{{.0001,.0001,{2,4,7}},{4,-1,5}};
        auto p=raw;
        LimitCounts c;
        if (!applyLimits(p,limits,c) || c.energy!=1 || c.sigma!=1 || c.density!=1 ||
            c.lorentz!=1 || p.B!=raw.B) return 1;
        const double w=lorentzFactor(p.fluid);
        double b2=0,bu=0;
        for(int i=0;i<3;++i){b2+=p.B[i]*p.B[i];bu+=p.B[i]*p.fluid.utilde[i];}
        const double sigma=(b2+bu*bu)/(w*w*p.fluid.rho);
        if (!(std::abs(w-3)<1e-12 && std::abs(sigma-20)<1e-12 && p.fluid.u==.003)) return 1;
        MagneticConserved q,qNew;
        const IdealGasEOS eos(4./3);
        if (!magneticConserved(p,eos,q)) return 1;
        q.fluid.tau=-3;
        MagneticPrimitive corrected;
        RecoveryStatus st;
        if (magneticPrimitive(q,eos,corrected,st) || !thermalBoundaryState(q,eos,.01,corrected) ||
            !magneticConserved(corrected,eos,qNew)) return 1;
        double ds=0;
        for(int i=0;i<3;++i) ds=std::max(ds,std::abs(q.fluid.S[i]-qNew.fluid.S[i]));
        if (ds>1e-10 || std::abs(corrected.fluid.u/corrected.fluid.rho-.01)>1e-14) return 1;

        // Cross both coordinate poles and excise inside the outer horizon.
        AxisGrid grid{24,24,1.4,8,0,std::acos(-1.),.6};
        FiniteVolumeMHD solver(grid,4./3,[](double r,double th) {
            // A regular radial field with sqrt(gamma) B^r proportional to sin(theta).
            const double sigma=r*r+.36*std::pow(std::cos(th),2);
            return MagneticPrimitive{{.009,.002,{0,0,0}},
                                     {.4/(sigma*std::sqrt(1+2*r/sigma)),0,0}};
        },limits);
        const auto initial=solver.counts();
        const double m0=solver.mass();
        solver.advanceTo(1.);
        const auto cnt=solver.counts();
        double parity=0;
        for(int i=0;i<grid.nr;++i) for(int j=0;j<grid.nt/2;++j) {
            const auto& a=solver.cell(i,j);const auto& b=solver.cell(i,grid.nt-1-j);
            parity=std::max({parity,std::abs(a.fluid.rho-b.fluid.rho),
                             std::abs(a.fluid.utilde[1]+b.fluid.utilde[1])});
        }
        const double budget=std::abs(solver.mass()-m0-solver.boundaryMass()-
                                     (cnt.massAdded-initial.massAdded))/m0;
        std::cout<<"limits W="<<w<<" sigma="<<sigma<<" thermal_repair_dS="<<ds
                 <<" sphere density="<<cnt.density<<" energy="<<cnt.energy<<" sigma="<<cnt.sigma
                 <<" Wcap="<<cnt.lorentz<<" thermal_repairs="<<cnt.energyRecovery
                 <<" boundary/M="<<solver.boundaryMass()/m0<<" mass_residual="<<budget
                 <<" polar_parity="<<parity<<" div="<<solver.peakDivergence()<<"\n";
        return budget<1e-11 && parity<1e-9 && solver.peakDivergence()<1e-11 &&
               cnt.density>0 && cnt.energy>0?0:1;
    } catch (const std::exception& e){std::cerr<<e.what()<<"\n"; return 1;}
}
