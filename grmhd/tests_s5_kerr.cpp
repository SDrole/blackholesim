#include "FiniteVolumeMHD.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace grmhd;
namespace {
// Independent stationary Schwarzschild atmosphere. A radial monopole is
// current-free in this shell, so its Lorentz force vanishes in the continuum.
MagneticPrimitive shell(double r,double) {
    const double h=1.2/std::sqrt(1-2/r);
    const double rho=std::pow((h-1)/.4,3);
    const double ut=1/std::sqrt(1-2/r);
    return {{rho,.75*rho*(h-1),{2/(r+2)*ut,0,0}},
            {15/(r*r*std::sqrt(1+2/r)),0,0}};
}
double shellError(int n) {
    const AxisGrid g{n,n/2,4,12,0.6,2.5,0};
    FiniteVolumeMHD solver(g,4./3,shell);
    solver.advanceTo(0.6);
    double err=0,count=0;
    for(int j=0;j<g.nt;++j) for(int i=0;i<n;++i) {
        const double r=4+(i+.5)*8/n,th=.6+(j+.5)*1.9/g.nt;
        if (r<5.5 || r>10.5 || th<.9 || th>2.2) continue;
        const auto& p=solver.cell(i,j);
        const auto ref=shell(r,th);
        err+=std::abs(p.fluid.rho/ref.fluid.rho-1)+std::abs(p.fluid.u/ref.fluid.u-1)
            +std::abs(p.B[0]/ref.B[0]-1);
        ++count;
    }
    std::cout<<"shell n="<<n<<" mean_sum_errors="<<err/count<<" div="<<solver.peakDivergence()<<"\n";
    if(solver.peakDivergence()>2e-11) throw std::runtime_error("Densitized divergence");
    return err/count;
}
// Direct projection of T^mu_nu in coordinates, including the mixed r-phi terms.
void tensorCheck() {
    KerrSchild ks(1,.94);
    const IdealGasEOS eos(4./3);
    MagneticPrimitive p{{1,.4,{.18,-.04,.26}},{.7,.2,-.14}};
    double worst=0;
    for(double r:{1.2,2.,6.}) {
        const double th=1.2;
        Metric4 m;
        if(!ks.metricAt(r,th,m)) throw std::runtime_error("metric");
        KerrMHDPoint point(ks,r,th,true);
        const double alpha=1/std::sqrt(-m.ginv[0][0]);
        double W2=1,bu=0,B2=0;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            W2+=m.g[i+1][j+1]*p.fluid.utilde[i]*p.fluid.utilde[j];
            bu+=m.g[i+1][j+1]*p.fluid.utilde[i]*p.B[j];
            B2+=m.g[i+1][j+1]*p.B[i]*p.B[j];
        }
        double u[4]={std::sqrt(W2)/alpha},b[4]={bu/alpha};
        for(int i=1;i<4;++i) {
            u[i]=p.fluid.utilde[i-1]-alpha*alpha*m.ginv[0][i]*u[0];
            b[i]=(p.B[i-1]+bu*u[i])/std::sqrt(W2);
        }
        const double b2=(B2+bu*bu)/W2;
        for(int mu=0;mu<4;++mu) {
            const auto q=mu==0?point.conserved(p,eos):point.faceFlux(p,p,eos,mu-1);
            const double mass=m.sqrtNegG*p.fluid.rho*u[mu];
            for(int nu=0;nu<4;++nu) {
                double mixed=0;
                for(int j=0;j<4;++j) mixed+=m.g[j][nu]*((1+4.*.4/3+b2)*u[mu]*u[j]-b[mu]*b[j]);
                if(mu==nu) mixed+=.4/3+b2/2;
                const double exact=nu==0?-m.sqrtNegG*mixed-mass:m.sqrtNegG*mixed;
                worst=std::max(worst,std::abs(q[nu==0?4:nu]-exact)/(1+std::abs(exact)));
            }
            for(int j=1;j<4;++j) {
                const double exact=m.sqrtNegG*(u[mu]*b[j]-u[j]*b[mu]);
                worst=std::max(worst,std::abs(q[4+j]-exact)/(1+std::abs(exact)));
            }
        }
    }
    std::cout<<"Kerr tensor error="<<worst<<"\n";
    if (!(worst<1e-12)) throw std::runtime_error("Coordinate projection failed");
}
}
int main() {
    try {
        tensorCheck();
        const auto a=shellError(24),b=shellError(48),c=shellError(96);
        return a>2*b && b>2*c && c<.001?0:1;
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
