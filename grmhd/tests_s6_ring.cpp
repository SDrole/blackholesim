#include "FiniteVolumeMHD.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace grmhd;
namespace {
double transport(int n) {
    const double pi=std::acos(-1.), radius=3, theta=1.1, spin=.94;
    const KerrSchild metric(1,spin);
    Metric4 g;
    if (!metric.metricAt(radius,theta,g)) throw std::runtime_error("Ring metric");
    const MagneticPrimitive background{{1,.6,{.45,.05,.22}},{.24,.1,.03}};
    double W2=1;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j)
        W2+=g.g[i+1][j+1]*background.fluid.utilde[i]*background.fluid.utilde[j];
    const double omega=background.fluid.utilde[2]/std::sqrt(-g.ginv[0][0]*W2);
    auto rho=[](double phi){return 1+.25*std::cos(phi)+.1*std::sin(2*phi);};
    FiniteVolumeMHD solver(AzimuthRing{n,radius,theta,spin},4./3,[&](double phi) {
        auto p=background; p.fluid.rho=rho(phi); return p;
    });
    const double mass0=solver.mass(), end=1.25*2*pi/omega;
    solver.advanceTo(end);
    double l1=0,seam=0,wrong=0;
    int seamCells=0;
    for (int i=0;i<n;++i) {
        const double phi=(i+.5)*2*pi/n;
        const auto& p=solver.cell(i);
        const double err=std::abs(p.fluid.rho-rho(phi-end*omega));
        l1+=err/n;
        wrong+=std::abs(p.fluid.rho-rho(phi))/n;
        if (phi<pi/8 || phi>2*pi-pi/8) {seam+=err;++seamCells;}
        if (std::abs(p.B[2]-background.B[2])>1e-13) throw std::runtime_error("Normal field");
    }
    const double residual=std::abs(solver.mass()/mass0-1);
    std::cout<<"ring n="<<n<<" omega="<<omega<<" L1="<<l1<<" seam_L1="<<seam/seamCells
             <<" frozen="<<wrong<<" mass_residual="<<residual<<"\n";
    if (!(residual<1e-12 && seam/seamCells<.05 && wrong>4*l1))
        throw std::runtime_error("Azimuthal periodic transport");
    return l1;
}
}
int main() {
    try {
        const double a=transport(48),b=transport(96),c=transport(192);
        return a>2.5*b && b>2.5*c && c<.003?0:1;
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
