#include "FiniteVolumeMHD.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace grmhd;
MagneticPrimitive gas(double rho,double pressure,double ux,double uy,double bx,double by) {
    return {{rho,3*pressure,{ux,uy,0}},{bx,by,0}};
}
MagneticPrimitive alfven(double x,double time) {
    // k^mu = b^mu + sqrt(rho*h+b^2) u^mu is constant for this right-going simple wave.
    const double q=std::sqrt(23.), mu=3/q, a=(q-3*mu)/3, k=mu*mu+a*a-1;
    double s=std::clamp((x-.45-mu*time)/.1,0.,1.);
    const double angle=std::acos(-1.)*s*s*(3-2*s);
    const double d=(1-std::cos(angle))/k, uz=std::sin(angle)/std::sqrt(k);
    return {{1,3,{mu*d,a*d,uz}},{3,3*(1+d)-q*a*d,-q*uz}};
}
double waveError(int n) {
    FiniteVolumeMHD solver(n,1,4./3,[](double x,double){return alfven(x,0);});
    solver.advanceTo(.25);
    double error=0;
    for (int i=0;i<n;++i) {
        const auto ref=alfven((i+.5)/n,.25);
        const auto& p=solver.cell(i);
        error+=(std::abs(ref.B[1]-p.B[1])+std::abs(ref.B[2]-p.B[2]))/10;
    }
    std::cout<<"Alfven N="<<n<<" L1="<<error/n<<"\n";
    return error/n;
}
enum class Problem {SwitchOn,SwitchOff,Compound,Collision};
std::vector<double> discontinuity(int n,Problem kind) {
    MagneticPrimitive l,r;
    switch (kind) {
    case Problem::SwitchOn:
        l=gas(.00178,.1,-.765,-1.386,1,1.022);r=gas(.01,1,0,0,1,0);break;
    case Problem::SwitchOff:
        l=gas(.1,1,-2,0,2,0);r=gas(.562,10,-.212,-.590,2,4.710);break;
    case Problem::Compound:
        l=gas(1,1,0,0,3,3);r=gas(1,1,3.70,5.76,3,-6.857);break;
    case Problem::Collision:
        l=gas(1,1,5,0,10,10);r=gas(1,1,-5,0,10,-10);break;
    }
    FiniteVolumeMHD solver(n,1,4./3,[&](double x,double){return x<.5?l:r;});
    solver.advanceTo(.25);
    std::vector<double> profile;
    double entropyError=0;
    for (int i=0;i<n;++i) {
        const auto& p=solver.cell(i);
        if (!(p.fluid.rho>0 && p.fluid.u>0 && p.B[0]==l.B[0] && p.B[2]==0))
            throw std::runtime_error("Planar admissibility failed");
        profile.push_back(p.B[1]);
        if (kind==Problem::SwitchOn || kind==Problem::SwitchOff)
            entropyError+=std::abs(p.fluid.u/r.fluid.u*std::pow(r.fluid.rho/p.fluid.rho,4./3)-1)/n;
    }
    if (kind==Problem::SwitchOn || kind==Problem::SwitchOff) {
        std::cout<<"rarefaction N="<<n<<" entropy_L1="<<entropyError<<"\n";
        if (!(entropyError<.1)) throw std::runtime_error("Rarefaction entropy mismatch");
    }
    if (kind==Problem::Collision) {
        // Left central plateau. Avoid the stationary numerical wall-heating layer.
        const auto& p=solver.cell(static_cast<int>(n*(.5-.25*.05)));
        const double w=lorentzFactor(p.fluid), uB=p.fluid.utilde[0]*p.B[0]+p.fluid.utilde[1]*p.B[1];
        const double pt=p.fluid.u/3+.5*(p.B[0]*p.B[0]+p.B[1]*p.B[1]+uB*uB)/(w*w);
        std::cout<<"collision N="<<n<<" rho="<<p.fluid.rho<<" ptot="<<pt
                 <<" vy="<<p.fluid.utilde[1]/w<<"\n";
        if (n>=512 && !(std::abs(pt/281.9-1)<.08 && std::abs(p.fluid.utilde[1]/w+.6811)<.05))
            throw std::runtime_error("Collision plateau mismatch");
    }
    return profile;
}
double difference(const std::vector<double>& coarse,const std::vector<double>& fine) {
    double error=0;
    for (size_t i=0;i<coarse.size();++i) error+=std::abs(coarse[i]-.5*(fine[2*i]+fine[2*i+1]));
    return error/coarse.size();
}
}
int main() {
    try {
        const double a=waveError(128),b=waveError(256),c=waveError(512);
        if (!(b<a && c<b && c<.02)) return 1;
        for (Problem kind:{Problem::SwitchOn,Problem::SwitchOff,Problem::Compound,Problem::Collision}) {
            const auto low=discontinuity(256,kind),medium=discontinuity(512,kind),fine=discontinuity(1024,kind);
            const double e1=difference(low,medium), e2=difference(medium,fine);
            std::cout<<"problem="<<static_cast<int>(kind)<<" L1_By_grid_difference="<<e1<<","<<e2<<"\n";
            if (!(e2<e1 && e1>0)) return 1;
        }
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n"; return 1;}
    return 0;
}
