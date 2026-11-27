#include "FiniteVolumeMHD.hpp"
#include "LiveDiagnostics.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace grmhd;
namespace {
// Local unstratified vertical column. Components are (vertical, radial,
// azimuthal). The background differential rotation has been subtracted.
constexpr double gammaGas=4./3, rho0=1, u0=.01, bz=.02;
const double k=2*std::acos(-1.);
const double inertia=rho0+gammaGas*u0+bz*bz;
const double omega=k*bz/std::sqrt(inertia)*4/std::sqrt(15.);

double growth(int n,double shear,double amplitude) {
    const double sigma=.75*omega;
    auto initial=[&](double z,double) {
        const double v=amplitude*std::cos(k*z);
        const double b=amplitude*k*bz/sigma*std::sin(k*z);
        return MagneticPrimitive{{rho0,u0,{0,v,v}},{bz,-b,b}};
    };
    auto rotation=[shear](const MagneticPrimitive& p) {
        // Linear rotating-frame momentum and induction sources. Only the
        // O(amplitude) dynamics is being benchmarked. Include shear work to
        // quadratic order in fluctuations about the uniform background.
        const auto& u=p.fluid.utilde;
        const double invW=1/lorentzFactor(p.fluid);
        MHDState s{};
        s[2]=2*omega*inertia*u[2]*invW;
        s[3]=-(2-shear)*omega*inertia*u[1]*invW;
        s[7]=-shear*omega*p.B[1];
        s[4]=shear*omega*(inertia*u[1]*u[2]*invW*invW-p.B[1]*p.B[2]);
        return s;
    };
    FiniteVolumeMHD solver(n,gammaGas,initial,rotation);
    // Least-squares fit to the signed radial velocity Fourier component.
    double sxy=0,sxx=0,peak=0,maxResidual=0;
    std::array<double,5> logAmplitude{};
    for (int j=0;j<5;++j) {
        const double tOmega=.5*(j+1);
        solver.advanceTo(tOmega/omega);
        double mode=0;
        for (int i=0;i<n;++i) {
            const auto& p=solver.cell(i).fluid;
            mode+=2./n*p.utilde[1]/lorentzFactor(p)*std::cos(k*(i+.5)/n);
        }
        peak=std::max(peak,std::abs(mode)/amplitude);
        if (grmhd_test::liveDiagnostics()) {
            std::cout<<"@step grid="<<n<<"-q"<<shear<<"-a"<<amplitude<<" x="<<tOmega
                     <<" end=2.5 axis=Omega.t mode_gain="<<mode/amplitude
                     <<" peak_gain="<<peak<<" shear="<<shear<<" seed="<<amplitude;
            if (shear) std::cout<<" analytic_gain="<<std::exp(.75*tOmega);
            std::cout<<'\n';
        }
        if (shear==0) continue;
        if (!(mode>0)) throw std::runtime_error("MRI channel changed phase");
        logAmplitude[j]=std::log(mode/amplitude);
        sxy+=(tOmega-1.5)*logAmplitude[j];
        sxx+=std::pow(tOmega-1.5,2);
        maxResidual=std::max(maxResidual,std::abs(logAmplitude[j]-.75*tOmega));
    }
    const double slope=shear?sxy/sxx:0;
    std::cout<<"column n="<<n<<" q="<<shear<<" seed="<<amplitude<<" peak_gain="<<peak;
    if (shear) std::cout<<" growth/Omega="<<slope<<" max_log_error="<<maxResidual;
    std::cout<<"\n";
    if (!(std::abs(solver.mass()-1)<1e-9 && (shear?peak>3:peak<3)))
        throw std::runtime_error("MRI growth or rigid-rotation control failed");
    return slope;
}
}
int main() {
    try {
        const double a=growth(32,1.5,1e-6),b=growth(64,1.5,1e-6),c=growth(128,1.5,1e-6);
        const double weak=growth(128,1.5,1e-7);
        growth(64,0,1e-6);
        return std::abs(a-.75)>std::abs(b-.75) && std::abs(b-.75)>std::abs(c-.75) &&
               std::abs(c-.75)<.015 && std::abs(c-weak)<1e-4?0:1;
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
