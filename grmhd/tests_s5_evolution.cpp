#include "FiniteVolumeMHD.hpp"
#include "LiveDiagnostics.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace grmhd;
namespace {
const double pi=std::acos(-1.0);
MagneticPrimitive wave(double x,double y,double time) {
    // Tangential field and normal velocity. Uniform total comoving
    // pressure makes this an exact translated entropy/magnetic profile.
    const double phase=2*pi*(x+2*y-0.8*time);
    const double b=0.2+0.1*std::sin(phase);
    const double w=1/std::sqrt(1-0.16*0.16-0.32*0.32);
    return {{1+0.15*std::cos(phase),3*(1-2.5*b*b/(w*w)),{0.16*w,0.32*w,0}},
             {2*b,-b,0}};
}
double transport(int n,bool raw,int steps) {
    FiniteVolumeMHD solver(n,2*n,4./3,[](double x,double y){return wave(x,y,0);});
    if (raw) solver.disableCTForTest();
    const double end=0.375;
    for (int i=0;i<steps;++i) {
        solver.step(end/steps);
        if (grmhd_test::liveDiagnostics() && (i+1)%(steps/16)==0)
            std::cout<<"@step grid="<<n<<'x'<<2*n<<(raw?"-sans_CT":"-CT")
                     <<" x="<<solver.time()<<" end="<<end<<" axis=t steps="<<i+1
                     <<" div="<<solver.peakDivergence()<<'\n';
    }
    double err=0,staticError=0;
    for (int j=0;j<2*n;++j) for (int i=0;i<n;++i) {
        const double x=(i+0.5)/n,y=(j+0.5)/(2*n);
        const double field=solver.cell(i,j).B[0];
        err+=std::abs(field-wave(x,y,end).B[0]);
        staticError+=std::abs(field-wave(x,y,0).B[0]);
    }
    err/=2*n*n;
    const double peak=solver.peakDivergence();
    std::cout<<"wave nx="<<n<<" steps="<<steps<<" raw="<<raw<<" L1_Bx="<<err
             <<" peak_div="<<peak<<" stationary_control="<<staticError/(2*n*n)<<"\n";
    if (raw ? !(peak>1e-4) : !(peak<2e-11 && staticError/(2*n*n)>3*err))
        throw std::runtime_error("Induction constraint or translation failed");
    return err;
}
MagneticPrimitive gas(double rho,double pressure,double ux,double uy,double bx,double by) {
    return {{rho,3*pressure,{ux,uy,0}},{bx,by,0}};
}
double singleShock(int n,bool fast) {
    const auto l=fast?gas(1,1,25,0,20,25.02):gas(1,10,1.53,0,10,18.28);
    const auto r=fast?gas(25.48,367.5,1.091,.3923,20,49):gas(3.323,55.36,.9571,-.6822,10,14.49);
    const double speed=fast?.2:.5,end=.25;
    FiniteVolumeMHD solver(n,1,4./3,[&](double x,double){return x<.5?l:r;});
    solver.advanceTo(end);
    double error=0;
    for (int i=0;i<n;++i) {
        const auto& ref=(i+.5)/n<.5+speed*end?l:r;
        const auto& p=solver.cell(i);
        error+=std::abs((p.fluid.rho-ref.fluid.rho)/(r.fluid.rho-l.fluid.rho));
    }
    std::cout<<(fast?"fast":"slow")<<" n="<<n<<" L1_jump="<<error/n<<"\n";
    return error/n;
}
void tube(int n,bool transverse) {
    const auto l=transverse?gas(1,30,0,0,0,20):gas(1,1000,0,0,1,0);
    const auto r=transverse?gas(.1,1,0,0,0,0):gas(.1,1,0,0,1,0);
    FiniteVolumeMHD solver(n,1,4./3,[&](double x,double){return x<.5?l:r;});
    solver.advanceTo(.35);
    // Sample inside the left star plateau, away from its rarefaction and contact.
    const auto& p=solver.cell(static_cast<int>(n*(.5+.35*(transverse?.66:.81))));
    const double w=lorentzFactor(p.fluid),vx=p.fluid.utilde[0]/w;
    const double pressure=p.fluid.u/3+.5*(p.B[0]*p.B[0]+p.B[1]*p.B[1]/(w*w));
    const double pStar=transverse?16.11:29.27,vStar=transverse?.8497:.9115;
    const double rhoStar=transverse?.2410:.06984;
    std::cout<<"tube="<<(transverse?2:1)<<" n="<<n<<" rho="<<p.fluid.rho<<" ptot="<<pressure
             <<" vx="<<vx<<" By="<<p.B[1]<<"\n";
    if (!(std::abs(pressure/pStar-1)<.03 && std::abs(vx-vStar)<.01 &&
          std::abs(p.fluid.rho/rhoStar-1)<.04 && (!transverse || std::abs(p.B[1]/9.141-1)<.04)))
        throw std::runtime_error("Published star state mismatch");
}
}
int main(int argc,char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="ct") {
            transport(12,false,2048);
            transport(12,true,2048);
            const double a=transport(16,false,64),b=transport(32,false,128),c=transport(64,false,256);
            return a>2.8*b && b>2.8*c && c<.003?0:1;
        }
        if (argc!=2 || std::string(argv[1])!="shocks") return 2;
        for (bool fast:{false,true}) {
            const double a=singleShock(128,fast),b=singleShock(256,fast),c=singleShock(512,fast);
            if (!(c<b && b<a && c<.025)) return 1;
        }
        for (bool transverse:{false,true}) for (int n:{512,1024}) tube(n,transverse);
        return 0;
    } catch (const std::exception& ex) {std::cerr<<ex.what()<<"\n"; return 1;}
}

