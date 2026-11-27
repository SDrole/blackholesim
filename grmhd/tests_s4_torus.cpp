#include "TorusReference.hpp"
#include "LiveDiagnostics.hpp"
#include "AxisGRHD.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace grmhd_test;
struct Zone {
    double density=0,pressure=0,rSpeed=0,tSpeed=0,norm=0,pNorm=0;
    void add(const grmhd::PrimitiveState& v,const grmhd::PrimitiveState& ref,
             double volume,double vr,double vt) {
        norm+=volume*ref.rho;
        pNorm+=volume*ref.u;
        density+=volume*std::abs(v.rho-ref.rho);
        pressure+=volume*std::abs(v.u-ref.u);
        rSpeed+=volume*ref.rho*vr*vr;
        tSpeed+=volume*ref.rho*vt*vt;
    }
    void finish() {
        if (!(norm>0 && pNorm>0)) throw std::runtime_error("Empty measurement region");
        density/=norm; pressure/=pNorm;
        rSpeed=std::sqrt(rSpeed/norm); tSpeed=std::sqrt(tSpeed/norm);
    }
};
struct Errors {Zone core,surface; double rPeak,thetaPeak,budget; long long coreFloors=0,surfaceFloors=0;};
double offset(double l,double c,double r) {
    return c>0.5*(l+r)?0.5*(l-r)/(l-2*c+r):0;
}

std::pair<double,double> pressureMaximum(const grmhd::AxisGRHD& sim,int nr,int nt) {
    int iMax=0,jMax=0;
    for (int j=0;j<nt;++j) for (int i=0;i<nr;++i)
        if (sim.primitive(i,j).u>sim.primitive(iMax,jMax).u) {iMax=i; jMax=j;}
    if (iMax==0 || jMax==0 || iMax==nr-1 || jMax==nt-1)
        throw std::runtime_error("Peak at boundary");
    const double center=sim.primitive(iMax,jMax).u;
    return {sim.radius(iMax)+(sim.radius(1)-sim.radius(0))*
                offset(sim.primitive(iMax-1,jMax).u,center,sim.primitive(iMax+1,jMax).u),
            sim.theta(jMax)+(sim.theta(1)-sim.theta(0))*
                offset(sim.primitive(iMax,jMax-1).u,center,sim.primitive(iMax,jMax+1).u)};
}

Errors measureZones(const Torus& torus,const grmhd::AxisGRHD& sim,int n,int nt,std::ostream* file) {
    Errors e{};
    for (int j=0;j<nt;++j) for (int i=0;i<n;++i) {
        const double r=sim.radius(i),th=sim.theta(j);
        const auto ref=torus(r,th);
        const auto& v=sim.primitive(i,j);
        const double rho=torus.density(r,th);
        if (file) *file<<r<<','<<th<<','<<rho<<','<<ref.rho<<','<<v.rho<<'\n';
        if (rho<=0) continue;
        (rho>=0.1?e.coreFloors:e.surfaceFloors)+=sim.thermalFloorCounts()[j*n+i];
        const double st=std::sin(th),ct=std::cos(th),sigma=r*r+spin*spin*ct*ct,b=2*r/sigma;
        const double W=std::sqrt(1+(1+b)*v.utilde[0]*v.utilde[0]+sigma*v.utilde[1]*v.utilde[1]
                    +Circular(r,th).gpp*v.utilde[2]*v.utilde[2]
                    -2*spin*st*st*(1+b)*v.utilde[0]*v.utilde[2]);
        const double ur=v.utilde[0]-b*W/std::sqrt(1+b);
        auto& zone=rho>=0.1?e.core:e.surface;
        zone.add(v,ref,sigma*st*std::sqrt(1+b),ur,std::sqrt(sigma)*v.utilde[1]);
    }
    e.core.finish(); e.surface.finish();
    return e;
}

Errors run(const Torus& torus,int n,double orbits,bool faulty,const std::string& csv) {
    const auto start=std::chrono::steady_clock::now();
    const int nt=3*n/5;
    grmhd::AxisGrid grid{n,nt,4,46,0.6,pi-0.6,spin};
    grmhd::AxisGRHD sim(grid,gammaGas,torus);
    const double m0=sim.mass();
    if (faulty) sim.reduceCentrifugalSourceForTest();
    const auto initialPeak=pressureMaximum(sim,n,nt);
    double maxRadialShift=0, maxPolarShift=0;
    const int samples=std::max(1,static_cast<int>(std::ceil(4*orbits)));
    for (int k=1;k<=samples;++k) {
        sim.advanceTo((orbits*2*pi/torus.omegaK)*k/samples);
        const auto peak=pressureMaximum(sim,n,nt);
        if (liveDiagnostics()) {
            const auto& d=sim.diagnostics();
            std::cout<<"@step grid="<<n<<'x'<<nt<<" x="<<orbits*k/samples<<" end="<<orbits<<" axis=T"
                     <<" r_peak="<<peak.first<<" theta_peak="<<peak.second<<" steps="<<d.steps
                     <<" density_floors="<<d.densityFloors<<" thermal_floors="<<d.energyFloors
                     <<" mass_residual="<<(sim.mass()-m0-d.boundaryMass-d.floorMass)/m0<<'\n';
            const auto zones=measureZones(torus,sim,n,nt,nullptr);
            for (bool core:{true,false}) {
                const auto& z=core?zones.core:zones.surface;
                std::cout<<"@zone region="<<(core?"core":"surface")<<" rho_L1="<<z.density
                         <<" p_L1="<<z.pressure<<" rms_ur="<<z.rSpeed<<" rms_polar="<<z.tSpeed
                         <<" floors="<<(core?zones.coreFloors:zones.surfaceFloors)<<'\n';
            }
        }
        maxRadialShift=std::max(maxRadialShift,std::abs(peak.first-initialPeak.first));
        maxPolarShift=std::max(maxPolarShift,std::abs(peak.second-initialPeak.second));
    }
    std::ofstream file;
    if (!csv.empty()) {
        file.open(csv);
        if (!file) throw std::runtime_error("Cannot write density map");
        file<<"r,theta,rho_torus,rho0,rho\n"<<std::setprecision(12);
    }
    auto e=measureZones(torus,sim,n,nt,file.is_open()?&file:nullptr);
    const auto peak=pressureMaximum(sim,n,nt);
    e.rPeak=peak.first;
    e.thetaPeak=peak.second;
    const auto& d=sim.diagnostics();
    e.budget=(sim.mass()-m0-d.boundaryMass-d.floorMass)/m0;
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"N="<<n<<"x"<<nt<<" orbits="<<orbits<<" faulty="<<faulty<<" steps="<<d.steps
             <<" seconds="<<seconds<<"\n";
    for (const auto& z:{e.core,e.surface}) std::cout<<"  rho p rms_ur rms_polar "<<z.density<<' '
        <<z.pressure<<' '<<z.rSpeed<<' '<<z.tSpeed<<"\n";
    std::cout<<"  r_peak="<<e.rPeak<<" theta_peak="<<e.thetaPeak<<" mass_change="<<(sim.mass()-m0)/m0
             <<" boundary="<<d.boundaryMass/m0<<" floor_mass="<<d.floorMass/m0<<" residual="<<e.budget
             <<" floors="<<d.densityFloors<<','<<d.energyFloors
             <<" core_surface_thermal="<<e.coreFloors<<','<<e.surfaceFloors
             <<" recovery="<<d.recoveryFailures<<"\n";
    std::cout<<"  initial_peak="<<initialPeak.first<<','<<initialPeak.second
             <<" max_peak_displacement="<<maxRadialShift<<','<<maxPolarShift<<"\n";
    if (!(std::abs(e.budget)<1e-10 && d.recoveryFailures==0)) throw std::runtime_error("Mass/recovery contract");
    if (!faulty && !(e.coreFloors==0 && maxRadialShift<sim.radius(1)-sim.radius(0) &&
                     maxPolarShift<sim.theta(1)-sim.theta(0)))
        throw std::runtime_error("Core floor or pressure peak displacement");
    return e;
}
}

int main(int argc,char** argv) {
    try {
        Torus torus;
        torus.verify();
        if (argc>1 && std::string(argv[1])=="--pilot") {
            run(torus,40,0.125,false,""); return 0;
        }
        if (argc>1 && std::string(argv[1])=="--control") {
            auto e=run(torus,80,1,true,"");
            return e.core.rSpeed>0.003 && e.core.density>0.05?0:1;
        }
        if (argc==2 && std::string(argv[1])=="--long") {
            auto e=run(torus,80,4,false,"");
            return e.core.density<0.05 && e.core.pressure<0.08?0:1;
        }
        if (argc!=1 && !(argc==3 && std::string(argv[1])=="--map")) return 2;
        auto a=run(torus,40,1,false,"");
        auto b=run(torus,80,1,false,"");
        auto c=run(torus,120,1,false,argc==3?argv[2]:"");
        return b.core.density<a.core.density && b.core.pressure<a.core.pressure &&
               c.core.density<b.core.density && c.core.pressure<b.core.pressure &&
               c.surface.density<b.surface.density && b.surface.density<a.surface.density &&
               c.surface.pressure<b.surface.pressure && b.surface.pressure<a.surface.pressure &&
               c.surface.pressure<0.03 && c.surface.rSpeed<0.01 && c.surface.tSpeed<0.01 &&
               c.core.density<0.01 && c.core.pressure<0.015 && c.core.rSpeed<0.003 &&
               c.core.tSpeed<0.003 && std::abs(c.rPeak-rPeak)<0.6?0:1;
    } catch(const std::exception& e) {std::cerr<<e.what()<<"\n"; return 1;}
}
