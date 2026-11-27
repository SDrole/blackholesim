#include "FiniteVolumeMHD.hpp"
#include "LiveDiagnostics.hpp"
#include "TorusReference.hpp"
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <fstream>
#include <memory>
#include <sstream>
#include <vector>
#include <string>

using namespace grmhd;
using namespace grmhd_test;
namespace {
struct LoopTorus {
    Torus torus;
    AxisGrid g;
    double dr,dt,normalization=1,quality=0;
    explicit LoopTorus(int n):g{n,2*n/3,1.2,44,0,pi,spin},
        dr((g.rmax-g.rmin)/n),dt(pi/g.nt) {
        double pMax=0,bMax=0;
        for(int j=0;j<g.nt;++j) for(int i=0;i<g.nr;++i) {
            const double r=g.rmin+(i+.5)*dr,th=(j+.5)*dt;
            const auto p=at(r,th);
            const KerrMHDPoint frame(KerrSchild(1,spin),r,th,false);
            const auto local=frame.local(p);
            bMax=std::max(bMax,comovingFieldSquared(local));
            pMax=std::max(pMax,p.fluid.u/3);
        }
        normalization=std::sqrt(2*pMax/(100*bMax));
        std::vector<double> q;
        for(int i=0;i<g.nr;++i) {
            const double r=g.rmin+(i+.5)*dr,th=(g.nt/2+.5)*dt;
            if(r<8 || r>18) continue;
            const auto p=at(r,th);
            const auto local=KerrMHDPoint(KerrSchild(1,spin),r,th,false).local(p);
            const double W=lorentzFactor(local.fluid);
            const auto circular=Circular(r,th);
            const double omega=torus.angularVelocity(circular),ut=circular.timeVelocity(omega);
            const double va=std::abs(local.B[1])/W/std::sqrt(p.fluid.rho+gammaGas*p.fluid.u+comovingFieldSquared(local));
            q.push_back(2*pi*va/(omega*ut*dt*std::sqrt(r*r+spin*spin*std::cos(th)*std::cos(th))));
        }
        std::sort(q.begin(),q.end());
        if(q.empty()) throw std::runtime_error("Empty quality mask");
        quality=q[q.size()/2];
    }
    static double comovingFieldSquared(const MagneticPrimitive& p) {
        double B2=0,bu=0;
        for(int k=0;k<3;++k){B2+=p.B[k]*p.B[k];bu+=p.B[k]*p.fluid.utilde[k];}
        return (B2+bu*bu)/std::pow(lorentzFactor(p.fluid),2);
    }
    double potential(double r,double th) const {
        if (th<1e-14 || pi-th<1e-14) return 0;
        return std::max(0.,torus.density(r,th)-.2);
    }
    MagneticPrimitive at(double r,double th) const {
        const double rho=torus.density(r,th);
        MagneticPrimitive p;
        p.fluid=rho>1e-6?torus(r,th):PrimitiveState{1e-6,1e-8,{0,0,0}};
        // Deterministic pressure perturbation to seed axisymmetric modes.
        if (rho>.1) p.fluid.u*=1+.001*std::sin(3*r)*std::cos(8*th);
        const double ll=potential(r-.5*dr,th-.5*dt),lr=potential(r+.5*dr,th-.5*dt);
        const double ul=potential(r-.5*dr,th+.5*dt),ur=potential(r+.5*dr,th+.5*dt);
        const double sigma=r*r+spin*spin*std::pow(std::cos(th),2);
        const double w=sigma*std::sin(th)*std::sqrt(1+2*r/sigma);
        p.B={normalization*.5*((ul-ll)+(ur-lr))/(dt*w),
             -normalization*.5*((lr-ll)+(ur-ul))/(dr*w),0};
        return p;
    }
};
struct Region {
    long long cells=0,floors=0,repairs=0;
    double floorEnergy=0,repairEnergy=0;
    double volume=0,rho=0,u=0,drho=0,du=0,dv2=0,b2=0,db2=0;
};
constexpr const char* names[]={"core","surface","atmosphere"};
void writeMap(const std::string& path,const LoopTorus& torus,const FiniteVolumeMHD& run) {
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out<<std::setprecision(17)<<"r,theta,rho_initial,dV,floor_energy,repair_energy\n";
    for (int j=0;j<torus.g.nt;++j) for(int i=0;i<torus.g.nr;++i) {
        const double r=torus.g.rmin+(i+.5)*torus.dr,th=(j+.5)*torus.dt;
        const KerrMHDPoint frame(KerrSchild(1,spin),r,th,false);
        const auto& c=run.thermalCounts(i,j);
        out<<r<<','<<th<<','<<torus.torus.density(r,th)<<','<<frame.weight()*torus.dr*torus.dt
           <<','<<c.floorEnergy<<','<<c.repairEnergy<<'\n';
    }
    out.close();
}
std::array<Region,3> regions(const LoopTorus& torus,const FiniteVolumeMHD& run,
                             const FiniteVolumeMHD* other=nullptr,bool measureFields=false) {
    std::array<Region,3> result{};
    for(int j=0;j<torus.g.nt;++j) for(int i=0;i<torus.g.nr;++i) {
        const double r=torus.g.rmin+(i+.5)*torus.dr,th=(j+.5)*torus.dt;
        const double initialRho=torus.torus.density(r,th);
        auto& z=result[initialRho>=.2?0:(initialRho>1e-6?1:2)];
        const auto& events=run.thermalCounts(i,j);
        ++z.cells;
        z.floors+=events.floors;
        z.repairs+=events.repairs;
        z.floorEnergy+=events.floorEnergy;
        z.repairEnergy+=events.repairEnergy;
        if (!other && !measureFields) continue;
        const KerrMHDPoint frame(KerrSchild(1,spin),r,th,false);
        const auto base=frame.local(run.cell(i,j));
        const auto& a=base.fluid;
        const double vol=frame.weight()*torus.dr*torus.dt;
        z.volume+=vol;
        z.rho+=vol*a.rho;
        z.u+=vol*a.u;
        for(double field:base.B) z.b2+=vol*field*field;
        if (!other) continue;
        const auto alternative=frame.local(other->cell(i,j));
        const auto& b=alternative.fluid;
        z.drho+=vol*std::abs(b.rho-a.rho);
        z.du+=vol*std::abs(b.u-a.u);
        for(int d=0;d<3;++d) {
            const double delta=b.utilde[d]/lorentzFactor(b)-a.utilde[d]/lorentzFactor(a);
            z.dv2+=vol*a.rho*delta*delta;
            z.db2+=vol*std::pow(alternative.B[d]-base.B[d],2);
        }
    }
    return result;
}
std::pair<double,double> bandEnergy(const LoopTorus& initial,const FiniteVolumeMHD& solver) {
    double ep=0,et=0;
    for(int j=0;j<initial.g.nt;++j) for(int i=0;i<initial.g.nr;++i) {
        const double r=initial.g.rmin+(i+.5)*initial.dr,th=(j+.5)*initial.dt;
        if(r<8 || r>18 || std::abs(th-pi/2)>.3) continue;
        const KerrMHDPoint frame(KerrSchild(1,spin),r,th,false);
        const auto b=frame.local(solver.cell(i,j)).B;
        ep+=frame.weight()*(b[0]*b[0]+b[1]*b[1]);
        et+=frame.weight()*b[2]*b[2];
    }
    return {ep,et};
}

void liveSample(const LoopTorus& initial,const FiniteVolumeMHD& solver,const FiniteVolumeMHD* other,
                double period,double orbits,double m0,double e0,const LimitCounts& start,
                double epRatio,double etRatio,int steps) {
    const auto& count=solver.counts();
    std::ostringstream out;
    out<<"@step grid="<<initial.g.nr<<'x'<<initial.g.nt<<" x="<<solver.time()/period<<" end="<<orbits
       <<" axis=T poloidal="<<epRatio<<" toroidal="<<etRatio<<" Qtheta="<<initial.quality<<" steps="<<steps
       <<" div="<<solver.peakDivergence()<<" density_floors="<<count.density<<" thermal_floors="<<count.energy
       <<" repairs="<<count.energyRecovery<<" W_caps="<<count.lorentz<<" sigma_caps="<<count.sigma
       <<" mass_residual="<<(solver.mass()-m0-solver.boundaryMass()-count.massAdded+start.massAdded)/m0
       <<" energy_residual="<<(solver.energy()-e0-solver.boundaryEnergy()-count.energyAdded+start.energyAdded)/m0
       <<" added_E/M0="<<count.energyAdded/m0<<" boundary_E/M0="<<solver.boundaryEnergy()/m0<<'\n';
    const auto zones=regions(initial,solver,other,true);
    for(int i=0;i<3;++i) {
        const auto& z=zones[i];
        out<<"@zone region="<<names[i]<<" cells="<<z.cells<<" rho_mean="<<z.rho/z.volume
           <<" p_mean="<<(gammaGas-1)*z.u/z.volume<<" B_rms="<<std::sqrt(z.b2/z.volume)
           <<" floors="<<z.floors<<" repairs="<<z.repairs
           <<" floor_E/M0="<<z.floorEnergy/m0<<" repair_E/M0="<<z.repairEnergy/m0;
        if(other) {
            out<<" paired_rho_L1="<<z.drho/z.rho<<" paired_p_L1="<<z.du/z.u
               <<" paired_velocity_rms="<<std::sqrt(z.dv2/z.rho);
            if (z.b2>0) out<<" paired_B_L2="<<std::sqrt(z.db2/z.b2);
        }
        out<<'\n';
    }
    // Sample cell centres for display only. The diagnostics above use every cell.
    const int nr=std::min(64,initial.g.nr), nt=std::min(42,initial.g.nt);
    out<<"@map "<<nr<<' '<<nt;
    for(int j=0;j<nt;++j) for(int i=0;i<nr;++i) {
        const int x=(2*i+1)*initial.g.nr/(2*nr),y=(2*j+1)*initial.g.nt/(2*nt);
        const auto& c=solver.thermalCounts(x,y);
        out<<' '<<solver.cell(x,y).fluid.rho<<','<<c.floors+c.repairs;
    }
    std::cout<<out.str()<<'\n'<<std::flush;
}
void audit(const LoopTorus& torus,const FiniteVolumeMHD& run,const FiniteVolumeMHD* other,
           double mass0,double energy0,const LimitCounts& start,bool checkPilot) {
    const auto totals=run.counts();
    const auto zones=regions(torus,run,other);
    double thermal=0;
    long long floors=0,repairs=0;
    for(int k=0;k<3;++k) {
        const auto& z=zones[k];
        floors+=z.floors; repairs+=z.repairs;
        thermal+=z.floorEnergy+z.repairEnergy;
        std::cout<<names[k]<<" cells="<<z.cells<<" floors="<<z.floors<<" repairs="<<z.repairs
                 <<" floor_E/M0="<<z.floorEnergy/mass0<<" repair_E/M0="<<z.repairEnergy/mass0;
        if(other) std::cout<<" paired_rho_L1="<<z.drho/z.rho<<" paired_p_L1="<<z.du/z.u
                           <<" paired_velocity_rms="<<std::sqrt(z.dv2/z.rho)
                           <<" paired_B_L2="<<std::sqrt(z.db2/z.b2);
        std::cout<<"\n";
    }
    const double energyResidual=(run.energy()-energy0-run.boundaryEnergy()-
                                 (totals.energyAdded-start.energyAdded))/mass0;
    const double massResidual=(run.mass()-mass0-run.boundaryMass()-
                               (totals.massAdded-start.massAdded))/mass0;
    std::cout<<"div="<<run.peakDivergence()<<" mass_residual="<<massResidual
             <<" energy_residual="<<energyResidual<<" added_E/M0="<<totals.energyAdded/mass0
             <<" boundary_E/M0="<<run.boundaryEnergy()/mass0
             <<" rho,W,sigma="<<totals.density<<','<<totals.lorentz<<','<<totals.sigma<<"\n";
    if (!(std::abs(massResidual)<1e-10 && std::abs(energyResidual)<1e-10 &&
          run.peakDivergence()<1e-10 && floors==totals.energy && repairs==totals.energyRecovery))
        throw std::runtime_error("Torus conservation or counter budget failed");
    if (!(totals.density || totals.sigma || totals.lorentz) &&
        std::abs(totals.energyAdded-thermal)>1e-12*mass0)
        throw std::runtime_error("Incomplete thermal energy partition");
    if (other && !(zones[0].drho/zones[0].rho<.01 && zones[0].du/zones[0].u<.01 &&
                   std::sqrt(zones[0].dv2/zones[0].rho)<.001))
        throw std::runtime_error("Core dynamics sensitive to thermal policy");
    if (checkPilot && !(zones[0].floors==0 && zones[0].repairs==0 &&
                        zones[1].repairEnergy>0 && zones[2].repairEnergy>0 &&
                        zones[2].drho/zones[2].rho>1e-5))
        throw std::runtime_error("Pilot thermal sensitivity or localization failed");
}
}
int main(int argc,char** argv) {
    try {
        const bool heatingControl=argc==4 && std::string(argv[3])=="--repair-control";
        const bool compare=heatingControl || (argc==4 && std::string(argv[3])=="--compare");
        const bool map=argc==5 && std::string(argv[3])=="--map";
        if(argc!=1 && argc!=3 && !compare && !map) return 2;
        const int n=argc>=3?std::stoi(argv[1]):48;
        const double periods=argc>=3?std::stod(argv[2]):.02;
        if(n<24 || n>1536 || !(periods>0 && std::isfinite(periods))) return 2;
        LoopTorus initial(n);
        auto profile=[&](double r,double t){return initial.at(r,t);};
        FiniteVolumeMHD solver(initial.g,gammaGas,profile,MHDLimits{true,1e-7,1e-9,100,50});
        std::unique_ptr<FiniteVolumeMHD> other;
        if (compare) {
            other=std::make_unique<FiniteVolumeMHD>(initial.g,gammaGas,profile,
                                       MHDLimits{true,1e-7,heatingControl?1e-9:1e-10,100,50});
            if(heatingControl) other->doubleRepairHeatingForTest();
        }
        const double m0=solver.mass(),e0=solver.energy();
        const auto counts0=solver.counts();
        const double mOther=compare?other->mass():0,eOther=compare?other->energy():0;
        const auto countsOther=compare?other->counts():LimitCounts{};
        const double period=2*pi/initial.torus.omegaK;
        auto start=std::chrono::steady_clock::now();
        std::cout<<"grid="<<n<<"x"<<initial.g.nt<<" beta_ratio_max=100 Qtheta_median="<<initial.quality<<"\n";
        double seed=0,compression=0;
        int steps=0;
        auto lastSample=start;
        for(int k=0;k<=4;++k) {
            const double end=periods*period*k/4;
            if (!liveDiagnostics()) {
                solver.advanceTo(end);
                if(other) other->advanceTo(solver.time());
            } else {
                // Keep the CFL steps and quarter-orbit endpoints of advanceTo.
                while (solver.time()<end) {
                    const double dt=std::min(end-solver.time(),solver.maxDt());
                    solver.step(dt);
                    if(other) other->step(dt);
                    ++steps;
                    const auto now=std::chrono::steady_clock::now();
                    if(now-lastSample>=std::chrono::milliseconds(500) && solver.time()<end) {
                        const auto energy=bandEnergy(initial,solver);
                        liveSample(initial,solver,other.get(),period,periods,m0,e0,counts0,
                                   energy.first/seed,energy.second/seed,steps);
                        lastSample=now;
                    }
                }
            }
            const auto [ep,et]=bandEnergy(initial,solver);
            if(k==0) seed=ep;
            compression=ep/seed;
            if(liveDiagnostics()) {
                liveSample(initial,solver,other.get(),period,periods,m0,e0,counts0,compression,et/seed,steps);
                lastSample=std::chrono::steady_clock::now();
            }
            std::cout<<"t/T="<<periods*k/4<<" poloidal_energy/initial="<<compression
                     <<" toroidal_energy/poloidal_initial="<<et/seed<<"\n";
        }
        std::cout<<"u_min=1e-9\n";
        audit(initial,solver,other.get(),m0,e0,counts0,compare && n==48 && periods==.125);
        if(map) writeMap(argv[4],initial,solver);
        if(other) {
            std::cout<<(heatingControl?"repair heating x2":"u_min=1e-10")<<"\n";
            audit(initial,*other,nullptr,mOther,eOther,countsOther,false);
        }
        std::cout<<"seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"\n";
        return seed>0 && std::isfinite(compression)?0:1;
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
