#pragma once
#include "AxisGRHD.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace grmhd_test {
constexpr double spin=0.9375, rEdge=6, rPeak=12, gammaGas=4.0/3.0;
const double pi=std::acos(-1.0);
struct Circular {
    double gtt,gtp,gpp,beta;
    Circular(double r,double th) {
        const double sint=std::sin(th), cost=std::cos(th);
        const double b=2*r/(r*r+spin*spin*cost*cost);
        gtt=b-1; gtp=-spin*b*sint*sint;
        gpp=(r*r+spin*spin+spin*spin*b*sint*sint)*sint*sint;
        beta=b/(1+b);
    }
    double timeVelocity(double omega) const {
        return 1/std::sqrt(-(gtt+2*omega*gtp+omega*omega*gpp));
    }
};

struct Torus {
    double omegaK=1/(std::pow(rPeak,1.5)+spin), ell, edgePotential, peakExcess;
    Torus() {
        const Circular g(rPeak,pi/2);
        ell=std::pow(g.timeVelocity(omegaK),2)*(g.gtp+g.gpp*omegaK);
        edgePotential=potential(rEdge,pi/2);
        peakExcess=std::expm1(potential(rPeak,pi/2)-edgePotential);
    }
    double angularVelocity(const Circular& g) const {
        const double omegaFrame=-g.gtp/g.gpp;
        const double lapse2=-g.gtt-g.gtp*omegaFrame;
        return omegaFrame+2*ell*lapse2/(g.gpp*(1+std::sqrt(1+4*ell*ell*lapse2/g.gpp)));
    }
    double potential(double r,double th) const {
        const Circular g(r,th);
        const double omega=angularVelocity(g);
        return std::log(g.timeVelocity(omega))-ell*omega;
    }
    double density(double r,double th) const {
        if (r<rEdge) return 0;
        const double excess=std::max(0.0,std::expm1(potential(r,th)-edgePotential));
        return std::pow(excess/peakExcess,1/(gammaGas-1));
    }
    grmhd::PrimitiveState operator()(double r,double th) const {
        const double rho=density(r,th);
        const Circular g(r,th);
        // Smoothly vanishing torus pressure, tenuous co-rotating exterior.
        const double omega=angularVelocity(g), ut=g.timeVelocity(omega);
        grmhd::PrimitiveState p;
        p.rho=std::max(rho,1e-6);
        p.u=std::max(peakExcess/gammaGas*std::pow(rho,gammaGas),1e-8);
        p.utilde[0]=ut*g.beta;
        p.utilde[2]=ut*omega;
        return p;
    }
    void verify() const {
        double lo=8,hi=18;
        for (int i=0;i<70;++i) {
            const double a=(2*lo+hi)/3,b=(lo+2*hi)/3;
            if (density(a,pi/2)<density(b,pi/2)) lo=a; else hi=b;
        }
        const double peak=(hi+lo)/2;
        grmhd::KerrSchild metric(1,spin);
        double worst=0;
        for (double r:{9.,13.,18.}) for (double th:{1.4,1.57,1.7}) {
            const Circular g(r,th);
            const double omega=angularVelocity(g),ut=g.timeVelocity(omega);
            double dg[4][4][4];
            metric.metricDerivatives(r,th,dg);
            for (int d=1;d<=2;++d) {
                const double dr=d==1?1e-4:0, dt=d==2?1e-5:0;
                auto pressure=[&](double R,double T){return (gammaGas-1)*(*this)(R,T).u;};
                const auto p=(*this)(r,th);
                const double grad=(pressure(r+dr,th+dt)-pressure(r-dr,th-dt))/
                                  (2*(dr+dt)*(p.rho+gammaGas*p.u));
                const double acceleration=0.5*ut*ut*(dg[d][0][0]+2*omega*dg[d][0][3]+
                                                     omega*omega*dg[d][3][3]);
                worst=std::max(worst,std::abs(grad-acceleration));
            }
        }
        std::cout<<"analytic r_peak="<<peak<<" ell="<<ell<<" Euler_abs="<<worst<<"\n";
        if (!(std::abs(peak-rPeak)<1e-4 && worst<1e-8 && std::abs(ell-4.281)<0.002))
            throw std::runtime_error("Initial torus equilibrium failed");
    }
};

} // namespace grmhd_test
