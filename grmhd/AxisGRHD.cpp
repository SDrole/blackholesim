#include "AxisGRHD.hpp"
#include "Reconstruction.hpp"
#include "Riemann.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace grmhd {

// Orthonormal coframe aligned with both coordinate-face normals.
// ds^2_spatial = (A dr)^2 + (B dtheta)^2 + (C dphi + H dr)^2.
PrimitiveState AxisGRHD::Frame::local(PrimitiveState p) const {
    p.utilde[2] = C*p.utilde[2] + H*p.utilde[0];
    p.utilde[1] *= B;
    p.utilde[0] *= A;
    return p;
}

AxisGRHD::State AxisGRHD::Frame::coordinate(const double f[5]) const {
    const double sr = A*f[1] + H*f[3];
    // Last component is Killing energy minus rest mass, with zero source.
    return {w*f[0], w*sr, w*B*f[2], w*C*f[3],
            w*(alpha*f[4] + (alpha-1)*f[0] - beta*sr)};
}

AxisGRHD::Frame AxisGRHD::frameAt(double r,double th,Metric4& m) const {
    if (!metric_.metricAt(r,th,m)) throw std::runtime_error("Invalid Kerr metric");
    const double C = std::sqrt(m.g[3][3]), H = m.g[1][3]/C;
    const double alpha = 1/std::sqrt(-m.ginv[0][0]);
    return {std::sqrt(m.g[1][1]-H*H), std::sqrt(m.g[2][2]), C,H,
            alpha, alpha*alpha*m.ginv[0][1], m.sqrtNegG/alpha};
}

AxisGRHD::State AxisGRHD::conserved(const PrimitiveState& p,const Frame& f) const {
    const auto u = primitiveToConserved(f.local(p),eos_);
    const double flat[5] = {u.D,u.S[0],u.S[1],u.S[2],u.tau};
    return f.coordinate(flat);
}

AxisGRHD::AxisGRHD(AxisGrid grid,double gamma,const Profile& initial)
    : grid_(grid),metric_(1,grid.spin),eos_(gamma) {
    if (!metric_.parametersValid() || grid.nr<3 || grid.nt<3 ||
        !(grid.rmin>metric_.horizonOuter() && grid.rmax>grid.rmin && std::isfinite(grid.rmax)) ||
        !(grid.tmin>0 && grid.tmax>grid.tmin && grid.tmax<std::acos(-1.0)) ||
        !(gamma>1 && gamma<=2)) throw std::invalid_argument("Invalid Kerr wedge");
    dr_=(grid.rmax-grid.rmin)/grid.nr;
    dtAngle_=(grid.tmax-grid.tmin)/grid.nt;
    double radialSpeed=0, polarSpeed=0;
    Metric4 m;
    for (int j=0;j<grid.nt;++j) for (int i=0;i<=grid.nr;++i) {
        const auto f=frameAt(grid.rmin+i*dr_,theta(j),m);
        radialFaces_.push_back(f);
        radialSpeed=std::max(radialSpeed,f.alpha/f.A+std::abs(f.beta));
    }
    for (int j=0;j<=grid.nt;++j) for (int i=0;i<grid.nr;++i) {
        const auto f=frameAt(radius(i),grid.tmin+j*dtAngle_,m);
        polarFaces_.push_back(f);
        polarSpeed=std::max(polarSpeed,f.alpha/f.B);
    }
    maxStep_=0.45/(radialSpeed/dr_+polarSpeed/dtAngle_);
    for (int j=0;j<grid.nt;++j) for (int i=0;i<grid.nr;++i) {
        Cell c{};
        c.frame=frameAt(radius(i),theta(j),m);
        double dg[4][4][4];
        metric_.metricDerivatives(radius(i),theta(j),dg);
        for (int d=0;d<2;++d) for (int a=0;a<4;++a) for (int b=0;b<4;++b) {
            c.dg[d][a][b]=dg[d+1][a][b];
            c.pressureTrace[d]+=m.ginv[a][b]*dg[d+1][a][b];
        }
        const auto p=initial(radius(i),theta(j));
        if (!(p.rho>0 && p.u>=0)) throw std::invalid_argument("Invalid initial fluid");
        cells_.push_back(c);
        p_.push_back(p);
        thermalFloorCounts_.push_back(0);
        u_.push_back(conserved(p,c.frame));
    }
}

double AxisGRHD::rhs(const std::vector<PrimitiveState>& p,std::vector<State>& out) const {
    const int nr=grid_.nr, nt=grid_.nt;
    for (size_t k=0;k<p.size();++k) {
        const auto& c=cells_[k];
        const auto& f=c.frame;
        const double ut=lorentzFactor(f.local(p[k]))/f.alpha;
        const double u[4]={ut,p[k].utilde[0]-f.beta*ut,p[k].utilde[1],p[k].utilde[2]};
        const double pressure=eos_.pressure(p[k].rho,p[k].u);
        const double rhoh=p[k].rho+p[k].u+pressure;
        out[k]={};
        for (int d=0;d<2;++d) {
            double stress=0;
            for (int a=0;a<4;++a) for (int b=0;b<4;++b)
                stress+=u[a]*u[b]*c.dg[d][a][b];
            if (d==0) stress+=(centrifugalFraction_-1)*u[3]*u[3]*c.dg[d][3][3];
            out[k][d+1]=0.5*f.w*f.alpha*(rhoh*stress+pressure*c.pressureTrace[d]);
        }
    }
    double boundary=0;
    for (int dir=0;dir<2;++dir) {
        const int n=dir==0?nr:nt, lines=dir==0?nt:nr;
        const double dx=dir==0?dr_:dtAngle_;
        for (int line=0;line<lines;++line) {
            auto index=[&](int s){ return dir==0?line*nr+s:s*nr+line; };
            auto edge=[&](int s,double side) {
                s=std::clamp(s,0,n-1);
                const auto& m=p[index(std::max(0,s-1))];
                const auto& v=p[index(s)];
                const auto& h=p[index(std::min(n-1,s+1))];
                auto plm=[&](double a,double b,double c){return b+0.5*side*mcLimiter(b-a,c-b);};
                PrimitiveState e;
                e.rho=plm(m.rho,v.rho,h.rho);
                e.u=plm(m.u,v.u,h.u);
                for (int d=0;d<3;++d) e.utilde[d]=plm(m.utilde[d],v.utilde[d],h.utilde[d]);
                return e;
            };
            for (int s=0;s<=n;++s) {
                const auto& f=dir==0?radialFaces_[line*(nr+1)+s]:polarFaces_[s*nr+line];
                const auto l=f.local(edge(s-1,1)), r=f.local(edge(s,-1));
                RiemannInput in{makeFluidVars(l,eos_),makeFluidVars(r,eos_),
                                primitiveToConserved(l,eos_),primitiveToConserved(r,eos_)};
                double flux[5];
                hlleFluxInFrame(in,dir,f.alpha/(dir==0?f.A:f.B),dir==0?f.beta:0,flux);
                const auto face=f.coordinate(flux);
                for (int k=0;k<5;++k) {
                    if (s>0) out[index(s-1)][k]-=face[k]/dx;
                    if (s<n) out[index(s)][k]+=face[k]/dx;
                }
                if (s==0 || s==n) boundary+=(s==0?1:-1)*face[0]*(dir==0?dtAngle_:dr_);
            }
        }
    }
    return boundary;
}

double AxisGRHD::recover(std::vector<State>& state,std::vector<PrimitiveState>& p,
                         AxisDiagnostics& attempt,std::vector<int>& thermal) {
    double injected=0;
    for (size_t i=0;i<state.size();++i) {
        const auto& f=cells_[i].frame;
        const auto& q=state[i];
        ConservedState local;
        local.D=q[0]/f.w;
        local.S[2]=q[3]/(f.w*f.C);
        local.S[1]=q[2]/(f.w*f.B);
        local.S[0]=(q[1]/f.w-f.H*local.S[2])/f.A;
        local.tau=(q[4]/f.w + f.beta*q[1]/f.w - (f.alpha-1)*local.D)/f.alpha;
        // Minimum specific thermal energy at fixed D and all three momenta.
        constexpr double epsMin=1e-7;
        const double hMin=1+eos_.gamma()*epsMin;
        const double z=local.D*hMin;
        const double zW=std::sqrt(z*z+local.S[0]*local.S[0]+local.S[1]*local.S[1]+local.S[2]*local.S[2]);
        const double minTau=zW-(eos_.gamma()-1)*epsMin*local.D*z/zW-local.D;
        if (local.D>0 && local.tau<minTau) {
            state[i][4]+=f.w*f.alpha*(minTau-local.tau);
            local.tau=minTau;
            ++attempt.energyFloors;
            ++thermal[i];
        }
        RecoveryStatus status;
        if (!conservedToPrimitive(local,eos_,p[i],status)) {
            ++diag_.recoveryFailures;
            throw std::runtime_error("Recovery at cell "+std::to_string(i)+" t="+
                                     std::to_string(time_)+" "+toString(status.failure));
        }
        auto& v=p[i];
        v.utilde[0]/=f.A;
        v.utilde[1]/=f.B;
        v.utilde[2]=(v.utilde[2]-f.H*v.utilde[0])/f.C;
        if (v.rho<1e-9 || v.u<1e-11) {
            if (v.rho<1e-9) { v.rho=1e-9; ++attempt.densityFloors; }
            if (v.u<1e-11) { v.u=1e-11; ++attempt.energyFloors; ++thermal[i]; }
            const double before=q[0];
            state[i]=conserved(v,f);
            injected+=(state[i][0]-before)*dr_*dtAngle_;
        }
    }
    return injected;
}

void AxisGRHD::advanceTo(double end) {
    if (!std::isfinite(end) || end<time_) throw std::invalid_argument("Invalid end time");
    std::vector<State> stage(u_.size()), rhsValues(u_.size());
    auto candidate=p_;
    while (time_<end) {
        const double dt=std::min(end-time_,maxStep_);
        if (!(time_+dt>time_)) throw std::runtime_error("Time step underflow");
        AxisDiagnostics attempt{};
        std::vector<int> thermal(u_.size());
        const double b0=rhs(p_,rhsValues);
        for (size_t i=0;i<u_.size();++i) for (int k=0;k<5;++k)
            stage[i][k]=u_[i][k]+dt*rhsValues[i][k];
        const double m0=recover(stage,candidate,attempt,thermal);
        const double b1=rhs(candidate,rhsValues);
        for (size_t i=0;i<u_.size();++i) for (int k=0;k<5;++k)
            stage[i][k]=0.5*(u_[i][k]+stage[i][k]+dt*rhsValues[i][k]);
        const double m1=recover(stage,candidate,attempt,thermal);
        p_.swap(candidate);
        u_.swap(stage);
        time_+=dt;
        ++diag_.steps;
        diag_.densityFloors+=attempt.densityFloors;
        diag_.energyFloors+=attempt.energyFloors;
        for (size_t i=0;i<u_.size();++i) thermalFloorCounts_[i]+=thermal[i];
        diag_.floorMass+=0.5*m0+m1;
        diag_.boundaryMass+=0.5*dt*(b0+b1);
    }
}

double AxisGRHD::mass() const {
    double m=0;
    for (const auto& q:u_) m+=q[0];
    return m*dr_*dtAngle_;
}
} // namespace grmhd
