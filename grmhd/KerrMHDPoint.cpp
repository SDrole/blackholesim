#include "KerrMHDPoint.hpp"
#include <cmath>
#include <stdexcept>

namespace grmhd {
KerrMHDPoint::KerrMHDPoint(const KerrSchild& ks,double r,double theta,bool withSource) {
    Metric4 m;
    if (!ks.parametersValid() || !ks.metricAt(r,theta,m)) throw std::invalid_argument("Invalid Kerr geometry");
    C_=std::sqrt(m.g[3][3]); H_=m.g[1][3]/C_;
    A_=std::sqrt(m.g[1][1]-H_*H_); B_=std::sqrt(m.g[2][2]);
    alpha_=1/std::sqrt(-m.ginv[0][0]); beta_=alpha_*alpha_*m.ginv[0][1];
    w_=m.sqrtNegG/alpha_;
    if (withSource) {
        double dg[4][4][4];
        ks.metricDerivatives(r,theta,dg);
        for (int d=0;d<2;++d) for (int a=0;a<4;++a) for (int b=0;b<4;++b) {
            dg_[d][a][b]=dg[d+1][a][b];
            trace_[d]+=m.ginv[a][b]*dg[d+1][a][b];
        }
    }
}
Field KerrMHDPoint::vector(Field p) const {return {A_*p[0],B_*p[1],C_*p[2]+H_*p[0]};}
Field KerrMHDPoint::inverse(Field p) const {return {p[0]/A_,p[1]/B_,(p[2]-H_*p[0]/A_)/C_};}
MagneticPrimitive KerrMHDPoint::local(MagneticPrimitive p) const {
    const auto u=vector({p.fluid.utilde[0],p.fluid.utilde[1],p.fluid.utilde[2]});
    for (int i=0;i<3;++i) p.fluid.utilde[i]=u[i];
    p.B=vector(p.B);
    return p;
}
MHDState KerrMHDPoint::project(const MHDState& q) const {
    const double sr=A_*q[1]+H_*q[3];
    const auto b=inverse({q[5],q[6],q[7]});
    return {w_*q[0],w_*sr,w_*B_*q[2],w_*C_*q[3],
            w_*(alpha_*q[4]+(alpha_-1)*q[0]-beta_*sr),w_*b[0],w_*b[1],w_*b[2]};
}
MHDState KerrMHDPoint::conserved(const MagneticPrimitive& p,const IdealGasEOS& eos) const {
    MagneticConserved q;
    if (!magneticConserved(local(p),eos,q)) throw std::runtime_error("Invalid Kerr primitive");
    return project({q.fluid.D,q.fluid.S[0],q.fluid.S[1],q.fluid.S[2],q.fluid.tau,q.B[0],q.B[1],q.B[2]});
}
MagneticConserved KerrMHDPoint::localConserved(const MHDState& u) const {
    MagneticConserved q;
    q.fluid.D=u[0]/w_;
    q.fluid.S[2]=u[3]/(w_*C_);
    q.fluid.S[1]=u[2]/(w_*B_);
    q.fluid.S[0]=(u[1]/w_-H_*q.fluid.S[2])/A_;
    q.fluid.tau=(u[4]/w_+beta_*u[1]/w_-(alpha_-1)*q.fluid.D)/alpha_;
    q.B=vector({u[5]/w_,u[6]/w_,u[7]/w_});
    return q;
}
MagneticPrimitive KerrMHDPoint::fromLocal(MagneticPrimitive p) const {
    const auto v=inverse({p.fluid.utilde[0],p.fluid.utilde[1],p.fluid.utilde[2]});
    for(int i=0;i<3;++i) p.fluid.utilde[i]=v[i];
    p.B=inverse(p.B);
    return p;
}
bool KerrMHDPoint::recover(const MHDState& u,const IdealGasEOS& eos,MagneticPrimitive& p,RecoveryStatus& st) const {
    if (!magneticPrimitive(localConserved(u),eos,p,st)) return false;
    p=fromLocal(p);
    for(int i=0;i<3;++i) p.B[i]=u[5+i]/w_;
    return true;
}
double KerrMHDPoint::speed(int d) const {
    if (d==0) return std::abs(beta_)+alpha_/A_;
    if (d==1) return alpha_/B_;
    if (d==2) return alpha_*std::hypot(1.,H_/A_)/C_;
    throw std::invalid_argument("Invalid Kerr face direction");
}
MHDState KerrMHDPoint::faceFlux(const MagneticPrimitive& l,const MagneticPrimitive& r,
                                const IdealGasEOS& eos,int d) const {
    const double shift=d==0?beta_:0;
    const double scale=d==0?alpha_/A_:(d==1?alpha_/B_:speed(d));
    auto physical=[&](const MagneticPrimitive& p,MHDState& state) {
        const auto lp=local(p);
        MagneticConserved q;
        if (!magneticConserved(lp,eos,q)) throw std::runtime_error("Invalid Kerr face");
        state=project({q.fluid.D,q.fluid.S[0],q.fluid.S[1],q.fluid.S[2],q.fluid.tau,q.B[0],q.B[1],q.B[2]});
        auto directional=magneticFlux(lp,q,eos,d);
        if (d==2) {
            // d phi = (e^hat_phi - H/A e^hat_r)/C in this coframe.
            const auto radial=magneticFlux(lp,q,eos,0);
            const double norm=std::hypot(1.,H_/A_);
            for(int i=0;i<8;++i) directional[i]=(directional[i]-H_/A_*radial[i])/norm;
        }
        auto f=project(directional);
        for (int i=0;i<8;++i) f[i]=scale*f[i]-shift*state[i];
        // The shift enters Faraday's tensor on BOTH antisymmetric indices.
        f[5]+=beta_*state[5+d];
        return f;
    };
    MHDState ul,ur;
    const auto fl=physical(l,ul),fr=physical(r,ur);
    const double left=std::min(0.,-shift-scale),right=std::max(0.,-shift+scale);
    MHDState f;
    for (int i=0;i<8;++i) f[i]=(right*fl[i]-left*fr[i]+left*right*(ur[i]-ul[i]))/(right-left);
    f[5+d]=0;
    return f;
}
MHDState KerrMHDPoint::source(const MagneticPrimitive& p,const IdealGasEOS& eos) const {
    const auto lp=local(p);
    const double W=lorentzFactor(lp.fluid);
    double bu=0,B2=0;
    for(int i=0;i<3;++i){bu+=lp.B[i]*lp.fluid.utilde[i];B2+=lp.B[i]*lp.B[i];}
    const double b2=(B2+bu*bu)/(W*W);
    const double u[4]={W/alpha_,p.fluid.utilde[0]-beta_*W/alpha_,p.fluid.utilde[1],p.fluid.utilde[2]};
    double b[4]={bu/alpha_};
    for(int j=0;j<3;++j) b[j+1]=(p.B[j]+bu*u[j+1])/W;
    const double press=eos.pressure(p.fluid.rho,p.fluid.u);
    const double inertia=p.fluid.rho+p.fluid.u+press+b2;
    MHDState result{};
    for(int d=0;d<2;++d) {
        double stress=(press+0.5*b2)*trace_[d];
        for(int i=0;i<4;++i) for(int j=0;j<4;++j)
            stress+=(inertia*u[i]*u[j]-b[i]*b[j])*dg_[d][i][j];
        result[d+1]=0.5*w_*alpha_*stress;
    }
    return result;
}
}
