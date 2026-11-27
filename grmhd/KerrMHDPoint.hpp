#pragma once
#include "MagneticFluid.hpp"
#include "KerrSchild.hpp"
#include <cmath>

namespace grmhd {
using MHDState=std::array<double,8>;
// Spherical ingoing Kerr-Schild, off the coordinate axis.
class KerrMHDPoint {
public:
    KerrMHDPoint(const KerrSchild& metric,double r,double theta,bool source);
    MHDState conserved(const MagneticPrimitive& p,const IdealGasEOS& eos) const;
    bool recover(const MHDState& q,const IdealGasEOS& eos,MagneticPrimitive& p,RecoveryStatus& st) const;
    MHDState faceFlux(const MagneticPrimitive& l,const MagneticPrimitive& r,
                      const IdealGasEOS& eos,int dir) const;
    MHDState source(const MagneticPrimitive& p,const IdealGasEOS& eos) const;
    double speed(int dir) const;
    double weight() const {return w_;}
    MagneticPrimitive local(MagneticPrimitive p) const;
    MagneticPrimitive fromLocal(MagneticPrimitive p) const;
    MagneticConserved localConserved(const MHDState& q) const;
private:
    Field vector(Field p) const;
    Field inverse(Field p) const;
    MHDState project(const MHDState& q) const;
    double A_,B_,C_,H_,alpha_,beta_,w_;
    double dg_[2][4][4]{},trace_[2]{};
};
}
