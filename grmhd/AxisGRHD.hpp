#pragma once

#include "Fluid.hpp"
#include "KerrSchild.hpp"
#include <array>
#include <functional>
#include <vector>

namespace grmhd {

// Uniform grid on a Kerr-Schild meridional wedge, exterior to the horizon.
struct AxisGrid {
    int nr, nt;
    double rmin, rmax, tmin, tmax, spin;
};
struct AxisDiagnostics {
    int steps = 0;
    long long densityFloors = 0, energyFloors = 0, recoveryFailures = 0;
    double boundaryMass = 0, floorMass = 0; // signed changes per radian in phi
};

class AxisGRHD {
public:
    using Profile = std::function<PrimitiveState(double,double)>;
    AxisGRHD(AxisGrid grid, double gamma, const Profile& initial);
    void advanceTo(double end);
    double mass() const;
    double radius(int i) const { return grid_.rmin + (i + 0.5)*dr_; }
    double theta(int j) const { return grid_.tmin + (j + 0.5)*dtAngle_; }
    const PrimitiveState& primitive(int i,int j) const { return p_.at(j*grid_.nr+i); }
    const AxisDiagnostics& diagnostics() const { return diag_; }
    const std::vector<long long>& thermalFloorCounts() const { return thermalFloorCounts_; }
    void reduceCentrifugalSourceForTest() { centrifugalFraction_ = 0.9; }

private:
    using State = std::array<double,5>;
    struct Frame {
        double A,B,C,H,alpha,beta,w;
        PrimitiveState local(PrimitiveState p) const;
        State coordinate(const double f[5]) const;
    };
    struct Cell {
        Frame frame;
        double dg[2][4][4], pressureTrace[2];
    };
    Frame frameAt(double r,double th, Metric4& metric) const;
    State conserved(const PrimitiveState& p,const Frame& frame) const;
    double rhs(const std::vector<PrimitiveState>& p,std::vector<State>& out) const;
    double recover(std::vector<State>& state,std::vector<PrimitiveState>& p,
                   AxisDiagnostics& attempt,std::vector<int>& thermal);
    AxisGrid grid_;
    KerrSchild metric_;
    IdealGasEOS eos_;
    double dr_,dtAngle_,maxStep_,time_=0,centrifugalFraction_=1;
    AxisDiagnostics diag_;
    std::vector<Cell> cells_;
    std::vector<Frame> radialFaces_,polarFaces_;
    std::vector<State> u_;
    std::vector<PrimitiveState> p_;
    std::vector<long long> thermalFloorCounts_;
};
} // namespace grmhd
