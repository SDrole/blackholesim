#pragma once
#include "MagneticFluid.hpp"
#include "KerrMHDPoint.hpp"
#include "AxisGRHD.hpp"
#include "MHDLimits.hpp"
#include <functional>
#include <vector>

namespace grmhd {
// Azimuthal transport operator at fixed (r,theta) in ingoing Kerr-Schild.
struct AzimuthRing { int cells; double r,theta,spin; };
// Unit Cartesian interval/square or an axisymmetric Kerr-Schild wedge.
class FiniteVolumeMHD {
public:
    struct ThermalCounts {
        long long floors=0, repairs=0;
        double floorEnergy=0, repairEnergy=0;
        // Momentum the limiter rewrites, diagnostics only. repairMomentum is
        // the change made by the energy repair itself, which recover() holds to
        // D, S and B fixed and which is therefore expected to be zero; it is
        // measured rather than assumed. limiterMomentum is the change made at
        // the state writeback, which covers the floors and the repair together.
        // Both are the Euclidean norm of the change in the three coordinate
        // components of the densitised momentum, weighted by cell volume as the
        // two energies above are. A coordinate-component norm is not an
        // invariant: these are fit to be compared with each other across
        // regions and times, which is what the D8 reading rule of
        // docs/S5_S7_VALIDATION.md asks of them, and not to be quoted as a
        // physical momentum.
        double repairMomentum=0, limiterMomentum=0;
    };
    using Profile=std::function<MagneticPrimitive(double,double)>;
    using LocalSource=std::function<MHDState(const MagneticPrimitive&)>;
    FiniteVolumeMHD(int nx,int ny,double gamma,const Profile& initial);
    // Periodic unit column with a cell-local forcing at each RK stage.
    FiniteVolumeMHD(int nx,double gamma,const Profile& initial,LocalSource source);
    FiniteVolumeMHD(AzimuthRing ring,double gamma,const std::function<MagneticPrimitive(double)>& initial);
    FiniteVolumeMHD(AxisGrid grid,double gamma,const Profile& initial,MHDLimits limits={});
    const LimitCounts& counts() const {return counts_;}
    // Available when the Kerr floor policy is enabled. Includes initialization
    // and both recovery stages of every accepted timestep.
    const ThermalCounts& thermalCounts(int i,int j) const {return thermalCounts_.at(j*nx_+i);}
    void step(double dt);
    void advanceTo(double end);
    double maxDt() const;
    double divergence() const;
    double peakDivergence() const {return peakDivergence_;}
    // The same peak, normalised cell by cell instead of by a global scale.
    // See divergencePeak() in the source for why the distinction matters on a
    // mesh refined in one direction only.
    double peakCellRelativeDivergence() const {return peakCellRelative_;}
    // Diagnostics only: neither of the three below touches the evolution, and
    // the enforced bound stays the maximum above. They answer what a bound on a
    // maximum cannot answer on its own. The first two give the corner WHERE
    // that running maximum was reached and the time at which it was last
    // raised, which no output recorded before and which the D6 diagnosis of
    // docs/S5_S7_VALIDATION.md therefore had to leave open. The third hands
    // back the whole instantaneous distribution the peak is a maximum of, so
    // that a tail event can be told from a drift of the distribution itself.
    int peakCellRelativeI() const {return peakCellI_;}
    int peakCellRelativeJ() const {return peakCellJ_;}
    double peakCellRelativeTime() const {return peakCellTime_;}
    std::vector<double> cellRelativeDivergences() const;
    // The same per-cell measure at the current step only, instead of the
    // running maximum above, with the corner that holds it. trackDivergence()
    // already computes both at every step and keeps only the maximum, so
    // retaining them costs no extra sweep over the mesh.
    double cellRelativeDivergenceNow() const {return lastCellRelative_;}
    int cellRelativeNowI() const {return lastCellI_;}
    int cellRelativeNowJ() const {return lastCellJ_;}
    double time() const {return time_;}
    double mass() const;
    double energy() const;
    double boundaryEnergy() const {return boundaryEnergy_;}
    double boundaryMass() const {return boundaryMass_;}
    const MagneticPrimitive& cell(int i,int j=0) const {return primitives_.at(j*nx_+i);}
    void disableCTForTest() {ct_=false;}
    void doubleRepairHeatingForTest() {doubleRepairHeating_=true;}
private:
    using State=std::array<double,8>;
    int index(int i,int j) const;
    struct DivergencePeak {double absolute=0,relative=0; int i=-1,j=-1;};
    // With samples non-null, every corner the measure admits is appended to
    // it. The sweep itself is unchanged, so the peak it returns is the same
    // value either way.
    DivergencePeak divergencePeak(std::vector<double>* samples=nullptr) const;
    void trackDivergence();
    // Threads are worth their overhead only on the two-dimensional grids,
    // and the periodic column and the azimuthal ring must stay serial:
    // they carry a cell-local source and modular indexing. See the
    // GRMHD_OMP_FOR comment in FiniteVolumeMHD.cpp.
    bool threaded() const {
        return ny_>1 && !azimuthRing_ && !columnSource_ && nx_*ny_>=2048;
    }
    struct BoundaryFlux {double mass=0,energy=0;};
    BoundaryFlux rhs(const std::vector<MagneticPrimitive>& p,std::vector<State>& result) const;
    LimitCounts recover(std::vector<State>& state,std::vector<MagneticPrimitive>& p,
                        std::vector<ThermalCounts>& cells) const;
    int nx_,ny_;
    IdealGasEOS eos_;
    bool ct_=true;
    LocalSource columnSource_;
    bool doubleRepairHeating_=false;
    double time_=0,peakDivergence_=0,peakCellRelative_=0;
    int peakCellI_=-1,peakCellJ_=-1;
    double peakCellTime_=-1;
    double lastCellRelative_=0;
    int lastCellI_=-1,lastCellJ_=-1;
    std::vector<State> state_;
    std::vector<MagneticPrimitive> primitives_;
    std::vector<KerrMHDPoint> centers_,xFaces_,yFaces_;
    MHDLimits limits_;
    LimitCounts counts_;
    std::vector<ThermalCounts> thermalCounts_;
    bool northAxis_=false,southAxis_=false,azimuthRing_=false;
    double dx_=0,dy_=0,kerrDt_=0,boundaryMass_=0,boundaryEnergy_=0;
};
}
