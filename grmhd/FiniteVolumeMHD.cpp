#include "FiniteVolumeMHD.hpp"
#include "Reconstruction.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

// OpenMP is optional: without it the pragmas below disappear and the code
// is exactly what it was. With it, the results are unchanged BIT FOR BIT at
// any thread count, which is the property the parallelisation is built
// around. Every threaded loop writes one distinct index per iteration and
// reads only neighbours, and no loop reduces into a shared accumulator:
// recover() accumulates per cell and merges in index order afterwards. The
// nested loops are flattened by hand because MSVC's OpenMP is 2.0, which
// has neither `collapse` nor min/max reductions.
#ifdef _OPENMP
#define GRMHD_OMP_FOR _Pragma("omp parallel for schedule(static) if(threaded())")
#else
#define GRMHD_OMP_FOR
#endif

namespace grmhd {
namespace {
using State=std::array<double,8>;
State pack(const MagneticConserved& q) {
    return {q.fluid.D,q.fluid.S[0],q.fluid.S[1],q.fluid.S[2],q.fluid.tau,q.B[0],q.B[1],q.B[2]};
}
State riemann(const MagneticPrimitive& l,const MagneticPrimitive& r,const IdealGasEOS& eos,int d) {
    MagneticConserved ql,qr;
    if (!magneticConserved(l,eos,ql) || !magneticConserved(r,eos,qr))
        throw std::runtime_error("Invalid reconstructed MHD state");
    const auto fl=magneticFlux(l,ql,eos,d), fr=magneticFlux(r,qr,eos,d);
    const auto ul=pack(ql), ur=pack(qr);
    State flux;
    // HLL with causal outer bounds -1 and +1 for a causal ideal EOS.
    for (int k=0;k<8;++k) flux[k]=0.5*(fl[k]+fr[k]-(ur[k]-ul[k]));
    flux[5+d]=0;
    return flux;
}
}

FiniteVolumeMHD::FiniteVolumeMHD(int nx,int ny,double gamma,const Profile& initial)
    :nx_(nx),ny_(ny),eos_(gamma) {
    if (nx<4 || (ny!=1 && ny<4)) throw std::invalid_argument("Invalid MHD grid");
    dx_=1./nx; dy_=1./ny;
    for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
        const auto p=initial((i+0.5)/nx,(j+0.5)/ny);
        MagneticConserved q;
        if (!magneticConserved(p,eos_,q)) throw std::invalid_argument("Invalid initial fluid");
        if (ny==1 && i && p.B[0]!=primitives_.front().B[0])
            throw std::invalid_argument("1D requires constant Bx");
        primitives_.push_back(p);
        state_.push_back(pack(q));
    }
    trackDivergence();
}

FiniteVolumeMHD::FiniteVolumeMHD(int nx,double gamma,const Profile& initial,LocalSource source)
    :FiniteVolumeMHD(nx,1,gamma,initial) {
    if (!source) throw std::invalid_argument("Missing periodic column source");
    columnSource_=std::move(source);
}

FiniteVolumeMHD::FiniteVolumeMHD(AxisGrid g,double gamma,const Profile& initial,MHDLimits limits)
    :nx_(g.nr),ny_(g.nt),eos_(gamma),limits_(limits) {
    validate(limits_);
    northAxis_=g.tmin==0;
    southAxis_=g.tmax==std::acos(-1.);
    const KerrSchild ks(1,g.spin);
    if (!ks.parametersValid() || nx_<4 || ny_<4 || !(g.rmin>0 && g.rmax>g.rmin) ||
        !(g.tmin>=0 && g.tmax<=std::acos(-1.) && g.tmax>g.tmin))
        throw std::invalid_argument("Invalid Kerr MHD wedge");
    dx_=(g.rmax-g.rmin)/nx_; dy_=(g.tmax-g.tmin)/ny_;
    double sx=0,sy=0;
    for(int j=0;j<=ny_;++j) for(int i=0;i<=nx_;++i) {
        const double r=g.rmin+i*dx_, th=g.tmin+j*dy_;
        if(j<ny_) {
            xFaces_.emplace_back(ks,r,th+dy_/2,false);
            sx=std::max(sx,xFaces_.back().speed(0));
        }
        if(i<nx_) {
            // Polar face flux is exactly zero by regularity. Store an adjacent
            // nonsingular frame for the CFL bound only.
            const double faceTheta=(northAxis_ && j==0)?th+dy_/2:
                                   ((southAxis_ && j==ny_)?th-dy_/2:th);
            yFaces_.emplace_back(ks,r+dx_/2,faceTheta,false);
            sy=std::max(sy,yFaces_.back().speed(1));
        }
        if(i<nx_ && j<ny_) {
            centers_.emplace_back(ks,r+dx_/2,th+dy_/2,true);
            primitives_.push_back(initial(r+dx_/2,th+dy_/2));
            state_.push_back(centers_.back().conserved(primitives_.back(),eos_));
        }
    }
    kerrDt_=0.4/(sx/dx_+sy/dy_);
    if (limits_.enabled) {
        thermalCounts_.resize(state_.size());
        counts_.add(recover(state_,primitives_,thermalCounts_));
    }
    trackDivergence();
}

FiniteVolumeMHD::FiniteVolumeMHD(AzimuthRing ring,double gamma,
                                 const std::function<MagneticPrimitive(double)>& initial)
    :nx_(ring.cells),ny_(1),eos_(gamma),azimuthRing_(true) {
    if (nx_<4 || !(ring.r>0 && ring.theta>0 && ring.theta<std::acos(-1.)))
        throw std::invalid_argument("Invalid azimuth ring");
    const KerrMHDPoint frame(KerrSchild(1,ring.spin),ring.r,ring.theta,false);
    dx_=2*std::acos(-1.)/nx_;
    dy_=1;
    kerrDt_=.4*dx_/frame.speed(2);
    centers_.assign(nx_,frame);
    for (int i=0;i<nx_;++i) {
        const auto p=initial((i+.5)*dx_);
        if (i && p.B[2]!=primitives_[0].B[2])
            throw std::invalid_argument("Azimuth ring requires constant normal field");
        primitives_.push_back(p);
        state_.push_back(frame.conserved(p,eos_));
    }
}

int FiniteVolumeMHD::index(int i,int j) const {
    if (azimuthRing_ || columnSource_) return (i+nx_)%nx_;
    if (!centers_.empty()) return std::clamp(j,0,ny_-1)*nx_+std::clamp(i,0,nx_-1);
    if (ny_==1) return std::clamp(i,0,nx_-1);
    return ((j+ny_)%ny_)*nx_+(i+nx_)%nx_;
}

double FiniteVolumeMHD::maxDt() const {return centers_.empty()?0.4/(nx_+(ny_==1?0:ny_)):kerrDt_;}

FiniteVolumeMHD::BoundaryFlux FiniteVolumeMHD::rhs(const std::vector<MagneticPrimitive>& p,std::vector<State>& result) const {
    auto sample=[&](int i,int j) {
        const bool reflect=(northAxis_ && j<0) || (southAxis_ && j>=ny_);
        if (reflect) j=j<0?-j-1:2*ny_-1-j;
        auto v=p[index(i,j)];
        if(reflect){v.fluid.utilde[1]*=-1;v.B[1]*=-1;}
        return v;
    };
    auto edge=[&](int i,int j,int d,double side) {
        const auto l=sample(i-(d==0),j-(d==1));
        const auto c=sample(i,j);
        const auto r=sample(i+(d==0),j+(d==1));
        auto recon=[side](double a,double b,double h){return b+0.5*side*mcLimiter(b-a,h-b);};
        MagneticPrimitive e;
        e.fluid.rho=recon(l.fluid.rho,c.fluid.rho,r.fluid.rho);
        e.fluid.u=recon(l.fluid.u,c.fluid.u,r.fluid.u);
        for (int k=0;k<3;++k) {
            e.fluid.utilde[k]=recon(l.fluid.utilde[k],c.fluid.utilde[k],r.fluid.utilde[k]);
            e.B[k]=recon(l.B[k],c.B[k],r.B[k]);
        }
        return e;
    };
    // fx and fy are the left and bottom faces of cell (i,j).
    const bool curved=!centers_.empty(), periodic=azimuthRing_ || columnSource_ || (!curved && ny_>1);
    const int width=nx_+!periodic, height=ny_+!periodic;
    auto xFace=[&](int i,int j){return periodic?index(i,j):std::clamp(j,0,ny_-1)*width+i;};
    auto yFace=[&](int i,int j){return periodic?index(i,j):j*nx_+std::clamp(i,0,nx_-1);};
    auto corner=[&](int i,int j){return periodic?index(i,j):j*width+i;};
    std::vector<State> fx(width*ny_),fy(nx_*height);
    const int xFaceCount=width*ny_, yFaceCount=nx_*height, cellCount=nx_*ny_;
    GRMHD_OMP_FOR
    for (int t=0;t<xFaceCount;++t) {
        const int j=t/width, i=t-j*width;
        const int k=xFace(i,j);
        const auto l=edge(i-1,j,0,1),r=edge(i,j,0,-1);
        if (azimuthRing_) fx[k]=centers_[k].faceFlux(l,r,eos_,2);
        else fx[k]=curved?xFaces_[k].faceFlux(l,r,eos_,0):riemann(l,r,eos_,0);
    }
    if (ny_>1) {
        GRMHD_OMP_FOR
        for (int t=0;t<yFaceCount;++t) {
            const int j=t/nx_, i=t-j*nx_;
            const int k=yFace(i,j);
            if ((northAxis_ && j==0) || (southAxis_ && j==ny_)) continue;
            const auto l=edge(i,j-1,1,1),r=edge(i,j,1,-1);
            fy[k]=curved?yFaces_[k].faceFlux(l,r,eos_,1):riemann(l,r,eos_,1);
        }
    }
    if (ny_>1 && ct_) {
        // Toth flux-CT. One signed EMF per lower-left corner, then average
        // the two endpoint EMFs on each face. The resulting corner divergence
        // telescopes under both stages of RK2.
        std::vector<double> emf(width*height);
        const int cornerCount=width*height;
        GRMHD_OMP_FOR
        for (int t=0;t<cornerCount;++t) {
            const int j=t/width, i=t-j*width;
            emf[corner(i,j)]=0.25*(fx[xFace(i,j)][6]+fx[xFace(i,j-1)][6]
                                  -fy[yFace(i,j)][5]-fy[yFace(i-1,j)][5]);
            if ((northAxis_ && j==0) || (southAxis_ && j==ny_)) emf[corner(i,j)]=0;
        }
        GRMHD_OMP_FOR
        for (int t=0;t<xFaceCount;++t) {
            const int j=t/width, i=t-j*width;
            fx[xFace(i,j)][6]=0.5*(emf[corner(i,j)]+emf[corner(i,j+1)]);
        }
        GRMHD_OMP_FOR
        for (int t=0;t<yFaceCount;++t) {
            const int j=t/nx_, i=t-j*nx_;
            fy[yFace(i,j)][5]=-0.5*(emf[corner(i,j)]+emf[corner(i+1,j)]);
        }
    }
    // The column source is the only path here that can reject its input, and
    // an exception may not leave an OpenMP region. It is also the path that
    // threaded() keeps serial, but the flag makes the rule unconditional.
    bool normalFieldTouched=false;
    GRMHD_OMP_FOR
    for (int t=0;t<cellCount;++t) {
        const int j=t/nx_, i=t-j*nx_;
        const int k=index(i,j);
        result[k]=curved && !azimuthRing_?centers_[k].source(p[k],eos_):State{};
        if (columnSource_) {
            result[k]=columnSource_(p[k]);
            if (result[k][5]!=0) normalFieldTouched=true;
        }
        for (int c=0;c<8;++c) {
            result[k][c]+=(fx[xFace(i,j)][c]-fx[xFace(i+1,j)][c])/dx_;
            if (ny_>1) result[k][c]+=(fy[yFace(i,j)][c]-fy[yFace(i,j+1)][c])/dy_;
        }
    }
    if (normalFieldTouched)
        throw std::invalid_argument("Column source changes normal field");
    BoundaryFlux net;
    auto facePair=[&](const State& low,const State& high,double area) {
        net.mass+=area*(low[0]-high[0]);
        net.energy+=area*(low[4]-high[4]);
    };
    if (!periodic) {
        for (int j=0;j<ny_;++j) facePair(fx[xFace(0,j)],fx[xFace(nx_,j)],dy_);
        if (ny_>1) for (int i=0;i<nx_;++i) facePair(fy[yFace(i,0)],fy[yFace(i,ny_)],dx_);
    }
    return net;
}

double FiniteVolumeMHD::mass() const {
    double sum=0;
    for (const auto& u:state_) sum+=u[0];
    return sum*dx_*dy_;
}

double FiniteVolumeMHD::energy() const {
    double sum=0;
    for (const auto& u:state_) sum+=u[4];
    return sum*dx_*dy_;
}

LimitCounts FiniteVolumeMHD::recover(std::vector<State>& states,std::vector<MagneticPrimitive>& p,
                                    std::vector<ThermalCounts>& cells) const {
    const int n=static_cast<int>(p.size());
    // One counter block per cell, summed in index order after the loop. That is
    // what keeps the totals, including the two floating point members, bit for
    // bit independent of the thread count: a shared accumulator would reduce in
    // whatever order the threads happened to finish.
    std::vector<LimitCounts> perCell(static_cast<size_t>(n));
    // An exception may not leave an OpenMP region, so a failure is recorded in
    // the cell's own slot and rethrown afterwards. Scanning the slots in order
    // reports the cell the serial loop would have reported, the lowest failing
    // index, without any synchronisation.
    struct CellFailure {int kind=0; RecoveryFailure why=RecoveryFailure::None;};
    std::vector<CellFailure> failures(static_cast<size_t>(n));
    GRMHD_OMP_FOR
    for (int i=0;i<n;++i) {
        const auto& u=states[i];
        const MagneticConserved q=centers_.empty()?
            MagneticConserved{{u[0],{u[1],u[2],u[3]},u[4]},{u[5],u[6],u[7]}}:centers_[i].localConserved(u);
        RecoveryStatus st;
        MagneticPrimitive local;
        const bool ok=magneticPrimitive(q,eos_,local,st);
        if (!ok && !(limits_.enabled && thermalBoundaryState(q,eos_,limits_.minEnergy/
                                     std::max(q.fluid.D,limits_.minDensity),local))) {
            failures[i]={1,st.failure};
            continue;
        }
        const double volume=dx_*dy_;
        if (!ok) {
            ++perCell[i].energyRecovery;
            if (doubleRepairHeating_) {
                MagneticConserved repaired;
                if (!magneticConserved(local,eos_,repaired)) {
                    failures[i]={2,st.failure}; continue;
                }
                auto heated=q;
                heated.fluid.tau+=2*(repaired.fluid.tau-q.fluid.tau);
                if (!magneticPrimitive(heated,eos_,local,st)) {
                    failures[i]={3,st.failure}; continue;
                }
            }
            // Fixed D,S,B: only the energy equation is repaired here.
            const auto repairedState=centers_[i].conserved(centers_[i].fromLocal(local),eos_);
            const double after=repairedState[4];
            cells[i].repairEnergy+=(after-u[4])*volume;
            // Diagnostics only. The line above states that the repair leaves D,
            // S and B alone; this measures the S part of that statement instead
            // of taking it on trust, and is expected to read zero.
            double repairDS=0;
            for(int d=1;d<4;++d) {
                const double c=repairedState[d]-u[d];
                repairDS+=c*c;
            }
            cells[i].repairMomentum+=std::sqrt(repairDS)*volume;
        }
        const double beforeU=local.fluid.u;
        const bool changed=applyLimits(local,limits_,perCell[i]);
        if (!cells.empty()) {
            cells[i].floors+=perCell[i].energy;
            cells[i].repairs+=!ok;
        }
        p[i]=centers_.empty()?local:centers_[i].fromLocal(local);
        const double w=centers_.empty()?1:centers_[i].weight();
        for(int d=0;d<3;++d) p[i].B[d]=u[5+d]/w;
        if(changed || !ok) {
            const auto next=centers_[i].conserved(p[i],eos_);
            if (perCell[i].energy) {
                auto before=p[i];
                before.fluid.u=beforeU; // same capped velocity and density, isolate the u floor
                cells[i].floorEnergy+=(next[4]-centers_[i].conserved(before,eos_)[4])*volume;
            }
            perCell[i].massAdded+=(next[0]-u[0])*volume;
            perCell[i].energyAdded+=(next[4]-u[4])*volume;
            // Diagnostics only, and read before the write below because u is a
            // reference into states[i]. This is the momentum the limiter puts
            // into the solution at this cell, floors and repair together: the
            // only route by which limiter activity can reach the field, since
            // the loop below rewrites indices 0 to 4 and never 5 to 7.
            if (!cells.empty()) {
                double limiterDS=0;
                for(int d=1;d<4;++d) {
                    const double c=next[d]-u[d];
                    limiterDS+=c*c;
                }
                cells[i].limiterMomentum+=std::sqrt(limiterDS)*volume;
            }
            for(int d=0;d<5;++d) states[i][d]=next[d];
        }
    }
    for (int i=0;i<n;++i) {
        if (failures[i].kind==2) throw std::runtime_error("Invalid thermal control state");
        if (failures[i].kind==3) throw std::runtime_error("Thermal control inversion failed");
        if (failures[i].kind==1)
            throw std::runtime_error("MHD recovery cell "+std::to_string(i)+" t="+
                                     std::to_string(time_)+" "+toString(failures[i].why));
    }
    LimitCounts counts;
    for (int i=0;i<n;++i) counts.add(perCell[i]);
    return counts;
}

void FiniteVolumeMHD::step(double dt) {
    if (!(dt>0 && dt<=maxDt() && time_+dt>time_)) throw std::invalid_argument("Invalid CFL step");
    std::vector<State> stage(state_.size()),derivative(state_.size());
    auto candidate=primitives_;
    const auto b0=rhs(primitives_,derivative);
    const int cells=static_cast<int>(stage.size());
    GRMHD_OMP_FOR
    for (int i=0;i<cells;++i) for (int c=0;c<8;++c)
        stage[i][c]=state_[i][c]+dt*derivative[i][c];
    std::vector<ThermalCounts> thermal(thermalCounts_.size());
    auto first=recover(stage,candidate,thermal);
    const auto b1=rhs(candidate,derivative);
    for (auto& cell:thermal) {
        cell.floorEnergy*=0.5;
        cell.repairEnergy*=0.5;
        cell.repairMomentum*=0.5;
        cell.limiterMomentum*=0.5;
    }
    GRMHD_OMP_FOR
    for (int i=0;i<cells;++i) for (int c=0;c<8;++c)
        stage[i][c]=0.5*(state_[i][c]+stage[i][c]+dt*derivative[i][c]);
    auto last=recover(stage,candidate,thermal);
    for (size_t i=0;i<thermal.size();++i) {
        thermalCounts_[i].floors+=thermal[i].floors;
        thermalCounts_[i].repairs+=thermal[i].repairs;
        thermalCounts_[i].floorEnergy+=thermal[i].floorEnergy;
        thermalCounts_[i].repairEnergy+=thermal[i].repairEnergy;
        thermalCounts_[i].repairMomentum+=thermal[i].repairMomentum;
        thermalCounts_[i].limiterMomentum+=thermal[i].limiterMomentum;
    }
    first.massAdded*=0.5;
    first.energyAdded*=0.5;
    counts_.add(first);
    counts_.add(last);
    boundaryMass_+=0.5*dt*(b0.mass+b1.mass);
    boundaryEnergy_+=0.5*dt*(b0.energy+b1.energy);
    state_.swap(stage);
    primitives_.swap(candidate);
    time_+=dt;
    trackDivergence();
}

void FiniteVolumeMHD::advanceTo(double end) {
    if (!std::isfinite(end) || end<time_) throw std::invalid_argument("Invalid end time");
    while (time_<end) step(std::min(end-time_,maxDt()));
}

// Both peaks in one sweep. The absolute value differences the densitised
// field and divides by the mesh spacing, so it grows as 1/(dx dy) at fixed
// field and cannot carry a resolution-independent bound on its own.
//
// The relative value divides each corner's divergence by the scale of the very
// terms differenced AT THAT CORNER, |S^x|/dx + |S^y|/dy from the same four
// states. It is therefore the relative cancellation error of that difference,
// it is dimensionless, and it is invariant under refinement of either mesh
// direction. Dividing the peak divergence by a maximum scale taken over the
// whole mesh is not invariant: when the two maxima sit in different cells, the
// ratio grows as 1/dx under radial refinement for a purely arithmetic reason.
FiniteVolumeMHD::DivergencePeak FiniteVolumeMHD::divergencePeak(std::vector<double>* samples) const {
    DivergencePeak out{};
    if (ny_==1) return out; // Bx constant by the constructor and identically zero normal flux.
    const int start=centers_.empty()?0:1;
    // A relative measure says nothing where the field has underflowed. Outside
    // the support of a tapered seed the densitised components are subnormal
    // residues of order 1e-322, and the ratio of two subnormals is arbitrary:
    // such a corner once returned exactly 0.5 on an otherwise admissible grid.
    // Only corners carrying at least this fraction of the peak cell scale are
    // taken. The fraction is fixed by machine precision and by the level being
    // tested, not by any result: the rounding floor of a corner holding a
    // fraction f of the peak is about eps/f, so f=1e-3 leaves the measure
    // sensitive to 2e-13, two orders below the bound it has to resolve, while
    // a corner holding less than a thousandth of the peak field is blind at
    // that level by construction.
    constexpr double kCornerFloor=1e-3;
    double peakCellScale=0;
    for (int j=0;j<ny_;++j) for (int i=0;i<nx_;++i) {
        const auto& s=state_[index(i,j)];
        peakCellScale=std::max(peakCellScale,
                               std::abs(s[5])/dx_+std::abs(s[6])/dy_);
    }
    const double cornerFloor=kCornerFloor*peakCellScale;
    for (int j=start;j<ny_;++j) for (int i=start;i<nx_;++i) {
        const auto& c=state_[index(i,j)];
        const auto& l=state_[index(i-1,j)];
        const auto& b=state_[index(i,j-1)];
        const auto& lb=state_[index(i-1,j-1)];
        const double div=0.5*(((c[5]-l[5])+(b[5]-lb[5]))/dx_+
                              ((c[6]-b[6])+(l[6]-lb[6]))/dy_);
        out.absolute=std::max(out.absolute,std::abs(div));
        const double sx=std::max(std::max(std::abs(c[5]),std::abs(l[5])),
                                 std::max(std::abs(b[5]),std::abs(lb[5])));
        const double sy=std::max(std::max(std::abs(c[6]),std::abs(l[6])),
                                 std::max(std::abs(b[6]),std::abs(lb[6])));
        // A field-free corner has no scale and is skipped rather than made 0/0,
        // and so is a corner below the floor declared above.
        const double scale=sx/dx_+sy/dy_;
        if (scale>0 && scale>=cornerFloor) {
            const double rel=std::abs(div)/scale;
            // Same comparison std::max made, so the value is unchanged; the
            // indices simply record which corner won it.
            if (rel>out.relative) {out.relative=rel; out.i=i; out.j=j;}
            if (samples) samples->push_back(rel);
        }
    }
    return out;
}

double FiniteVolumeMHD::divergence() const {return divergencePeak().absolute;}

std::vector<double> FiniteVolumeMHD::cellRelativeDivergences() const {
    std::vector<double> all;
    if (nx_>1 && ny_>1)
        all.reserve(static_cast<size_t>(nx_-1)*static_cast<size_t>(ny_-1));
    divergencePeak(&all);
    return all;
}

void FiniteVolumeMHD::trackDivergence() {
    const DivergencePeak p=divergencePeak();
    // Retained as computed, before the running maxima below consume it. No
    // extra sweep and no change to either maximum.
    lastCellRelative_=p.relative;
    lastCellI_=p.i; lastCellJ_=p.j;
    peakDivergence_=std::max(peakDivergence_,p.absolute);
    // Same comparison std::max made, so peakCellRelative_ takes exactly the
    // values it took before; the three lines beside it record where and when
    // the running maximum was last raised.
    if (p.relative>peakCellRelative_) {
        peakCellRelative_=p.relative;
        peakCellI_=p.i; peakCellJ_=p.j; peakCellTime_=time_;
    }
}
}
