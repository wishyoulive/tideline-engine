#include "sim/marine_aerosol.h"
#include "sim/atmosphere.h"
#include <algorithm>
#include <cmath>

namespace tl {
namespace {
namespace w = phys::w3d;
using Model = MarineAerosol::Model;
using Cell = MarineAerosol::Cell;
constexpr int n = Atmosphere::side, middle = Atmosphere::mid * (n + 1);
constexpr double dx = Atmosphere::dx, dz = Atmosphere::dz, area = Atmosphere::area;
constexpr double saltDensity = 2160, viscosity = 1.81e-5;

// Moments of the Monahan bubble source integrated over 1–10 µm at 80% RH.
// Use distinct area- and settling-weighted dry radii for this coarse mode.
constexpr double massScale = 1.473974e-13, opticalRadius = 1.68442e-6, settlingRadius = 2.57679e-6;
constexpr double initialCap = 50e-6;

bool compatible(const Model& a) {
    const auto& c = a.config();
    return c.nx == n && c.ny == n && c.nz == n && c.dx == dx && c.dy == dx && c.dz == dz &&
           c.periodicX && c.periodicY;
}

double emission(const Model& a, MarineAerosol::Source source, int col) {
    if (!a.surfaceType[col] || !(source.seaSalinity > 0 && source.marineFraction > 0 &&
        source.windFactor > 0 && source.resolved >= 0 && source.resolved <= 1)) return 0;
    const int i = col % n, j = col / n;
    const double speed = std::hypot(a.velocityUAtCell(i,j,0), a.velocityVAtCell(i,j,0)) / source.windFactor;
    const double ocean = std::min(1.,source.marineFraction) * (col == middle ? 1 - source.resolved : 1);
    return massScale * std::pow(std::min(speed,20.),3.41) * ocean * std::min(100.,source.seaSalinity) / 35;
}

// Kappa growth without a curvature term. Water here changes the particle
// cross section and drag only. It is not a prognostic moisture source.
double growth(const Model& a, int c) {
    const int k = c / (n*n);
    const double sat = w::satMixingRatio(a.tempAt(c%n,c/n%n,k),a.presRef[k]);
    const double rh = std::clamp(a.qv[c]/std::max(1e-15,sat),0.,.95);
    return std::cbrt(1 + 1.1*rh/(1-rh));
}

double cloudSpeed(const Model& a, int c) {
    const double qc = a.qc[c], qi = a.qi[c];
    if (qc+qi <= 0) return 0;
    // Integrate Stokes settling over the weather model's shape-10 gamma
    // spectrum (M5/M3). Ice sediments at its host model's fixed speed.
    double liquid = 0;
    if (qc > 0 && !a.cloudDrops.empty() && a.cloudDrops[c] > 0) {
        const double scale = std::cbrt(3*qc/(4*w::kPi*w::WaterDensity*a.cloudDrops[c]*10*11*12));
        liquid = std::min(.25,2*a.config().gravity*(w::WaterDensity-a.rho0Cell[c])*
                          scale*scale*13*14/(9*viscosity));
    }
    return (liquid*qc + .2*qi)/(qc+qi);
}

// The swept volume rate of a collector population with effective
// diameter D and volume fraction V is 3 V v / (2 D). Coarse salt has
// finite inertia. Collection rises smoothly with the Stokes number.
struct Sweep {
    double air = 0, cloud = 0;
    void add(double volume, double speed, double diameter, double response) {
        const double rate = 1.5*volume*speed/diameter;
        const double st = 2*response*speed/diameter;
        const double efficiency = st/(st+.35);
        air += rate*efficiency*efficiency;
        cloud += rate*.8;
    }
};

void move(double& from, double& to, double amount) {
    const double accepted = std::clamp(amount,0.,from);
    from -= accepted;
    to += accepted;
}

void collect(double& from, double& to, double capacity, double exposure) {
    if (from > 0 && capacity > to && exposure > 0)
        move(from,to,std::min(capacity-to, -from*std::expm1(-exposure)));
}
} // namespace

void MarineAerosol::initialize(const Model& a, Source source) {
    load = {};
    totals = {};
    if (!compatible(a)) return;
    // Start new marine sites with a modest boundary-layer background.
    // A fresh or inland site has no implicit imported salt.
    for (int col = 0; col < columns; ++col) {
        const double initial = std::min(initialCap,6*3600*emission(a,source,col));
        load[col].air = .6*initial;
        load[col+columns].air = .3*initial;
        load[col+2*columns].air = .1*initial;
        totals.initialKg += area*initial;
    }
}

void MarineAerosol::transport(const Model& a, double dt) {
    // Positive upwind advection and symmetric eddy exchange. The outgoing
    // portions use the same donor for all three phases. Limit their sum,
    // rather than clamping negative mass after a high-Courant event.
    std::array<Cell,cells> next{};
    for (int c = 0; c < cells; ++c) {
        const auto& donor = load[c];
        if (donor.air + donor.cloud + donor.falling == 0) continue;
        const int i = c%n, j = c/n%n, k = c/columns;
        const int neighbor[] = {a.cidx((i+1)%n,j,k), a.cidx((i+n-1)%n,j,k),
                                a.cidx(i,(j+1)%n,k), a.cidx(i,(j+n-1)%n,k),
                                c+columns, c-columns};
        double fraction[] = {a.u[a.uidx(i+1,j,k)],-a.u[a.uidx(i,j,k)],
                             a.v[a.vidx(i,j+1,k)],-a.v[a.vidx(i,j,k)],
                             a.w[a.widx(i,j,k+1)],-a.w[a.widx(i,j,k)]};
        double total = 0;
        for (int face = 0; face < 6; ++face) {
            const int b = neighbor[face];
            auto& f = fraction[face];
            if (b < 0 || b >= cells) { f = 0; continue; }
            const double ds = face < 4 ? dx : dz;
            const double diffusivity = .5*(a.kh[c]+a.kh[b]);
            const double densityRatio = .5*(1+a.rho0Cell[b]/a.rho0Cell[c]);
            f = dt/ds * densityRatio * (std::max(0.,f)+diffusivity/ds);
            total += f;
        }
        auto send = [&](int index, double part) {
            auto& into = next[index];
            into.air += part*donor.air;
            into.cloud += part*donor.cloud;
            into.falling += part*donor.falling;
        };
        const double scale = 1 / std::max(1.,total);
        send(c,std::max(0.,1-total));
        for (int face = 0; face < 6; ++face)
            if (fraction[face] > 0) send(neighbor[face],scale*fraction[face]);
    }
    load = next;
}

double MarineAerosol::step(const Model& a, Source source, double dt,
                           std::span<const double,columns> priorPrecip) {
    if (!compatible(a) || !(dt > 0 && dt <= 12)) return 0;
    double emitted = 0, depositedDry = 0, depositedWet = 0;
    for (int col = 0; col < columns; ++col) {
        const double mass = emission(a,source,col)*dt;
        load[col].air += mass;
        emitted += mass;
    }
    totals.emittedKg += emitted*area;
    if (totals.initialKg + totals.emittedKg == 0) return 0;
    transport(a,dt);
    double centralDry = 0;
    // Work upwards so particles entering the layer below cannot fall
    // twice in one substep. Host integration uses dt <= 12 s.
    for (int c = 0; c < cells; ++c) {
        auto& s = load[c];
        if (s.air+s.cloud+s.falling == 0) continue;
        const double rho = a.rho0Cell[c], g = a.config().gravity;
        const double scale = growth(a,c);
        const double density = w::WaterDensity + (saltDensity-w::WaterDensity)/(scale*scale*scale);
        const double radius = settlingRadius*scale;
        const double response = 2*(density-rho)*radius*radius/(9*viscosity);
        const double cloud = rho*(a.qc[c]+a.qi[c]), rain = rho*a.qr[c], snow = rho*a.qs[c];
        const double cloudCap = maxLoading*dz*cloud, precipCap = maxLoading*dz*(rain+snow);
        // Transfer excess from a shrinking cloud into available precipitation.
        // Evaporation of the last carrier returns the residual to free aerosol.
        move(s.cloud,s.falling,std::min(s.cloud-cloudCap,precipCap-s.falling));
        move(s.cloud,s.air,s.cloud-cloudCap);
        move(s.falling,s.air,s.falling-precipCap);
        // Soluble activation approaches a one-minute timescale in a thick cloud.
        collect(s.air,s.cloud,cloudCap,dt/60 * cloud/(cloud+5e-5));
        const double speed = a.rainFallSpeedMps(rho,a.qr[c]);
        Sweep sweep;
        if (speed > 0) {
            // Marshall-Palmer area-weighted diameter, M3/M2 = 3/lambda.
            const double diameter = 3*std::sqrt(std::sqrt(rain/(w::kPi*w::WaterDensity*8e6)));
            sweep.add(rain/w::WaterDensity,speed,diameter,response);
        }
        if (snow > 0) sweep.add(snow/100.,1.2,.001,response);
        collect(s.cloud,s.falling,precipCap,sweep.cloud*dt);
        collect(s.air,s.falling,precipCap,sweep.air*dt);

        const double fall = rain+snow > 0 ? (speed*rain+1.2*snow)/(rain+snow) : 0;
        const double dry = s.air * std::min(1.,response*g*dt/dz);
        const double mist = s.cloud * std::min(1.,cloudSpeed(a,c)*dt/dz);
        const double drops = s.falling * std::min(1.,fall*dt/dz);
        if (c >= columns) {
            auto& below = load[c-columns];
            move(s.air,below.air,dry);
            move(s.cloud,below.cloud,mist);
            move(s.falling,below.falling,drops);
        } else {
            // Modelled sedimentation may differ from the host flux, particularly
            // in trace drizzle. Never deposit wet salt without actual fallout.
            const double water = std::max(0.,a.surfacePrecip[c]-priorPrecip[c]);
            const double wet = std::min(mist+drops,maxLoading*water);
            const double fraction = mist+drops > 0 ? wet/(mist+drops) : 0;
            s.air -= dry;
            s.cloud -= fraction*mist;
            s.falling -= fraction*drops;
            depositedDry += dry;
            depositedWet += wet;
            if (c == middle) {
                centralDry = dry;
                totals.dryKgM2 += dry;
                totals.wetKgM2 += wet;
                totals.heldWetKgM2 += wet;
            }
        }
    }
    totals.dryKg += depositedDry*area;
    totals.wetKg += depositedWet*area;
    return centralDry;
}

double MarineAerosol::deliverWet(double portion) {
    if (!(portion > 0)) return 0;
    const double out = totals.heldWetKgM2*std::clamp(portion,0.,1.);
    totals.heldWetKgM2 -= out;
    totals.suppliedWetKgM2 += out;
    return out;
}

MarineAerosol::Budget MarineAerosol::budget() const {
    auto b = totals;
    for (const auto& c : load) {
        b.airborneKg += c.air*area;
        b.cloudKg += c.cloud*area;
        b.fallingKg += c.falling*area;
    }
    return b;
}

MarineAerosol::Optics MarineAerosol::optics(const Model& a) const {
    Optics result;
    if (!compatible(a)) return result;
    // Geometric extinction efficiency of 2 for the coarse mode.
    for (int c = middle; c < cells; c += columns) {
        if (load[c].air == 0) continue;
        const double scale = growth(a,c);
        const double depth = 1.5*load[c].air*scale*scale/(saltDensity*opticalRadius);
        result.opticalDepth += depth;
        if (c == middle) {
            result.saltUgM3 = load[c].air/dz*1e9;
            result.extinction = depth/dz;
        }
    }
    return result;
}

template<class Self, class Visitor>
void MarineAerosol::fields(Self& s, Visitor visit) {
    auto& b = s.totals;
    visit(b.initialKg,initialCap*columns*area);
    for (auto* x : {&b.emittedKg,&b.dryKg,&b.wetKg}) visit(*x,1e19);
    for (auto* x : {&b.dryKgM2,&b.wetKgM2,&b.suppliedWetKgM2,&b.heldWetKgM2}) visit(*x,1e12);
    for (auto& c : s.load)
        for (auto* x : {&c.air,&c.cloud,&c.falling}) visit(*x,1e6);
}

void MarineAerosol::save(std::vector<double>& state) const {
    fields(*this,[&](double v,double){ state.push_back(v); });
}

bool MarineAerosol::restore(std::span<const double> state) {
    if (state.size()!=stateSize) return false;
    MarineAerosol next;
    bool valid = true;
    std::size_t i = 0;
    fields(next,[&](double& v,double max) {
        v = state[i++];
        if (!(v >= 0 && v <= max)) valid = false;
    });
    if (!valid) return false;
    const auto b = next.budget();
    const double tolerance = 1e-9*(b.initialKg+b.emittedKg);
    if (std::abs(b.residualKg()) > tolerance ||
        b.dryKgM2*area > b.dryKg+tolerance || b.wetKgM2*area > b.wetKg+tolerance ||
        std::abs(b.heldWetKgM2+b.suppliedWetKgM2-b.wetKgM2) > 1e-9*b.wetKgM2) return false;
    *this = next;
    return true;
}

} // namespace tl
