#pragma once

#include "physics/engine/coastal.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace tl::phys {

// Matches swWaveDispersionShoal at the ocean face. k0 is the deep-water
// wavenumber. Ks accounts for the change in group velocity on the shelf.
inline double waveDispersionShoal(double k0, double depth, double& ks) {
    double h = std::max(depth, 0.02);
    double y = k0 * h;
    if (y >= 4.5) { ks = 1.0; return k0; }
    double t0 = std::tanh(std::max(y, 1e-4));
    double corr = 1.0 + t0 * (1.0 - t0) * (0.14227804 + 0.13773981 * t0);
    double kl = k0 * corr / std::sqrt(std::max(t0, 1e-5));
    double kh = kl * h;
    if (kh >= 4.5) { ks = 1.0; return kl; }
    double tk = std::max(std::tanh(kh), 1e-4);
    double base = std::max(1.0 + kh * (1.0 / tk - tk), 0.01);
    ks = std::clamp((1.0 / std::sqrt(base)) * (1.0 / std::sqrt(std::sqrt(tk))), 0.45, 4.0);
    return kl;
}

// Initialise the incoming mode of the one-inlet shallow-water strip.
// Read still depths in metres, then store water depth and discharge per
// unit width. The same operation serves the packed GPU and CPU grids.
template<class Depth, class Store>
void seedBeachWaves(const CoastalWaveForcing& waves, double time,
                    int nx, int nz, double x0, double cell, double gravity,
                    double minDepth, double maxSpeed, Depth depth, Store store) {
    if (!waves.enabled || !(gravity > 0.0) || !(maxSpeed > 0.0) || nx<=0 || nz<=0) return;
    auto incoming = [](const CoastalWaveComponent& a){
        return a.flags < 4 && a.amp > 1e-4 && a.kz > 0 && a.k0 > 0 && a.omega > 0;
    };
    const int count=std::clamp(waves.count,0,10);
    if (std::none_of(waves.comp,waves.comp+count,incoming)) return;
    struct Wave { double phase, omega, sx, flux; };
    struct Perturbation { float eta, x, z, weight; };
    std::vector<Perturbation> field(size_t(nx)*nz);
    const double harmonic=0.55*std::clamp(waves.chop,0.0,2.0);
    double imbalance=0, weight=0;
    for (int i=0; i<nx; ++i) {
        double inlet=depth(i);
        if (inlet<=2.0*minDepth) continue;
        const double x=x0+(i+0.5)*cell;
        const double c0=std::sqrt(gravity*inlet);
        Wave band[10];
        int n=0;
        for (int k=0; k<count; ++k) {
            const auto& a=waves.comp[k];
            if (!incoming(a)) continue;
            double ks;
            double kx=waveDispersionShoal(a.k0,inlet,ks)*a.kx;
            double sx=kx/a.omega;
            // No propagating long-wave solution for this tangential mode.
            if (std::abs(sx*c0)>=1.0) continue;
            double normal=c0*std::sqrt(1.0-sx*sx*c0*c0);
            band[n++]={a.omega*time-kx*x+a.phase,a.omega,sx,a.amp*ks*std::sqrt(normal)};
        }
        // Stop at the first dry barrier. A disconnected pool must stay at rest.
        for (int j=0; n && j<nz; ++j) {
            const int k=j*nx+i;
            double h=depth(k);
            if (h<=2.0*minDepth) break;
            double c=std::sqrt(gravity*h);
            double eta=0, dx=0, dz=0, power=0;
            for (int b=0; b<n; ++b) {
                Wave& w=band[b];
                // Conserve tangential wavenumber. Integrate normal phase from
                // the inlet instead of multiplying local k by total distance.
                double sx=w.sx*c;
                if (std::abs(sx)>=1.0) { w.flux=0; continue; }
                const double sz=std::sqrt(1.0-sx*sx);
                const double step=w.omega*sz*cell/c;
                const double phase=w.phase-0.5*step;
                w.phase-=step;
                // Constant energy flux through a section normal to the beach.
                double a=w.flux/std::sqrt(c*sz);
                double wave=a*std::sin(phase)*(1.0+harmonic*std::cos(phase));
                eta+=wave; dx+=wave*sx; dz+=wave*sz;
                power+=a*a;
            }
            // Hs = 4 sqrt(variance). Limit Hs/h to 0.78 and individual
            // excursions to half the local breaker height.
            const double halfHs=std::sqrt(2.0*power*(1.0+0.25*harmonic*harmonic));
            const double scale=0.39*h/std::max({0.39*h,halfHs,std::abs(eta),std::sqrt(dx*dx+dz*dz)});
            // A mean correction in deeper water preserves the tide volume
            // without changing the forcing at the inlet or wetting dry beds.
            double taper=std::min(h,1.0)*std::min(j*cell/5.0,1.0);
            auto& f=field[k];
            f={float(scale*eta),float(scale*dx),float(scale*dz),float(taper)};
            imbalance+=f.eta;
            weight+=f.weight;
        }
    }
    if (!(weight>0)) return;
    double mean=imbalance/weight;
    // Bound the correction by 5 cm, or 5% in water shallower than 1 m.
    double gain=0.05/std::max(0.05,std::abs(mean));
    for (size_t k=0; k<field.size(); ++k) {
        const auto& f=field[k];
        if (f.weight==0 && f.eta==0 && f.x==0 && f.z==0) continue;
        double h=depth(k);
        double offset=mean*f.weight;
        double hn=h+gain*(f.eta-offset);
        // Match the incident Riemann invariant, u=2(c_new-c_still),
        // keeping near-dry trough velocities bounded.
        double factor=gain*2.0*hn*std::sqrt(gravity)/(std::sqrt(hn)+std::sqrt(h));
        double qx=factor*f.x, qz=factor*(f.z-offset);
        double limit=maxSpeed*hn/std::max(maxSpeed*hn,std::sqrt(qx*qx+qz*qz));
        store(k,hn,qx*limit,qz*limit);
    }
}

} // namespace tl::phys
