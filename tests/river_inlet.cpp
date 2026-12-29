// Check the exact finite-volume upstream source independent of terrain,
// friction, wave forcing and rendering.
#include "physics/engine/coastal.h"
#include <cassert>
#include <cmath>
#include <cstdio>
using namespace tl::phys;

static void close(double lhs,double rhs,double eps=2e-10){
    if(std::abs(lhs-rhs) > eps*(1+std::abs(rhs))) {
        std::fprintf(stderr,"Mismatch %.15g vs %.15g\n",lhs,rhs);
    }
    assert(std::isfinite(lhs) && std::abs(lhs-rhs)<=eps*(1+std::abs(rhs)));
}

int main(){
    // Widths from a subcell trickle to an estuary much wider than the grid.
    for(double dx:{0.25,2./3.,2.}) for(double a:{0.002,0.2,14.,128.,1024.})
        for(double c:{0.,0.11,-128.,-135.,129.,1024.}){
            RiverInlet river{c,a,1.8,0.25,-1.2};
            double flux=0;
            for(int i=0;i<std::lround(256/dx);++i)
                flux+=river.meanFlux(-128+i*dx,dx)*dx;
            auto integral=[&](double x){
                double u=std::clamp((x-c)/a,-1.,1.);
                return river.peak*a*(u-u*u*u/3);
            };
            close(flux,integral(128)-integral(-128));
        }
    constexpr int nx=40, nz=27;
    constexpr double dx=0.25, dt=0.01;
    CoastalSim sim;
    assert(sim.init(nx,nz,0,0,dx,9.81,std::vector<double>(nx*nz,0),
                    std::vector<CoastalMaterial>(nx*nz),0.7));
    auto& p=sim.params;
    p.river={4.817,1.128,0.46,0.08,-0.59};
    p.substeps=1;
    p.windSpeed=p.infiltration=p.drainage=p.evaporation=p.friction=p.windDrag=0;
    p.exnerErode=p.exnerDeposit=p.sedimentDeposit=p.sedimentErode=0;
    p.canonical=0;
    p.foamPopulation=false;
    sim.setInitialState(0,0.7,0.2);
    const double initial=sim.volume();
    double rate=4./3.*p.river.halfWidth*p.river.peak;
    sim.step(dt,dt);
    close(sim.volume()-initial,rate*dt);
    double qx=0,qz=0;
    for(int k=0;k<nx*nz;++k){
        qx+=sim.grid->qx[k]*dx*dx;
        qz+=sim.grid->qy[k]*dx*dx;
    }
    close(qx,dt*rate*p.river.vx,1e-7);
    close(qz,dt*rate*p.river.vz,1e-7);
    for(int frame=1;frame<100;++frame) sim.step(dt,(frame+1)*dt);
    close(sim.volume()-initial,rate*100*dt);
    p.river={};
    for(int frame=100;frame<130;++frame) sim.step(dt,(frame+1)*dt);
    close(sim.volume()-initial,rate*100*dt);
    assert(sim.stabilityClamps==0);
    std::printf("PASS partial widths, first-step momentum and %.12f m3 after inlet closed\n",sim.volume()-initial);
}
