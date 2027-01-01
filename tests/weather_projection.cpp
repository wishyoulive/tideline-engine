#include "physics/engine/weather3d.h"
#include "physics/engine/weather_projection.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>

using namespace tl::phys::w3d;
using Projection=detail::PeriodicProjection;

// Start with a known pressure, then build the RHS independently by adding
// equal and opposite mass fluxes to the cells on either side of each face.
static void manufactured(bool stratified){
    constexpr int n=Projection::side;
    constexpr double dx=1000, dy=570, dz=375;
    std::array<double,n> rho;
    Projection::Field pressure, rhs{}, result;
    for(int k=0;k<n;++k) rho[k]=stratified ? 1.22*std::exp(-k*0.081) : 1.2;
    auto index=[](int i,int j,int k){return (k*n+j)*n+i;};
    for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i){
        const int c=index(i,j,k);
        pressure[c]=0.03*k*k+std::cos(0.13*c)+std::sin(0.41*i*j)+(i%2 ? 1 : -1);
    }
    const double mean=std::accumulate(pressure.begin(),pressure.end(),0.)/pressure.size();
    for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i){
        const int c=index(i,j,k);
        auto face=[&](int other,double density,double spacing){
            const double flux=density*(pressure[other]-pressure[c])/(spacing*spacing);
            rhs[c]+=flux;
            rhs[other]-=flux;
        };
        face(index((i+1)%n,j,k),rho[k],dx);
        face(index(i,(j+1)%n,k),rho[k],dy);
        if(k+1<n) face(index(i,j,k+1),0.5*(rho[k]+rho[k+1]),dz);
    }
    double residual=1;
    result.fill(-7);
    // An unacceptable solution must leave the iterative warm start untouched.
    assert(!Projection::solve(rho,dx,dy,dz,rhs,result,1.e-30,residual));
    for(double x:result) assert(x==-7);
    assert(Projection::solve(rho,dx,dy,dz,rhs,result,1.e-8,residual));
    assert(residual<1.e-12);
    for(size_t c=0;c<pressure.size();++c)
        assert(std::abs(result[c]-(pressure[c]-mean))<1.e-11);
    rhs.fill(0);
    assert(Projection::solve(rho,dx,dy,dz,rhs,result,1.e-8,residual));
    for(double x:result) assert(x==0);
}

static void trajectory(int nx,int ny,bool periodicX,bool periodicY,bool hill){
    WeatherConfig cfg;
    cfg.nx=nx; cfg.ny=ny; cfg.nz=Projection::side;
    cfg.periodicX=periodicX; cfg.periodicY=periodicY;
    cfg.dx=1000;
    cfg.dy=650;
    cfg.dz=375;
    cfg.turbulence=TurbulenceScheme::Smagorinsky;
    if(hill){
        cfg.terrainHeight.assign(cfg.cols(),0);
        cfg.terrainHeight[2]=cfg.dz;
    }
    WeatherModel3D model(cfg);
    model.initializeReferenceState(0.65);
    for(int k=0;k<cfg.nz;++k) for(int j=0;j<cfg.ny;++j) for(int i=0;i<cfg.nx;++i){
        const int c=model.cidx(i,j,k);
        model.u[model.uidx(i,j,k)]=1.5*std::sin(c*0.32);
        model.v[model.vidx(i,j,k)]=std::cos(c*0.17);
        model.w[model.widx(i,j,k)]=0.4*std::sin(c*0.22);
        model.qc[c]=0.0001*(1.2+std::sin(c*0.05));
        model.qs[c]=0.0001*(1.2+std::cos(c*0.11));
    }
    const double water=model.totalWaterKg();
    const bool direct=nx==Projection::side && ny==Projection::side && periodicX && periodicY && !hill;
    WeatherModel3D replay(cfg);
    for(int step=0;step<12;++step){
        model.step(0.1);
        assert(model.lastProjectionResidual<=1.e-8);
        assert((model.lastProjectionIters==0)==direct);
        assert(model.maxAbsDivergence()<1.e-8);
        assert(std::abs(model.totalWaterKg()-water)<1.e-11*water);
        if(step==5) assert(replay.restore(model.snapshot()));
        if(step>5){
            replay.step(0.1);
            assert(replay.snapshot()==model.snapshot());
        }
    }
}

int main(){
    manufactured(false);
    manufactured(true);
    trajectory(8,8,true,true,false);
    trajectory(8,8,true,true,true);
    trajectory(8,8,false,true,false);
    trajectory(6,8,true,true,false);
    // Momentum diffusion uses wrapped neighbours and stored wall faces.
    // Include single-cell axes and a stepped boundary in each orientation.
    trajectory(1,8,true,false,true);
    trajectory(6,1,false,true,true);
    trajectory(7,6,false,false,true);
    std::puts("PASS pressure reconstruction, fallback, water conservation and exact weather restart");
}
