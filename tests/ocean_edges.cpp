// Physical tests of the subcritical chart boundary, independent of the renderer.
#include "physics/engine/coastal.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>

using namespace tl::phys;
namespace {
constexpr int n=18;
constexpr double dx=.25, dt=.01, g=9.81, x0=-2.75, z0=-72;
constexpr double level=0, d=2, k=2.5; // k*d=5, no shoaling phase correction
constexpr double halfPi=1.5707963267948966;

void setup(CoastalSim& sim, const std::vector<double>& bed) {
    const bool ready=sim.init(n,n,x0,z0,dx,g,bed,std::vector<CoastalMaterial>(n*n),level);
    assert(ready);
    auto& p=sim.params;
    p.oceanEdges=true;
    p.windSpeed=p.infiltration=p.drainage=p.evaporation=p.friction=p.windDrag=0;
    p.sedimentDeposit=p.sedimentErode=p.foamGen=0;
    p.substeps=1;
    p.foamPopulation=false;
    p.canonical=0;
    sim.waves.enabled=true;
    sim.setInitialState(0,level,.2);
}

struct Pair { double x,z; };
Pair rotate(Pair v, int turns){
    while(turns-->0) v={-v.z,v.x};
    return v;
}
int index(int i,int j,int turns){
    while(turns-->0){
        const int old=i;
        i=n-1-j;
        j=old;
    }
    return j*n+i;
}
void force(CoastalSim& sim, Pair direction, double phase, int turns){
    auto w=rotate(direction,turns);
    // Rotate about the centre while retaining the solver's phase origin.
    phase+=k*((w.x-direction.x)*(x0+n*dx/2)+(w.z-direction.z)*n*dx/2);
    sim.waves.count=1;
    sim.waves.comp[0]={.06,k,w.x,w.z,std::sqrt(g*k),phase,1};
}
void close(double a,double b,double tol=1e-10){
    if(!(std::abs(a-b) <= tol)) std::fprintf(stderr,"%.14g vs %.14g\n",a,b);
    assert(std::abs(a-b) <= tol);
}

void singleEdge(){
    for(int r=0;r<4;++r){
        CoastalSim sim;
        setup(sim,std::vector<double>(n*n,-d));
        force(sim,{1,0},halfPi+k*x0-std::sqrt(g*k)*dt,r);
        std::fill(sim.sediment.begin(),sim.sediment.end(),.01);
        sim.step(dt,dt);
        auto normal=rotate({1,0},r);
        for(int j=0;j<n;++j){
            int edge=index(0,j,r);
            auto& s=*sim.grid;
            assert(s.h[edge]>d+.003 && normal.x*s.qx[edge]+normal.z*s.qy[edge]>.01);
            for(int i=1;i<n;++i) close(s.h[index(i,j,r)],d);
        }
        // Incoming water has no suspended sediment. Exported sediment
        // must follow the water during the opposite phase.
        const double mass=.01*n*n;
        close(std::accumulate(sim.sediment.begin(),sim.sediment.end(),0.),mass);
        sim.setInitialState(0,level,.2);
        std::fill(sim.sediment.begin(),sim.sediment.end(),.01);
        force(sim,{1,0},-halfPi+k*x0-std::sqrt(g*k)*dt,r);
        sim.step(dt,dt);
        const double loss=(sim.initialVolume-sim.volume())/(dx*dx);
        assert(loss>.05);
        close(std::accumulate(sim.sediment.begin(),sim.sediment.end(),0.),mass-.01*loss/d);
        assert(sim.stabilityClamps==0);
    }
}
double rotatedWave(){
    CoastalSim ref;
    const Pair heading{.6,.8};
    auto run=[&](CoastalSim& sim,int r){
        setup(sim,std::vector<double>(n*n,-d));
        force(sim,heading,1.37,r);
        for(int i=1;i<=44;++i) sim.step(dt,i*dt);
        assert(sim.maxSpeed()>.02 && sim.stabilityClamps==0);
    };
    run(ref,0);
    double error=0;
    for(int r=1;r<4;++r){
        CoastalSim sim;
        run(sim,r);
        for(int j=0;j<n;++j) for(int i=0;i<n;++i){
            int a=index(i,j,0),b=index(i,j,r);
            auto q=rotate({ref.grid->qx[a],ref.grid->qy[a]},r);
            error=std::max({error,std::abs(ref.grid->h[a]-sim.grid->h[b]),
                            std::abs(q.x-sim.grid->qx[b]),std::abs(q.z-sim.grid->qy[b])});
        }
    }
    assert(error<1e-10);
    return error;
}

void dryAndStill(){
    CoastalSim sim;
    std::vector<double> bed(n*n);
    for(int j=0;j<n;++j) for(int i=0;i<n;++i)
        bed[j*n+i]=.025*(i*i-j*13);
    setup(sim,bed);
    force(sim,{.6,.8},0,0);
    sim.waves.comp[0].flags=4; // shading bands do not move water
    for(int i=1;i<=25;++i) sim.step(dt,i*dt);
    close(sim.volume(),sim.initialVolume);
    close(sim.maxSpeed(),0);
    // A raised island with trapped water must have no connection to the sea.
    setup(sim,std::vector<double>(n*n,2));
    force(sim,{.6,.8},.6,0);
    for(int i=1;i<=8;++i) sim.step(dt,i*dt);
    close(sim.volume(),0);
    std::fill(sim.grid->h.begin(),sim.grid->h.end(),.35);
    std::fill(sim.grid->qx.begin(),sim.grid->qx.end(),.1);
    const double trapped=sim.volume();
    for(int i=1;i<=12;++i) sim.step(dt,i*dt);
    close(sim.volume(),trapped);
    assert(sim.stabilityClamps==0);
}
double radiate(){
    CoastalSim sim;
    setup(sim,std::vector<double>(n*n,-d));
    for(int j=0;j<n;++j) for(int i=0;i<n;++i){
        double r2=(i-8.5)*(i-8.5)+(j-8.5)*(j-8.5);
        sim.grid->h[n*j+i]+=.05*std::exp(-r2/8);
    }
    auto energy=[&]{
        const auto& s=*sim.grid;
        double e=0;
        for(int a=0;a<n*n;++a)
            e+=g*(s.h[a]-d)*(s.h[a]-d)+(s.qx[a]*s.qx[a]+s.qy[a]*s.qy[a])/s.h[a];
        return e;
    };
    const double initial=energy();
    for(int i=1;i<=130;++i) sim.step(dt,i*dt);
    const double retained=energy()/initial;
    assert(retained<.02 && sim.stabilityClamps==0);
    return retained;
}
void riverPriority(){
    CoastalSim sim;
    setup(sim,std::vector<double>(n*n,-d));
    sim.params.river={x0+n*dx/2,.71,.4,0,-.63};
    sim.step(dt,dt);
    close(sim.volume()-sim.initialVolume,dt*4./3.*.71*.4);
}

void supercriticalExit(){
    // All characteristics point outwards at the right edge. A component
    // directed against the current cannot affect that face in one step.
    CoastalSim sim;
    setup(sim,std::vector<double>(n*n,-d));
    force(sim,{-1,0},.29,0);
    const double current=1.15*std::sqrt(g*d);
    std::fill(sim.grid->qx.begin(),sim.grid->qx.end(),d*current);
    sim.step(dt,dt);
    for(int j=1;j<n-1;++j) close(sim.grid->h[j*n+n-1],d);
    assert(sim.stabilityClamps==0);
}

void tidalFlat(){
    // Rising water opens previously dry faces. The falling tide closes
    // them again while a crossing wave field and bed exchange remain active.
    CoastalSim sim;
    std::vector<double> bed(n*n);
    for(int j=0;j<n;++j) for(int i=0;i<n;++i)
        bed[j*n+i]=.075*std::cos(.42*i)+.05*std::sin(.31*j)-.04;
    setup(sim,bed);
    sim.params.canonical=1;
    sim.params.foamPopulation=true;
    sim.params.foamGen=.25;
    sim.params.friction=.025;
    force(sim,{.6,.8},.67,0);
    sim.waves.comp[1]={.11,.21,-.8,-.6,std::sqrt(g*.21),2.4,1};
    sim.waves.count=2;
    const double initial=sim.volume();
    for(int i=1;i<=240;++i){
        sim.seaLevel=.16*std::sin(2*halfPi*i/120);
        sim.step(dt,i*dt);
        if(i==60) assert(sim.volume()>initial*1.25);
        assert(sim.maxDepth()<1 && sim.maxSpeed()<6);
    }
    assert(sim.stabilityClamps==0);
}
}

int main(){
    singleEdge();
    dryAndStill();
    riverPriority();
    supercriticalExit();
    tidalFlat();
    const double error=rotatedWave(), retained=radiate();
    std::printf("PASS four ocean edges, sediment, walls and river, rotation error %.3g, "
                "pulse energy remaining %.5f%%\n",error,100*retained);
}
