// Full production dimensions, host memory only. See docs/COAST_REMAP.md.
#include "sim/coast_remap.h"
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <random>
#include <vector>

using namespace tl;
using Sim = phys::CoastalSim;

namespace {
constexpr int nc=COAST_CPU_NX*COAST_CPU_NZ, nf=SWASH_NX*SWASH_NZ;
constexpr double ac=double(COAST_CPU_CELL)*COAST_CPU_CELL, af=swashCellArea();
constexpr double coarseToFine=9*ac/(64*af);

void require(bool condition, const char* name) {
    if (!condition) {
        std::fprintf(stderr,"FAIL %s\n",name);
        std::exit(1);
    }
}

struct Planes {
    std::array<std::vector<float>,5> data;
    std::array<const float*,5> src;
    std::array<float*,5> dst;
    std::vector<float> terrain;
    Planes() : terrain(nf,-1) {
        for (int i=0; i<5; ++i) {
            data[i].resize(nf*4);
            dst[i]=data[i].data();
            src[i]=dst[i];
        }
    }
    void clear() {
        for (auto& plane:data) std::fill(plane.begin(),plane.end(),0);
        std::fill(terrain.begin(),terrain.end(),-1);
    }
    float& depth(int i, int j) { return dst[0][4*(j*SWASH_NX+i)]; }
};

void reset(Sim& sim) {
    std::fill(sim.baseElev.begin(),sim.baseElev.end(),-1);
    sim.setInitialState(1,0,0.2);
    sim.params.canonical=1;
}

void checkOverlap(Sim& sim, Planes& p) {
    auto& g=*sim.grid;
    const int peak=COAST_CPU_NX+1;
    g.h[peak]=9;
    g.qx[peak]=-18;
    g.qy[peak]=4.5;
    g.Nb[peak]=3.25e11;
    require(raiseCoast(sim,p.dst),"coarse pulse");
    for (int j=0; j<8; ++j) for (int i=0; i<8; ++i) {
        constexpr double length[]{0,0,1,3,3,1,0,0};
        require(std::abs(p.depth(i,j)-coarseToFine*length[i]*length[j])<6e-7,
                "analytic pulse on 8 by 8");
    }
    require(p.dst[2][4*(3*SWASH_NX+3)+3]>3e11f,"large bubble counts survive");
    p.clear();
    // A fine pixel straddles the coarse corner. Its four overlaps have
    // area ratios 4:2:2:1. No other cell may receive any of its mass.
    p.depth(2,2)=1;
    require(lowerCoast(sim,p.src),"fine pulse");
    constexpr int ratio[]{4,2,0,2,1,0,0,0,0};
    for (int j=0; j<3; ++j) for (int i=0; i<3; ++i)
        require(std::abs(g.h[j*COAST_CPU_NX+i]*ac/af-ratio[j*3+i]/9.0)<1e-14,
                "analytic pulse on 3 by 3");
    require(std::abs(sim.volume()-af)<1e-14,"cell area correction");

    p.clear();
    p.depth(0,0)=1;
    p.depth(1,0)=3;
    p.dst[1][3]=1; p.dst[1][7]=3;
    p.dst[2][0]=0.003f; p.dst[2][5]=0.001f;
    p.dst[3][3]=10; p.dst[3][7]=50;
    p.dst[3][0]=-1; p.dst[3][4]=3;
    std::fill(p.data[4].begin(),p.data[4].end(),0.75f);
    require(lowerCoast(sim,p.src),"mixed carrier weights");
    require(std::abs(sim.tke[0]-2.5)<1e-12,"depth-weighted turbulence");
    require(std::abs(g.foamAge[0]-20)<1e-6 && std::abs(sim.foamDx[0])<1e-6,
            "surface gas weights age and displacement");
    require(std::abs(sim.wetness[0]-0.75)<1e-12,"canonical wetness");
    sim.params.canonical=0;
    require(lowerCoast(sim,p.src) && sim.wetness[0]==0,"legacy wetness");
}

void checkRocks(Sim& sim, Planes& p) {
    reset(sim);
    p.clear();
    auto& g=*sim.grid;
    for (int j=0; j<3; ++j) for (int i=0; i<3; ++i) {
        int k=j*COAST_CPU_NX+i;
        g.h[k]=1;
        g.qx[k]=0.625;
        g.qy[k]=-0.125;
        sim.sediment[k]=0.25;
    }
    p.terrain[0]=4;
    require(raiseCoast(sim,p.dst,p.terrain.data()),"resolve fine obstacle");
    require(p.depth(0,0)==0 && p.dst[0][1]==0 && p.dst[0][2]==0,"no water on high rock");
    double transferred=0;
    for (int j=0; j<8; ++j) for (int i=0; i<8; ++i) {
        const int k=j*SWASH_NX+i;
        const double h=p.depth(i,j);
        transferred+=h*af;
        if (k) require(std::abs(h-64*coarseToFine/63)<1e-7,"balanced fine surface");
        require(std::abs(p.dst[0][4*k+1]-h*0.625)<1e-7 &&
                std::abs(p.dst[1][4*k+1]-h*0.25)<1e-7,"water carries momentum and sediment");
    }
    require(std::abs(transferred-9*ac)<3e-7 && p.depth(8,0)==0,"no cross-block leakage");
    sim.baseElev[0]=3;
    sim.material[0].obstacle=true;
    require(lowerCoast(sim,p.src,p.terrain.data()),"resolve coarse obstacle");
    require(g.h[0]==0 && g.qx[0]==0 && g.qy[0]==0,"dry coarse rock top");
    for (int j=0; j<3; ++j) for (int i=0; i<3; ++i)
        if (i || j) require(std::abs(g.h[j*COAST_CPU_NX+i]-1.125)<2e-7,"balanced coarse surface");

    reset(sim);
    p.clear();
    // Preserve a dry divide even when only one side contains a raised rock.
    g.h[0]=1; g.h[2]=0.25; p.terrain[0]=4;
    require(raiseCoast(sim,p.dst,p.terrain.data()),"separate pools");
    double right=0;
    for (int j=0; j<8; ++j) for (int i=0; i<8; ++i) {
        if (i>=5) right+=af*p.depth(i,j);
        if (i==3 || i==4) require(p.depth(i,j)==0,"dry divide");
    }
    require(std::abs(right-ac*0.25)<1e-8,"no transfer between disconnected wet patches");
}

// Independent integrals, including carriers and first moments. Scale
// signed residuals by the integral of absolute values to handle cancellation.
struct Budget {
    static constexpr int fields=15;
    std::array<double,fields> total{}, magnitude{};
    void add(double area, const std::array<double,fields>& v) {
        for (int i=0; i<fields; ++i) {
            total[i]+=v[i]*area;
            magnitude[i]+=std::abs(v[i])*area;
        }
    }
    double difference(const Budget& other) const {
        double worst=0;
        for (int f=0; f<fields; ++f) {
            const double error=std::abs(total[f]-other.total[f])/std::max(1e-12,magnitude[f]);
            require(std::isfinite(error),"finite state");
            worst=std::max(worst,error);
        }
        return worst;
    }
};

Budget cpuBlock(const Sim& s, int x, int z) {
    const auto& g=*s.grid;
    Budget b;
    for (int j=0; j<3; ++j) for (int i=0; i<3; ++i) {
        const int k=(3*z+j)*COAST_CPU_NX+3*x+i;
        const double m=g.Ft[k]+g.Fr[k];
        b.add(ac,{g.h[k],g.qx[k],g.qy[k],s.sediment[k],s.stranded[k],g.bed[k]-s.baseElev[k],
            g.h[k]*s.tke[k],g.Ft[k],g.Fr[k],g.Gb[k],g.Nb[k],g.Ns[k],
            m*g.foamAge[k],m*s.foamDx[k],m*s.foamDz[k]});
        require(g.h[k]>=0 && g.Ft[k]>=0 && g.Fr[k]>=0 && g.Gb[k]>=0 &&
                g.foamAge[k]>=0 && g.foamAge[k]<=601 && s.wetness[k]>=0 && s.wetness[k]<=1 &&
                s.compaction[k]>=0 && s.compaction[k]<=1 && s.armour[k]>=0 && s.armour[k]<=1 &&
                s.tke[k]>=0 && s.tke[k]<=4.001,"bounded CPU scalars");
    }
    return b;
}

Budget gpuBlock(const Planes& p, int x, int z) {
    Budget b;
    for (int j=0; j<8; ++j) for (int i=0; i<8; ++i) {
        const int k=4*((8*z+j)*SWASH_NX+8*x+i);
        const auto *st=p.src[0]+k, *bd=p.src[1]+k, *fm=p.src[2]+k, *fa=p.src[3]+k, *sh=p.src[4]+k;
        const double m=double(fm[0])+fm[1];
        b.add(af,{st[0],st[1],st[2],bd[1],bd[2],sh[1],double(st[0])*bd[3],
            fm[0],fm[1],fm[2],fm[3],fa[2],m*fa[3],m*fa[0],m*fa[1]});
        require(st[0]>=0 && fm[0]>=0 && fm[1]>=0 && fm[2]>=0 && fa[3]>=0 && fa[3]<=601 &&
                bd[0]==sh[0] && bd[0]>=0 && bd[0]<=1 && sh[2]>=0 && sh[2]<=1 &&
                sh[3]>=0 && sh[3]<=1 && bd[3]>=0 && bd[3]<=4.001,"bounded GPU scalars");
    }
    return b;
}

void checkBudgets(Sim& sim, Planes& p) {
    reset(sim);
    p.clear();
    std::mt19937 generator(389785);
    auto u=[&](){ return double(generator())/generator.max(); };
    auto& g=*sim.grid;
    for (int k=0; k<nc; ++k) {
        const int row=k/COAST_CPU_NX;
        sim.baseElev[k]=0.02*row-3+(u()<0.04 ? 3 : 0);
        g.bed[k]=sim.baseElev[k]+0.055*(2*u()-1);
        g.h[k]=u()<0.1 ? 0 : std::max(0.,0.5*u()-g.bed[k]);
        g.qx[k]=g.h[k]*(6*u()-3);
        g.qy[k]=g.h[k]*(4*u()-2);
        g.Ft[k]=0.0008*u(); g.Fr[k]=0.00003*u(); g.Gb[k]=0.00004*u();
        g.Nb[k]=1.6e8*u(); g.Ns[k]=2e9*u(); g.foamAge[k]=600*u();
        g.foam[k]=u(); sim.sediment[k]=0.45*u(); sim.stranded[k]=0.05*u();
        sim.tke[k]=4*u(); sim.foamDx[k]=60*u()-30; sim.foamDz[k]=60*u()-30;
        sim.wetness[k]=u(); sim.compaction[k]=u(); sim.armour[k]=u();
    }
    for (int k=0; k<nf; ++k)
        p.terrain[k]=float((k/SWASH_NX)*0.0075-3+(u()<0.05 ? 3.5 : 0));
    require(sim.restoreClock(456.75),"test clock");
    const auto begin=std::clock();
    require(raiseCoast(sim,p.dst,p.terrain.data()),"random coast to image");
    const auto mid=std::clock();
    double up=0, down=0;
    for (int z=0; z<SWASH_NZ/8; ++z) for (int x=0; x<SWASH_NX/8; ++x)
        up=std::max(up,cpuBlock(sim,x,z).difference(gpuBlock(p,x,z)));
    const auto before=std::clock();
    require(lowerCoast(sim,p.src,p.terrain.data()),"random coast to CPU");
    const auto end=std::clock();
    for (int z=0; z<SWASH_NZ/8; ++z) for (int x=0; x<SWASH_NX/8; ++x)
        down=std::max(down,gpuBlock(p,x,z).difference(cpuBlock(sim,x,z)));
    std::printf("Worst local budget errors, raise %.3g, lower %.3g. CPU %.1f / %.1f ms\n",up,down,
                1000.*(mid-begin)/CLOCKS_PER_SEC,1000.*(end-before)/CLOCKS_PER_SEC);
    require(up<2e-7 && down<2e-11,"all 15 budgets in every 2 m block");
    require(g.simTime==456.75 && sim.material[0].obstacle,"non-plane state untouched");
    sim.step(0.001,456.751);
    require(!sim.stabilityClamps && std::isfinite(sim.volume()),"stable resumed CPU step");
}

void checkInvalid(Sim& s, Planes& p) {
    reset(s);
    p.clear();
    auto& g=*s.grid;
    g.h[0]=7;
    auto null=p.src;
    null[2]=nullptr;
    require(!lowerCoast(s,null),"missing pointer");
    auto repeated=p.dst;
    repeated[3]=repeated[2];
    require(!raiseCoast(s,repeated),"overlapping output planes");
    p.data[3].back()=std::numeric_limits<float>::quiet_NaN();
    require(!lowerCoast(s,p.src) && g.h[0]==7,"late NaN rejects whole input");
    p.data[3].back()=0;
    p.data[1][nf*4-4]=2;
    require(!lowerCoast(s,p.src) && g.h[0]==7,"check both wetness planes");
    p.data[1][nf*4-4]=0;
    p.data[0][nf*4-2]=2;
    require(!lowerCoast(s,p.src) && g.h[0]==7,"dry momentum");
    p.data[0][nf*4-2]=0;
    g.Ns.back()=-1;
    require(!raiseCoast(s,p.dst) && p.depth(0,0)==0,"invalid count rejects whole output");
    // A late conversion which would round a finite count above the GPU
    // archive's ceiling must fail before changing the first destination pixel.
    g.Ns.back()=(1e20-1e11)/coarseToFine;
    require(!raiseCoast(s,p.dst) && p.depth(0,0)==0,"late float representability");
    g.Ns.back()=0;
    p.terrain.back()=std::numeric_limits<float>::infinity();
    require(!raiseCoast(s,p.dst,p.terrain.data()) && p.depth(0,0)==0,"invalid terrain");
    s.foamDx.pop_back();
    require(!raiseCoast(s,p.dst) && !lowerCoast(s,p.src),"wrong backing array size");
}

} // namespace

int main() {
    Sim sim;
    require(sim.init(COAST_CPU_NX,COAST_CPU_NZ,SWASH_X0,SWASH_Z0,COAST_CPU_CELL,9.81,
                     std::vector<double>(nc,-1),std::vector<phys::CoastalMaterial>(nc),0),"initialise coast");
    Planes p;
    checkOverlap(sim,p);
    checkRocks(sim,p);
    checkBudgets(sim,p);
    checkInvalid(sim,p);
    std::puts("PASS conservative coast remap, wet and dry balance, labels, restart and validation");
}
