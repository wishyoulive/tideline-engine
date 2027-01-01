#include "physics/engine/cloud_light.h"
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
using namespace tl;
using S=phys::CloudLight;

// Reference for the local matrix inverse. Resolve every discrete collision
// explicitly until even a thick single-cell path has converged. A slant
// beam and unequal sides exercise all mixed and diagonal angular terms.
static void individualBounces(){
    struct Path { double x,y,z,probability,length; };
    constexpr S::Grid grid{1,1,1,520,224,906};
    constexpr double dx=grid.dx,dy=grid.dy,dz=grid.dz;
    const double diagonal=1./std::sqrt(3.);
    const double slant=1./(diagonal*(1./dx+1./dy+1./dz));
    std::array<Path,14> rays{{
        {1,0,0,1./15,dx},{-1,0,0,1./15,dx},
        {0,1,0,1./15,dy},{0,-1,0,1./15,dy},
        {0,0,1,1./15,dz},{0,0,-1,1./15,dz}}};
    for(int i=0;i<8;++i)
        rays[i+6]={(i&1?1:-1)*diagonal,(i&2?1:-1)*diagonal,(i&4?1:-1)*diagonal,3./40,slant};
    const Path beam{-.36,-.48,-.80,1,1./(.36/dx+.48/dy+.8/dz)};
    for(float coefficient:{.00003f,.004f,.16f}){
        const double beta=coefficient*(1.-.999*.85*.85);
        const double omega=.999*(1.-.85*.85)/(1.-.999*.85*.85);
        const double g=.85/1.85;
        double escaped=0,energy=0,fx=0,fy=0,fz=0;
        std::array<double,14> pending{};
        auto scatter=[&](Path incoming,double power){
            for(size_t i=0;i<rays.size();++i){
                Path n=rays[i];
                double c=n.x*incoming.x+n.y*incoming.y+n.z*incoming.z;
                pending[i]+=n.probability*power*omega*(1+3*g*c+2.5*g*g*(3*c*c-1));
            }
        };
        scatter(beam,dx*dy*dz/beam.length*(-std::expm1(-beam.length*beta)));
        for(int step=0;step<2048;++step){
            auto source=pending;
            pending={};
            double left=0;
            for(size_t i=0;i<rays.size();++i){
                auto n=rays[i];
                double tau=beta*n.length;
                double leak=source[i]*(-std::expm1(-tau))/tau;
                escaped+=leak;
                const double inside=source[i]-leak;
                double mean=inside/(dx*dy*dz*beta);
                energy+=mean;
                fx+=n.x*mean; fy+=n.y*mean; fz+=n.z*mean;
                left+=inside;
                scatter(n,inside);
            }
            if(left<1.e-11) break;
        }
        std::array<F4,1> cell{{{coefficient,0,0,0}}},out{};
        auto solved=S::solve(grid,cell,{.36,.48,.80},out,1,0);
        assert(solved.valid && solved.sweeps==1 && !solved.remaining);
        assert(std::abs(solved.diffuseEscape-escaped)/solved.incident<1.e-11);
        assert(std::abs(out[0].w-energy)<1.e-6);
        assert(std::abs(out[0].x-fx)+std::abs(out[0].y-fy)+std::abs(out[0].z-fz)<1.e-6);
    }
}

static void audit(S::Budget stats,std::span<const F4> field){
    assert(stats.valid);
    double total=stats.incident;
    assert(total>=0 && stats.absorbed>=0 && stats.directEscape>=0 && stats.diffuseEscape>=0);
    assert(std::abs(stats.imbalance())<1.e-11*std::max(1.,total));
    for(const auto& m:field){
        const auto flux=std::hypot(m.x,m.y,m.z);
        assert(std::isfinite(m.w) && m.w>=0 && flux<=m.w*(1+1e-6));
    }
}

int main(){
    individualBounces();
    constexpr S::Grid grid{8,8,8,1000,375,1000};
    constexpr int cells=8*8*8;
    std::array<F4,cells> water{},first{},refined{},again{};
    std::array<float,cells> direct;
    auto clear=S::solve(grid,water,{.45,.64,.711},first,12,.0005,.85,direct);
    audit(clear,first);
    assert(clear.incident>0 && clear.directEscape>0 && !clear.diffuseEscape && !clear.sweeps);
    for(auto m:first) assert(!m.w);
    for(float t:direct) assert(t==1.f);
    assert(!S::solve(grid,water,{0,1,0},first,12,.0005,.85,std::span(direct).first(cells-1)).valid);
    assert(S::solve(grid,water,{0,-1,0},first,12,.0005,.85,direct).valid);
    for(float t:direct) assert(t==0.f);
    // A vertical beam is a chain of exact homogeneous slabs. Delta
    // decomposition removes forward events from transport extinction.
    for(auto& c:water) c={.001f,0,0,0};
    auto beam=S::solve(grid,water,{0,3,0},first,0,.0005,.85,direct);
    audit(beam,first);
    double beta=water[0].x*(1.-.999*.85*.85);
    for(int i=0;i<cells;++i){
        double tau=beta*grid.dy;
        double mean=std::exp(-(7-i/64)*tau)*(-std::expm1(-tau))/tau;
        assert(std::abs(direct[i]-mean)<1.e-7);
    }
    assert(std::abs(beam.directEscape/beam.incident-std::exp(-beta*3000))<1.e-13);
    assert(!beam.sweeps && beam.absorbed>0 && beam.remaining>0);
    const auto largeDrops=S::solve(grid,water,{0,1,0},again,0,0,.88);
    const auto smallDrops=S::solve(grid,water,{0,1,0},again,0,0,.76);
    assert(smallDrops.directEscape<beam.directEscape && beam.directEscape<largeDrops.directEscape);
    assert(!S::solve(grid,water,{0,1,0},again,0,0,1).valid);
    assert(!S::solve(grid,water,{0,1,0},again,0,0,-.7).valid);
    auto one=S::solve(grid,water,{0,1,0},first,1,0);
    auto many=S::solve(grid,water,{0,1,0},refined,48,1e-10);
    audit(one,first);
    audit(many,refined);
    assert(many.remaining<many.incident*1.e-8 && many.remaining<one.remaining);
    assert(many.absorbed>one.absorbed && many.diffuseEscape>one.diffuseEscape);
    assert(std::abs(many.directEscape-one.directEscape)<1.e-7);
    for(int i=0;i<cells;++i){
        assert(refined[i].w>first[i].w && first[i].w>0);
        assert(std::abs(refined[i].w-refined[i^7].w)<1.e-6);
        assert(std::abs(refined[i].x+refined[i^7].x)<1.e-6);
        assert(std::abs(refined[i].w-refined[i^(7*8)].w)<1.e-6);
        assert(std::abs(refined[i].z+refined[i^(7*8)].z)<1.e-6);
    }
    assert(first[7*64+27].y<0);
    std::printf("Slab direct %.7f, diffuse %.7f, absorbed %.7f after %u sweeps\n",
        many.directEscape/many.incident,many.diffuseEscape/many.incident,many.absorbed/many.incident,many.sweeps);
    // A single icy cell should put light into the clear column next door.
    water={};
    water[292].y=.019f;
    auto ice=S::solve(grid,water,{0,1,0},refined,12,0);
    audit(ice,refined);
    assert(refined[293].w>0 && refined[293].x>0 && refined[291].x<0);
    assert(refined[292-64].w>refined[292+64].w);
    assert(refined[292-64].w>refined[293].w);
    const auto iceAgain=S::solve(grid,water,{0,1,0},again,12,0,.78);
    assert(iceAgain.absorbed==ice.absorbed && !std::memcmp(again.data(),refined.data(),sizeof(refined)));
    for(int t=0;t<36;++t){
        RNG rng(12007+t);
        constexpr S::Grid uneven{5,3,7,7.1,2.3,17.4};
        std::array<F4,105> mixed{},q{};
        for(auto& m:mixed){
            float scale=std::pow(10.f,rng.range(-12,4));
            m={scale*rng.f(),scale*rng.f(),scale*rng.f(),0};
        }
        auto stats=S::solve(uneven,mixed,{rng.f()-.5,rng.f(),rng.f()-.5},q,15,0);
        audit(stats,q);
        assert(stats.sweeps==15 && stats.remaining<stats.incident && stats.absorbed>0);
    }
    RNG rng(131);
    for(int i=0;i<cells;++i){
        water[i]=i>=3*64 && rng.f()<.55 ? F4{rng.f()*.023f,rng.f()*.009f,0,1} : F4{};
    }
    auto solar=phys::Vec3{.71,.42,.20};
    auto approx=S::solve(grid,water,solar,refined);
    audit(approx,refined);
    auto start=std::chrono::steady_clock::now();
    for(int i=0;i<60;++i){
        auto b=S::solve(grid,water,solar,again);
        assert(approx.remaining==b.remaining && approx.absorbed==b.absorbed);
        assert(!std::memcmp(again.data(),refined.data(),sizeof(refined)));
    }
    auto elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start);
    auto high=S::solve(grid,water,solar,again,64,.00001);
    audit(high,again);
    assert(high.remaining<approx.remaining);
    std::printf("8³, %u sweeps %.4f ms, residual %.5f at %u, %.5f at %u\n",
        approx.sweeps,elapsed.count()/60,approx.remaining/approx.incident,approx.sweeps,high.remaining/high.incident,high.sweeps);
    auto night=S::solve(grid,water,{1,-.1,.55},again);
    audit(night,again);
    for(auto& m:again) assert(!m.w);
    assert(!S::solve(grid,water,{},again).valid);
    assert(!S::solve(grid,water,solar,again,65).valid);
    assert(!S::solve({8,9,8,1,2,3},water,solar,again).valid);
    assert(!S::solve({0,8,8,1,2,3},water,solar,again).valid);
    assert(!S::solve({8,8,8,1,0,3},water,solar,again).valid);
    water[1].y=std::numeric_limits<float>::infinity();
    assert(!S::solve(grid,water,solar,again).valid);
    std::puts("PASS 3D cloud light budget, phase, symmetry, convergence and restart");
}
