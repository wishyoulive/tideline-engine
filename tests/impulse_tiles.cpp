#include "sim/impulse_tiles.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>

using namespace tl;

int main() {
    ImpulseTiles batch;
    assert(!batch.build({}));
    std::vector<phys::WaterImpulse> events;
    std::mt19937 rng{1337};
    std::uniform_real_distribution<double> u{-1,1};
    double sumX=0, sumZ=0;
    for(int k=0;k<8192;++k){
        auto& r=events.emplace_back(126*u(rng),8+78*u(rng),3*u(rng),3*u(rng),1+u(rng));
        sumX+=r.jx;
        sumZ+=r.jz;
    }
    // Co-located sources also accumulate within a single workgroup.
    for(int i=0;i<128;i++){
        events.push_back({0,0,0.5,-1,1});
        sumX+=0.5;
        sumZ-=1;
    }
    events.push_back({222,0,1,1,1});
    events.push_back({0,std::numeric_limits<double>::quiet_NaN(),1,1,1});
    assert(batch.build(events));
    assert(batch.words.size()<=batch.capacity);
    double gotX=0, gotZ=0;
    int touched=0;
    for(int j=0;j<SWASH_NZ;++j) for(int i=0;i<SWASH_NX;++i){
        const auto base=size_t(batch.words[(j>>3)*(SWASH_NX>>3)+(i>>3)]);
        if(!base) continue;
        const auto offset=base+2*((j&7)*8+(i&7));
        assert(offset+1<batch.words.size());
        gotX+=batch.words[offset]*1025*swashCellArea();
        gotZ+=batch.words[offset+1]*1025*swashCellArea();
        touched+=batch.words[offset]!=0 || batch.words[offset+1]!=0;
    }
    std::printf("8320 events at %d cells, impulse residual (%.9g, %.9g) N s\n",touched,gotX-sumX,gotZ-sumZ);
    assert(touched>32000 && std::abs(gotX-sumX)<1e-4 && std::abs(gotZ-sumZ)<1e-4);
    events={{0.125,0.125,2,0,0}};
    assert(batch.build(events) && batch.words.size()==COAST_SIGNAL_TILES+128);
    assert(batch.words[COAST_SIGNAL_TILES+1]==0);
    assert(!batch.build({}));
    for(float word:batch.words) assert(word==0);
    events={{-0.05,0.02,0,0,0,1e-5,1700},{0.03,-0.11,0,0,0,1e-6,240}};
    assert(batch.build(events) && batch.air);
    double air=0,count=0;
    for(int tile=0;tile<COAST_SIGNAL_TILES;++tile){
        size_t base=size_t(batch.words[tile]);
        if(!base) continue;
        for(int i=0;i<64;++i){
            size_t ix=base+128+2*i;
            assert(ix+1<batch.words.size());
            air+=batch.words[ix]*swashCellArea();
            count+=batch.words[ix+1]*swashCellArea();
        }
    }
    assert(std::abs(air-1.1e-5)<1e-11 && std::abs(count-1940)<0.001);
}
