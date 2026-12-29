#pragma once
#include "physics/engine/water_impulse.h"
#include "sim/coast_contract.h"
#include <span>
#include <vector>

namespace tl {

// The first 40 KiB hold one offset per 8x8 workgroup. Contiguous float2
// values follow only for blocks touched by impulses. Each applied step
// uploads one prefix, regardless of the number of contributing bodies.
struct ImpulseTiles {
    static constexpr size_t capacity=COAST_SIGNAL_TILES + 4*SWASH_NX*SWASH_NZ;
    static_assert(capacity<(1U<<24)); // integer offsets represented exactly in float
    std::vector<float> words;
    std::vector<double> sums;
    bool air=false; // a second float2 plane per active group only on venting steps

    bool build(std::span<const phys::WaterImpulse> impulses) {
        air=std::any_of(impulses.begin(),impulses.end(),[](const auto& r){return r.gasM3>0;});
        words.assign(COAST_SIGNAL_TILES,0);
        sums.clear();
        for(const auto& r:impulses)
            phys::scatterImpulse(r,SWASH_X0,SWASH_Z0,SWASH_CELL,SWASH_NX,SWASH_NZ,
                [&](int i,int j,double dx,double dz,double gas,double bubbles){
                    const size_t tile=(j/8)*(SWASH_NX/8)+i/8;
                    size_t base=size_t(words[tile]);
                    if(!base){
                        base=COAST_SIGNAL_TILES+sums.size();
                        words[tile]=float(base);
                        sums.resize(sums.size()+(air?256:128));
                    }
                    const size_t offset=base-COAST_SIGNAL_TILES+2*((j%8)*8+i%8);
                    sums[offset]+=dx;
                    sums[offset+1]+=dz;
                    if(air){
                        sums[offset+128]+=gas;
                        sums[offset+129]+=bubbles;
                    }
                });
        // Round once per cell, even for a dense spray of coincident impacts.
        words.insert(words.end(),sums.begin(),sums.end());
        return !sums.empty();
    }
};

} // namespace tl
