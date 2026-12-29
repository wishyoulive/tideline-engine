#pragma once
#include "sim/coast_checkpoint.h"
#include "sim/state_block.h"
#include <cstring>

namespace tl {

// Size and physical-range checks happen before the bytes reach Vulkan.
// A payload may have survived its checksum despite containing a bad state.
inline bool unpackPlane(const CoastCheckpoint::Block& block,int plane,
                        std::vector<uint8_t>& raw){
    constexpr size_t n=CoastCheckpoint::planeBytes;
    if(plane<0 || plane>=5 || !unpackState(block,raw,n) || raw.size()!=n) return false;
    for(size_t i=0;i<n;i+=sizeof(F4)){
        F4 p;
        std::memcpy(&p,raw.data()+i,sizeof(p));
        if(!(std::abs(p.x)<1e8f && std::abs(p.y)<1e8f &&
             std::abs(p.z)<1e20f && std::abs(p.w)<1e20f)) return false;
        switch(plane){
            case 0: if(p.x<0 || p.x>1e4f || p.w<0 || p.w>1e4f) return false; break;
            case 1: if(p.x<0 || p.x>1.0001f || p.y<0 || p.z<0 || p.w<0) return false; break;
            case 2: if(p.x<0 || p.y<0 || p.z<0 || p.w<0) return false; break;
            case 3: if(p.z<0 || p.w<0) return false; break;
            case 4: if(p.x<0 || p.x>1.0001f || std::abs(p.y)>1e4f ||
                       p.z<0 || p.z>1.0001f || p.w<0 || p.w>1.0001f) return false; break;
        }
    }
    return true;
}

inline bool unpackParticles(const CoastCheckpoint::Block& block,std::vector<uint8_t>& raw){
    constexpr size_t n=CoastCheckpoint::particleBytes;
    if(!unpackState(block,raw,n) || raw.size()!=n) return false;
    for(size_t i=0;i<n;i+=sizeof(float)){
        float f;
        std::memcpy(&f,raw.data()+i,sizeof(f));
        if(!(std::abs(f)<1e9f)) return false;
    }
    return true;
}
} // namespace tl
