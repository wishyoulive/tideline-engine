#pragma once
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tl::canopy {

// Keep a single coherent GPU copy of the last botanical snapshot. Between
// growth ticks only loose bodies change. A harvest or a cut can also refresh
// the snapshot from an input event without changing its node count.
class Upload {
    std::vector<uint32_t> moved;
    uint64_t published=0;
    uint32_t hidden=UINT32_MAX;
    bool partial=false;

    template<class Write>
    bool writeMotion(const phys::fol::FoliageSnapshot& s,Write& write) {
        if(!partial || s.revision!=published) return false;
        // Restore the original mesh even if a carried fruit left the list.
        if(hidden<s.nodes.size()) moved.push_back(hidden);
        // Budget driver flush calls when a storm sheds many distant limbs.
        constexpr size_t maxWrites=32, bridge=4;
        if(moved.size()>1024 || moved.size()*2>s.nodes.size()) return false;
        std::sort(moved.begin(),moved.end());
        size_t runs=0;
        for(size_t i=0;i<moved.size();++i)
            if(!i || moved[i]-moved[i-1]>bridge) ++runs;
        if(runs>maxWrites) return false;
        for(size_t i=0;i<moved.size();){
            size_t begin=moved[i++];
            while(i<moved.size() && moved[i]-moved[i-1]<=bridge) ++i;
            write(s.nodes.data()+begin,moved[i-1]+1-begin,begin);
        }
        return true;
    }

public:
    void updateMotion(phys::fol::FoliageSystem& f) {
        moved.clear();
        partial=published && f.snapshot.revision==published;
        f.updateDetachedTransforms(partial ? &moved : nullptr);
    }

    void invalidate(){ partial=false; published=0; hidden=UINT32_MAX; }

    // Offsets and counts are in records. Each writer consumes its input
    // immediately. The canonical CPU snapshot stays visible to other readers.
    template<class NodeWriter,class PlantWriter>
    void publish(const phys::fol::FoliageSnapshot& s,uint32_t picked,
                 NodeWriter nodes,PlantWriter plants) {
        if(!writeMotion(s,nodes)){
            nodes(s.nodes.data(),s.nodes.size(),0);
            plants(s.plants.data(),s.plants.size());
        }
        if(picked<s.nodes.size()){
            // Inspection detail takes the spare GPU slot. Keep the original
            // node and its optics intact for the next drop or stow.
            auto original=s.nodes[picked];
            original.scale=0;
            nodes(&original,1,picked);
            nodes(&s.nodes[picked],1,s.nodes.size());
        }
        hidden=picked;
        published=s.revision;
        partial=false;
    }
};

} // namespace tl::canopy
