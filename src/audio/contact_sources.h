#pragma once
#include "audio/audio.h"
#include "core/math.h"
#include <algorithm>
#include <array>
#include <span>

namespace tl {

struct ContactSource {
    V3 point;
    ContactMaterial material;
    float workJ, sizeM, wetness;
};

// Game-thread events, local to this chart. The mixer receives a copy
// localized at the listener once per frame, never a pointer to the world.
class ContactSources {
    std::array<ContactSource,8> buffer{};
    size_t count=0;
public:
    void emit(ContactSource source) {
        if(!(source.workJ>0 && source.sizeM>0) || !std::isfinite(source.workJ+source.sizeM+
           source.wetness+source.point.x+source.point.y+source.point.z)) return;
        if(count<buffer.size()){ buffer[count++]=source; return; }
        auto quiet=std::min_element(buffer.begin(),buffer.end(),[](const auto& a,const auto& b){
            return a.workJ<b.workJ;
        });
        if(quiet->workJ<source.workJ) *quiet=source;
    }
    std::span<const ContactSource> pending() const { return {buffer.data(),count}; }
    void clear(){ count=0; }
};

ContactSound localContact(const AcousticScene& scene,const ContactSource& source,
                          V3 listener,V3 right,float airC);

} // namespace tl
