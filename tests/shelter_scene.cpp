// Produce a deterministic fixture using exactly the same checkpoint format as
// a player pressing J. No developer-only input or alternate draw path.
#include "world/world.h"
#include "sim/checkpoint.h"
#include <cassert>
#include <cstdio>

int main(int argc,char** argv){
    using namespace tl;
    if(argc!=2) return 1;
    World world;
    world.generate(1337);
    Checkpoint session;
    auto path=[&](const char* name){ return std::string(argv[1])+"/"+name+".sav"; };
    float x=2.5f,z=world.shoreZ(x)+7;
    float y=world.heightAt(x,z);
    session.eye={x+2.45f,y+3.7f,z+3.1f};
    session.yaw=-38;
    session.pitch=-27;
    assert(session.save(path("empty")));
    assert(session.work.build(x,y,z,true,true));
    auto& cloth=session.work.camps[0].membrane;
    for(int i=0;i<60;++i) cloth.advance(1.0/60,{}, {0,0,3.5},0);
    assert(session.save(path("dry")));
    auto initial=cloth;
    auto& camp=session.work.camps[0];
    const auto built=camp;
    phys::CampFrame::Loads load;
    load.snowKgM2s=0.008;
    load.airTempC=-5;
    load.base={x,y,z};
    load.bedY.fill(y);
    // Accumulate five minutes of still snowfall on the support clock.
    const auto rest=camp.mount();
    for(int i=0;i<1200;++i) assert(camp.frame.advance(0.25,load).accepted);
    camp.membrane.follow(rest,camp.mount());
    assert(!camp.frame.failed() && camp.frame.snowKg()>8 && session.save(path("snow")));
    camp=built;
    phys::SceneQuery pit;
    double height=y;
    pit.user=&height;
    pit.surface=[](void* user,double x,double){
        phys::Surface sand;
        sand.bed=*static_cast<double*>(user)-(x<2.5?0.4:0.);
        return sand;
    };
    load.snowKgM2s=0;
    for(int i=0;i<240;++i) camp.advanceRoof(1./60,pit,load);
    assert(camp.frame.settled() && session.save(path("folded")));
    camp=built;
    for(auto& node:cloth.nodes) node.water=0.24;
    for(int i=0;i<120;++i) cloth.advance(1.0/60,{}, {0,0,-4},0.008);
    assert(session.save(path("wet")));
    cloth=initial;
    for(int i=0;i<60;++i) cloth.advance(1.0/60,{}, {0,0,80},0);
    assert(cloth.ruptures()>0 && session.save(path("torn")));
    printf("Simulated shelter at %.3f %.3f %.3f, %zu torn seams\n",x,y,z,cloth.ruptures());
}
