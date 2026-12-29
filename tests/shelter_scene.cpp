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
    for(auto& node:cloth.nodes) node.water=0.24;
    for(int i=0;i<120;++i) cloth.advance(1.0/60,{}, {0,0,-4},0.008);
    assert(session.save(path("wet")));
    cloth=initial;
    for(int i=0;i<60;++i) cloth.advance(1.0/60,{}, {0,0,80},0);
    assert(cloth.ruptures()>0 && session.save(path("torn")));
    printf("Simulated shelter at %.3f %.3f %.3f, %zu torn seams\n",x,y,z,cloth.ruptures());
}
