#include "render/shadow_clipmaps.h"
#include "render/frustum.h"
#include <cassert>
#include <cstdio>
#include <random>
using namespace tl;

int main(){
    std::mt19937 gen(422);
    std::uniform_real_distribution<float> coord(-199.5f,199.5f);
    SunClipmaps clips;
    int checks=0;
    float worst=0;
    for(int target=512;target<=32768;target*=2){
        for(int atlas=512;atlas<=std::min(target,8192);atlas*=2){
            for(int i=0;i<80;++i){
                V3 focus{coord(gen),coord(gen)*0.1f,coord(gen)};
                V3 sun=normalize(V3{coord(gen),std::abs(coord(gen)),coord(gen)});
                if(i==0) sun={0,1,0};
                if(i==1) sun={0,0,1};
                clips.project(focus,sun,atlas,target);
                assert(clips.pitch==56.f/target);
                assert(clips.tiles[3].span==224.f);
                assert(clips.update(0,12,true));
                for(int k=0;k<4;++k){
                    const auto& t=clips.tiles[k];
                    assert(t.dirty && Frustum(t.clip).sphere(focus,0));
                    assert(t.scale>0 && t.scale<=1 && t.texel>=clips.pitch);
                    // Projected world origin remains on the same texel grid
                    // when the camera focus crosses a recenter threshold.
                    for(int axis=0;axis<2;++axis){
                        float center=t.clip[axis][3]*atlas/4;
                        assert(std::abs(center-std::round(center))<0.1f);
                    }
                    for(int j=0;j<10;++j){
                        V3 p=focus+V3{coord(gen),coord(gen),coord(gen)}*(t.span/400);
                        auto eval=[&](const auto& tile,int axis){
                            const float* a=tile.clip[axis];
                            return a[0]*p.x+a[1]*p.y+a[2]*p.z+a[3];
                        };
                        for(int axis=0;axis<3;++axis){
                            float v=eval(clips.tiles[0],axis);
                            if(axis<2) v=v*t.scale+(axis?t.offsetY:t.offsetX);
                            float error=std::abs(v-eval(t,axis))*atlas/4;
                            worst=std::max(worst,error);
                            assert(error<0.14);
                            ++checks;
                        }
                    }
                    clips.rendered(k,1.0);
                }
                clips.project(focus,sun,atlas,target);
                assert(!clips.update(1.01,12,false));
                assert(clips.update(1.09,12,false));
                assert(clips.tiles[0].dirty && !clips.tiles[1].dirty && !clips.tiles[3].dirty);
                assert(clips.update(0.9,0,false));
                for(const auto& t:clips.tiles) assert(t.dirty);
            }
        }
    }
    printf("%d clipmap reconstructions, worst error %.6f texels\n",checks,worst);
}
