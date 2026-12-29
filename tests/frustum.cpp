#include "render/frustum.h"
#include <cassert>
#include <cstdio>
#include <random>

using namespace tl;

int main(){
    std::mt19937 rng(1729);
    std::uniform_real_distribution<float> u(-1,1);
    unsigned retained=0, rejected=0;
    for(int kind=0;kind<3;++kind) for(int j=0;j<60;++j){
        V3 pos={10*u(rng),5+2*u(rng),8*u(rng)};
        V3 aim=j==0 ? V3{0,-1,0} : normalize(V3{u(rng),u(rng),u(rng)});
        M4 view=lookAt(pos,pos+aim,std::abs(aim.y)>0.99 ? V3{0,0,1} : V3{0,1,0});
        M4 proj=kind==2 ? ortho(-10,10,-12,12,1,40) : perspective(1.1f,1.7f,0.15f,40);
        M4 m=proj*view;
        if(kind==1) m=mirrorProjection(m,0,pos.y,std::tan(0.55f),aim,{0,1,0});
        float rows[4][4]; matRows(m,rows);
        Frustum frustum(rows);
        for(int i=0;i<1000;++i){
            V3 center{24*u(rng),24*u(rng),24*u(rng)};
            V3 e{1+u(rng),1+u(rng),1+u(rng)};
            const bool visible=frustum.box(center,e);
            rejected+=!visible;
            for(int corner=0;corner<8;corner++){
                V3 p=center+V3{(corner&1)?e.x:-e.x,(corner&2)?e.y:-e.y,(corner&4)?e.z:-e.z};
                V4 clip=mul4(m,{p.x,p.y,p.z,1});
                if(std::abs(clip.x)>clip.w || std::abs(clip.y)>clip.w || clip.z<0 || clip.z>clip.w) continue;
                ++retained;
                assert(visible && frustum.sphere(center,std::sqrt(dot(e,e))));
            }
        }
    }
    for(float tide:{-3.f,0.f,1.5f,7.2f}) for(float height:{0.03f,0.2f,0.6f,1.2f,5.f,120.f}){
        V3 eye{0,tide+height,0};
        V3 fwd{0,0,-1}, up{0,1,0};
        auto clip=perspective(1.3f,1.7f,0.15f,30000)*lookAt(eye,eye+fwd,up);
        auto m=mirrorProjection(clip,tide,eye.y,std::tan(0.65f),fwd,up);
        for(float slope:{0.02f,0.10f,0.55f}){
            float previous=-1e9f;
            for(float scale:{0.8f,1.02f,1.20f,2.f,3.f,10.f,15.f}){
                float d=scale*height/slope;
                V4 p=mul4(m,{0,tide-height+slope*d,-d,1});
                float z=p.z/p.w;
                assert((z<0)==(scale<1) && z<1 && z>previous);
                previous=z;
            }
        }
    }
    std::printf("Kept %u visible corners, rejected %u boxes in main, mirror and shadow views\n",retained,rejected);
    assert(retained>100000 && rejected>80000);
}
