#include "core/detail.h"
#include "render/grid_lod.h"
#include "sim/wave_timestep.h"
#include <cassert>
#include <cstdio>
#include <limits>
#include <map>

using namespace tl;

static void mesh(int side,int step){
    std::vector<uint32_t> idx;
    int pitch=side+1;
    gridLevel(idx,pitch,0,0,side,side,step);
    int twiceArea=0;
    std::map<std::pair<int,int>,int> edges;
    for(size_t k=0;k<idx.size();k+=3){
        int a=idx[k],b=idx[k+1],c=idx[k+2];
        for(auto v:{a,b,c}) assert(v>=0 && v<pitch*pitch);
        int area=(b%pitch-a%pitch)*(c/pitch-a/pitch)-(c%pitch-a%pitch)*(b/pitch-a/pitch);
        assert(area>0);
        twiceArea+=area;
        for(auto edge:{std::minmax(a,b),std::minmax(b,c),std::minmax(a,c)}) ++edges[edge];
    }
    assert(twiceArea==2*side*side);
    int exterior=0;
    for(auto [e,n]:edges){
        auto [a,b]=e;
        bool outer = (a/pitch==0 && b/pitch==0) || (a/pitch==side && b/pitch==side)
                  || (a%pitch==0 && b%pitch==0) || (a%pitch==side && b%pitch==side);
        assert(n==(outer?1:2));
        if(outer){
            assert(b-a==1 || b-a==pitch);
            ++exterior;
        }
    }
    assert(exterior==4*side);
    std::vector<float> xz,y;
    for(int j=0;j<pitch;++j) for(int i=0;i<pitch;++i){
        xz.push_back((i*i+i)*0.05f);
        xz.push_back((j*j+3*j)*0.02f);
        y.push_back(xz[xz.size()-2]*0.6f-xz.back()*0.2f);
    }
    assert(gridError(idx,0,xz,y,pitch)<0.0001f);
    if(side==32 && step>1){
        y[9*pitch+9]+=1.5f;
        assert(std::abs(gridError(idx,0,xz,y,pitch)-1.5f)<1e-4);
        assert(idx.size() < size_t(side*side*3));
    }
}

int main(){
    for(int side:{1,2,3,7,8,16,29,32}) for(int step:{1,2,4}) mesh(side,step);
    detail::View view;
    view.project({},{0,0,-1},1920,1080,60);
    auto level=[&](float distance,int prev=0){
        return view.sample({0,0,-distance},0).meshLevel(0.05f,0.2f,prev);
    };
    assert(level(1000)==0);
    view.enabled=true;
    assert(level(5)==0 && level(100)==1 && level(300)==2);
    assert(level(50,0)==0 && level(50,1)==1 && level(40,1)==0);
    assert(view.sample({0,0,-100},95).protectedArea);
    assert(view.sample({0,0,-500},5,true).stride(0)==1);
    assert(view.sample({0,0,50},1).stride(0.10f)==4);
    assert(view.sample({0,0,-20},1).stride(0.1f)==1);
    assert(view.sample({0,0,-500},0).stride(0.005f)==4);
    view.project({},{0,0,-1},7680,4320,60);
    assert(level(100)==0);
    for(unsigned id=0; id<65; ++id){
        detail::Clock c;
        double advanced=0;
        for(int tick=1; tick<=1000;++tick){
            int stride=(tick%193<143) ? 8 : 2;
            if(tick==1000) stride=1;
            advanced+=c.advance(0.05,stride,tick,id);
            assert(std::abs(advanced+c.pending-0.05*tick)<1e-10);
            assert(c.pending<stride*0.05);
        }
        assert(c.pending==0);
    }
    // Smooth sand remains transport-limited. Strong Manning friction needs
    // the same physical step at either frame rate and stays within budget.
    assert(WaveTimestep::dragSteps(1.f/30,9.81f,0.025f,1e-4f,9)==1);
    assert(WaveTimestep::dragSteps(1.f/30,9.81f,0.2f,1e-4f,9)==6);
    assert(WaveTimestep::dragSteps(1.f/60,9.81f,0.2f,1e-4f,5)==3);
    assert(WaveTimestep::dragSteps(1.f/30,9.81f,0.2f,0.02f,9)<6);
    assert(WaveTimestep::dragSteps(1.f/30,9.81f,2.f,1e-4f,9)==9);
    assert(WaveTimestep::dragSteps(1.f/30,9.81f,0.f,1e-4f,9)==1);
    WaveTimestep waves;
    waves.gravity=9.81f;
    auto bound=[&](bool contact){return waves.advectiveBound(1.f/60,9.81f,8,20,0,0,0,contact);};
    assert(bound(false)==20);
    float peaks[]={0,4,8,3};
    waves.observe(peaks,4);
    assert(waves.measured==8 && bound(false)>0 && bound(false)<5 && bound(true)==20);
    peaks[3]=std::numeric_limits<float>::infinity();
    waves.observe(peaks,4);
    assert(bound(false)==20);
    std::puts("Grid topology, error, hysteresis, promotion, tick accounting and CFL passed");
}
