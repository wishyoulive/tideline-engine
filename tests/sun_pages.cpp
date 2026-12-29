#ifdef NDEBUG
#undef NDEBUG
#endif
#include "render/sun_pages.h"
#include "render/frustum.h"
#include <cassert>
#include <cstdio>
#include <limits>
#include <random>

using namespace tl;
using P=SunPages;
static float worst=0;
static unsigned checked=0;

static float clip(const float row[4],V3 p){
    return row[0]*p.x+row[1]*p.y+row[2]*p.z+row[3];
}
static V2 virtualPixel(const P& cache,const SunClipmaps& base,V3 p){
    const auto& a=cache.table.params;
    const auto& m=base.tiles[0].clip;
    return {clip(m[0],p)*a[0]+a[1],clip(m[1],p)*a[0]+a[2]};
}
static int lookup(const P& cache,const SunClipmaps& base,V3 p){
    auto q=virtualPixel(cache,base,p);
    return cache.table.slot(int(std::floor(q.x/P::inner)),int(std::floor(q.y/P::inner)));
}
static void checkMap(const P& cache){
    bool used[P::capacity]{};
    int valid=0;
    for(int i=0;i<P::side*P::side;++i){
        int s=cache.table.slot(i%P::side,i/P::side);
        if(s<0) continue;
        assert(s<P::capacity && !used[s]);
        used[s]=true;
        ++valid;
    }
    assert(cache.resident==valid && cache.resident>=cache.count);
    assert(cache.table.slot(-1,0)<0 && cache.table.slot(0,P::side)<0);
}

static void lifecycle(){
    SunClipmaps base;
    P cache;
    V3 sun={0,1,0},focus={-0.09f,0,0.13f},forward=normalize({0,-0.2f,-1});
    auto frame=[&](int budget,double t=0,float hz=0,bool force=false,int density=32768){
        const bool dirty=cache.update(base,focus+V3{0,1.75f,0},forward,focus,
                                      0.7f,1.78f,density,budget,t,hz,force);
        assert(dirty==(cache.count>0));
        assert(cache.count<=std::clamp(budget,0,P::maxUpdates));
        checkMap(cache);
    };
    auto commit=[&](){ for(int i=0;i<cache.count;++i) cache.rendered(i); };
    base.project(focus,sun,2048,8192);
    frame(1);
    assert(cache.count==1 && lookup(cache,base,focus)==cache.draws[0].slot);
    frame(0); // lost submission
    assert(!cache.resident && lookup(cache,base,focus)==-1);
    frame(2);
    V3 ahead=focus+V3{0,0,forward.z*5};
    const int first=lookup(cache,base,focus), second=lookup(cache,base,ahead);
    assert(first>=0 && second>=0 && first!=second);
    cache.rendered(0); // simulate an interrupted batch
    frame(0);
    assert(cache.resident==1 && lookup(cache,base,focus)==first && lookup(cache,base,ahead)<0);
    for(int k=0;k<8;++k){ frame(20); commit(); }
    assert(cache.resident==P::capacity);
    frame(8);
    assert(!cache.count);
    // Move both the 56 m address window and the fallback centre. Previously
    // drawn static pages must still refer to the identical receiver texels.
    const auto point=focus;
    const int old=lookup(cache,base,point);
    auto before=virtualPixel(cache,base,point);
    focus.x+=0.64f;
    base.project(focus,sun,2048,8192);
    frame(0,1);
    auto after=virtualPixel(cache,base,point);
    assert(lookup(cache,base,point)==old && old==first);
    const float dx=std::abs(after.x-before.x);
    assert(dx>=P::inner-0.01f && std::abs(std::remainder(dx,float(P::inner)))<0.01f);
    // A far translation with no fill budget cannot alias a physical slot.
    // A return visit can recover static pages that were never overwritten.
    const auto nearby=focus;
    focus.x+=120;
    base.project(focus,sun,2048,8192);
    frame(0,1);
    assert(!cache.resident && lookup(cache,base,focus)<0 && lookup(cache,base,point)<0);
    focus=nearby;
    base.project(focus,sun,2048,8192);
    frame(0,1);
    assert(lookup(cache,base,point)==first);
    for(int i=0;i<16;++i){ frame(8,1); commit(); }
    frame(4,1);
    assert(!cache.count);
    forward=normalize({1,-0.2f,0});
    frame(3,1);
    assert(cache.count==3 && cache.resident==P::capacity && lookup(cache,base,focus)>=0);
    commit();
    frame(0,2,0,true);
    assert(!cache.resident);
    frame(4,2,12);
    commit();
    frame(0,2+1./12-1e-5,12);
    assert(cache.resident==4);
    frame(0,2+1./12,12);
    assert(!cache.resident); // expired without a redraw budget
    frame(2,10); commit();
    frame(0,9);
    assert(!cache.resident);
    frame(2,10); commit();
    base.project(focus+sun*65,sun,2048,8192);
    frame(0,10);
    assert(!cache.resident); // depth origin change
    frame(2,10); commit();
    base.project(focus+sun*65,{0.05f,1,0},2048,8192);
    frame(0,10);
    assert(!cache.resident); // solar angle change
    frame(2,10); commit();
    frame(0,10,0,false,16384);
    assert(!cache.resident);
    frame(2,10); commit();
    frame(-1,std::numeric_limits<double>::quiet_NaN());
    assert(!cache.resident && cache.table.params[3]==0);
}

static void projections(){
    P cache;
    SunClipmaps base;
    std::mt19937 rng(4121);
    std::uniform_real_distribution<float> pos(-256,256),unit(-1,1);
    for(int request=512;request<=32768;request*=2) for(int i=0;i<100;++i){
        V3 focus{pos(rng),pos(rng)*0.1f,pos(rng)};
        V3 sun=normalize({unit(rng),std::abs(unit(rng)),unit(rng)});
        if(i==0) sun={0,1,0};
        if(i==1) sun={0,0,1};
        base.project(focus,sun,512<<(i%5),std::min(request,4096));
        V3 fwd=i%5 ? normalize({unit(rng),unit(rng),unit(rng)}) : V3{0,-1,0};
        cache.update(base,focus+V3{0,1.72f,0},fwd,focus,0.7f,1.78f,request,8,i,0,false);
        assert(cache.count>0 && cache.table.params[3]==56.f/request);
        checkMap(cache);
        assert(lookup(cache,base,focus)>=0);
        for(int k=0;k<cache.count;++k){
            auto& d=cache.draws[k];
            assert(d.x==d.slot%P::across*P::page && d.y==d.slot/P::across*P::page);
            for(float u:{4.25f,128.f,251.75f}) for(float v:{4.25f,128.f,251.75f}){
                V3 p=focus;
                // Unproject points close to all four payload edges and compare
                // atlas lookup to actual depth viewport coordinates.
                for(int j=0;j<2;++j){
                    const auto& r=d.clip[j];
                    const V3 axis{r[0],r[1],r[2]};
                    const float target=(j?v:u)*(2.f/P::page)-1;
                    p+=axis*((target-clip(r,p))/dot(axis,axis));
                }
                assert(Frustum(d.clip).sphere(p,0));
                assert(clip(d.clip[2],p)==clip(base.tiles[0].clip[2],p));
                const V2 q=virtualPixel(cache,base,p);
                assert(lookup(cache,base,p)==d.slot);
                for(int j=0;j<2;++j){
                    const float x=j?q.y:q.x;
                    const float receiver=x-std::floor(x/P::inner)*P::inner+P::gutter;
                    const float raster=(1+clip(d.clip[j],p))*P::page*0.5f;
                    worst=std::max(worst,std::abs(receiver-raster));
                    assert(std::abs(receiver-raster)<0.125f);
                    // Radius 3 plus the bilinear depth test stays inside.
                    assert(receiver-3>=0.5f && receiver+3<=P::page-0.5f);
                    ++checked;
                }
            }
            cache.rendered(k);
        }
    }
}

int main(){
    lifecycle();
    projections();
    std::printf("PASS sun pages, %u receiver coordinates, peak %.6f texel error\n",checked,worst);
}
