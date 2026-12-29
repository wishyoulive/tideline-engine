#pragma once
#include "render/shadow_clipmaps.h"

namespace tl {

// Optional receiver-driven detail over the four always available clipmaps.
// Cache keys are signed light-space page coordinates. Only the uploaded
// address window follows the camera, so a recenter does not move a texel.
struct SunPages {
    static constexpr int atlas=2048, page=256, gutter=4, inner=page-2*gutter;
    static constexpr int across=atlas/page, capacity=across*across, maxUpdates=8;
    // Allow two partial pages at the ends and align rows to four bytes.
    static constexpr int side=136;
    static_assert(side*inner>=32768+2*inner && side%4==0 && capacity<256);
    struct alignas(16) Table {
        // local texels = base NDC.xy * params.x + params.yz
        // params.w is metres per texel, or zero when disabled.
        float params[4]{};
        uint32_t packed[side*side/4]{}; // four slot+1 bytes per word, zero means fallback
        int slot(int x,int y) const {
            if(unsigned(x)>=side || unsigned(y)>=side) return -1;
            const int id=y*side+x;
            return int((packed[id>>2]>>(8*(id&3)))&255)-1;
        }
    } table;
    static_assert(sizeof(Table)==18512);
    struct Draw {
        int x=0,y=0,slot=0; // physical viewport origin and slot
        float clip[4][4]{};
    } draws[maxUpdates];
    int count=0, resident=0;

    void clear(){
        count=resident=0;
        table={};
        for(auto& p:cache) p.valid=false;
    }

    // Upload the table after planning. Draw every scheduled viewport before
    // sampling any page. A skipped draw is never a cache hit next frame.
    void rendered(int i){
        if(unsigned(i)<unsigned(count)) cache[draws[i].slot].valid=true;
    }

    bool update(const SunClipmaps& base,V3 eye,V3 forward,V3 groundFocus,
                float tanHalfFov,float aspect,int requested,int budget,
                double time,float hz,bool force){
        const auto& light=base.tiles[0];
        if(!(light.span>0 && tanHalfFov>0 && aspect>0 && hz>=0) ||
           !std::isfinite(time) || !std::isfinite(tanHalfFov*aspect+hz) ||
           !std::isfinite(dot(eye,eye)+dot(forward,forward)) || !(dot(forward,forward)>1e-12f)){
            clear();
            return false;
        }
        const int resolution=SunClipmaps::resolution(requested);
        const float pitch=56.f/resolution;
        const float scale=light.span*(0.5f/pitch);
        // Bake the stable part of the page matrix, including the clipmaps'
        // exact depth origin. Only the first two translations vary by page.
        force|=pitch!=table.params[3] || time<clock;
        clock=time;
        for(int r=0;r<4;++r) for(int c=0;c<4;++c){
            float v=light.clip[r][c];
            if(r<2) v=c==3 ? 0 : v*(scale*2/page);
            force|=v!=projection[r][c];
            projection[r][c]=v;
        }
        auto project=[&](V3 p,int axis){
            const auto& row=projection[axis];
            return (row[0]*p.x+row[1]*p.y+row[2]*p.z)*(page*0.5f);
        };
        const float cx=project(groundFocus,0),cy=project(groundFocus,1);
        if(!(std::abs(cx)<1e8f && std::abs(cy)<1e8f)){ clear(); return false; }
        const int x0=int(std::floor((cx-resolution*0.5f)/inner));
        const int y0=int(std::floor((cy-resolution*0.5f)/inner));
        const int x1=int(std::ceil((cx+resolution*0.5f)/inner));
        const int y1=int(std::ceil((cy+resolution*0.5f)/inner));
        auto address=[&](int x,int y){
            if(x<x0 || x>=x1 || y<y0 || y>=y1) return -1;
            return (y-y0)*side+(x-x0);
        };
        table={};
        table.params[0]=scale;
        table.params[1]=std::fma(-light.clip[0][3],scale,float(-x0*inner));
        table.params[2]=std::fma(-light.clip[1][3],scale,float(-y0*inner));
        table.params[3]=pitch;
        count=resident=0;
        for(int s=0;s<capacity;++s){
            auto& p=cache[s];
            if(force || (hz>0 && (time-p.updated)*hz+1e-6>=1)) p.valid=false;
            if(p.valid) publish(address(p.x,p.y),s);
        }
        if(budget<=0) return false;

        // A ray lattice in screen coordinates gives large foreground
        // receivers proportionally more votes. The shorter probes cover
        // upright objects and rays above the estimated ground plane.
        constexpr int nx=23,ny=15;
        struct Demand { int id; float votes; };
        Demand list[2*nx*ny+2];
        int n=0;
        uint16_t seen[side*side]{};
        auto vote=[&](V3 p,float weight){
            const float x=project(p,0),y=project(p,1);
            if(!(std::abs(x-cx)<resolution*0.5f && std::abs(y-cy)<resolution*0.5f)) return;
            const int id=address(int(std::floor(x/inner)),int(std::floor(y/inner)));
            if(id<0) return;
            if(!seen[id]){
                list[n]={id,0};
                seen[id]=uint16_t(++n);
            }
            list[seen[id]-1].votes+=weight;
        };
        forward=normalize(forward);
        const V3 right=normalize(cross(forward,std::abs(forward.y)>0.9999f?V3{0,0,1}:V3{0,1,0}));
        const V3 up=cross(right,forward);
        const float dy=groundFocus.y-eye.y;
        const float reach=std::clamp(std::abs(dy)/std::max(0.35f,std::abs(forward.y)),1.f,20.f);
        V3 ahead=eye+forward*reach;
        ahead.y=groundFocus.y;
        vote(groundFocus,4096);
        vote(ahead,2048);
        for(int j=0;j<ny;++j) for(int i=0;i<nx;++i){
            const float sx=float(2*i+1-nx)/nx,sy=float(2*j+1-ny)/ny;
            const V3 dir=forward+right*(sx*aspect*tanHalfFov)+up*(sy*tanHalfFov);
            const float weight=1.f/(1.f+sx*sx+sy*sy);
            if(dir.y*dy>0 && std::abs(dy)>0.02f) vote(eye+dir*(dy/dir.y),weight);
            vote(eye+dir*(reach*0.6f),0.12f*weight);
        }
        for(int i=0;i<n;++i){
            auto& d=list[i];
            if(table.slot(d.id%side,d.id/side)>=0) d.votes*=1.12f; // hysteresis
        }
        const int wanted=std::min(n,capacity);
        std::partial_sort(list,list+wanted,list+n,[](const Demand& a,const Demand& b){
            return a.votes==b.votes ? a.id<b.id : a.votes>b.votes;
        });
        // Lock the hot set before assigning any new slot. A new page
        // cannot overwrite a wanted hit with a lower priority this frame.
        bool keep[capacity]{};
        for(int i=0;i<wanted;++i){
            const int id=list[i].id;
            int s=table.slot(id%side,id/side);
            if(s>=0) keep[s]=true;
        }
        budget=std::clamp(budget,0,maxUpdates);
        for(int i=0;i<wanted && count<budget;++i){
            const int id=list[i].id;
            if(table.slot(id%side,id/side)>=0) continue;
            int slot=-1;
            for(int s=0;s<capacity;++s) if(!keep[s]){
                if(!cache[s].valid){ slot=s; break; }
                if(slot<0 || cache[s].updated<cache[slot].updated) slot=s;
            }
            if(slot<0) break;
            auto& p=cache[slot];
            if(p.valid) publish(address(p.x,p.y),-1);
            p={x0+id%side,y0+id/side,time,false};
            keep[slot]=true;
            publish(id,slot);
            auto& d=draws[count++];
            d.slot=slot;
            d.x=(slot%across)*page;
            d.y=(slot/across)*page;
            for(int r=0;r<4;++r) std::copy_n(projection[r],4,d.clip[r]);
            d.clip[0][3]=-(p.x+0.5f)*(2.f*inner/page);
            d.clip[1][3]=-(p.y+0.5f)*(2.f*inner/page);
        }
        return count>0;
    }

private:
    struct Cached { int x=0,y=0; double updated=0; bool valid=false; };
    Cached cache[capacity];
    float projection[4][4]{};
    double clock=0;
    void publish(int id,int slot){
        if(id<0) return;
        const int shift=8*(id&3);
        auto& word=table.packed[id>>2];
        word=(word&~(255u<<shift))|(uint32_t(slot+1)<<shift);
        resident+=slot<0 ? -1 : 1;
    }
};

} // namespace tl
