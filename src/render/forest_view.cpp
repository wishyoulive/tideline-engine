#include "render/forest_view.h"
#include "physics/engine/succession.h"
#include <algorithm>
#include <cmath>
#include <unordered_map>

namespace tl {
namespace {
using namespace phys::fol;
constexpr int side=32;
int tileOf(double x,double z){
    auto axis=[](double p){ return std::clamp(int((p+512)/32),0,side-1); };
    return axis(x)+side*axis(z);
}
bool biological(const Plant& p){ return !p.animal && !p.construction && !p.looseOrgan; }
float distanceSquared(V3 eye,V3 center,V3 extent){
    const V3 d=eye-center;
    V3 r{std::max(0.f,std::abs(d.x)-extent.x),std::max(0.f,std::abs(d.y)-extent.y),
         std::max(0.f,std::abs(d.z)-extent.z)};
    return dot(r,r);
}
} // namespace

void ForestView::reset(std::vector<ForestTree>&& stand,const FoliageWeather& weather){
    trees=std::move(stand);
    establishment=weather;
    tiles.clear();
    sites.clear();
    lastRadius=-1;
    promoted=0;
    if(trees.empty()) return;
    // Counting sort into 32 m tiles. Order within a tile remains stable.
    std::array<uint32_t,side*side> ends{};
    for(auto& t:trees) ++ends[tileOf(t.x,t.z)];
    uint32_t sum=0;
    for(auto& n:ends){ auto count=n; n=sum; sum+=count; }
    sites.resize(sum);
    for(uint32_t i=0;i<trees.size();++i){
        auto& t=trees[i];
        const bool palm=t.species==Species::CoconutPalm;
        Site& s=sites[ends[tileOf(t.x,t.z)]++];
        s.source=i;
        s.variant=uint8_t((palm?4:0)+(t.seed>>16&3));
        s.instance={{float(t.x),float(t.y),float(t.z)}, t.height/(palm?8.f:6.13f),
                    float(std::cos(t.yaw)),float(std::sin(t.yaw)),t.radius/(palm?4.5f:2.16f),
                    t.moisture,float(t.seed&0xFFFFFFu)/16777216.f};
        // Include lean, crown spread and full storm displacement. The
        // bounds must enclose every variant, including angular proxies.
        float width=1.55f*t.radius+0.23f*t.height;
        s.center=s.instance.root+V3{0,t.height*0.55f,0};
        s.extent={width,0.78f*t.height,width};
        // The live heel and roots continue below the surveyed collar,
        // 3 cm above terrain. Embed the simpler instance's flared base
        // on slopes without moving the crown tip or the biological root.
        const float heel=(palm?.21f:.18f)*s.instance.radiusScale;
        s.instance.root.y-=heel;
        s.instance.heightScale+=heel/(palm?8.f:6.13f);
    }
    uint32_t first=0;
    for(uint32_t end:ends){
        if(first==end) continue;
        V3 lo=sites[first].center,hi=lo;
        for(uint32_t i=first;i<end;++i){
            const auto a=sites[i].center-sites[i].extent, b=sites[i].center+sites[i].extent;
            lo={std::min(lo.x,a.x),std::min(lo.y,a.y),std::min(lo.z,a.z)};
            hi={std::max(hi.x,b.x),std::max(hi.y,b.y),std::max(hi.z,b.z)};
        }
        tiles.push_back({(lo+hi)*0.5f,(hi-lo)*0.5f,first,end});
        first=end;
    }
}

void ForestView::reconcile(const PlantSystem& plants){
    if(sites.empty()) return;
    std::unordered_multimap<uint32_t,const Plant*> roots;
    for(const auto& p:plants.plants) if(biological(p))
        roots.emplace(p.stand.replacements?p.stand.originSeed:p.seed,&p);
    promoted=0;
    for(auto& site:sites){
        const auto& t=trees[site.source];
        auto [begin,end]=roots.equal_range(t.seed);
        site.living=std::any_of(begin,end,[&](auto& entry){
            const auto& p=*entry.second;
            if(p.stand.replacements)
                return p.stand.originSpecies==t.species && std::abs(p.stand.originX-t.x)<.01 &&
                       std::abs(p.stand.originZ-t.z)<.01;
            return p.species==t.species && std::abs(p.x-t.x)<0.01 && std::abs(p.z-t.z)<0.01;
        });
        promoted+=site.living;
    }
    lastRadius=-1;
}

unsigned ForestView::promote(PlantSystem& plants,V3 eye,float radius,uint32_t maxPlants){
    if(sites.empty() || !(radius>0) || !maxPlants || !std::isfinite(dot(eye,eye))) return 0;
    // Reconsider only after crossing a metre or changing the live budget.
    if(radius==lastRadius && maxPlants==lastCapacity && dot(eye-lastEye,eye-lastEye)<1.f) return 0;
    lastRadius=radius;
    lastCapacity=maxPlants;
    lastEye=eye;
    size_t count=std::count_if(plants.plants.begin(),plants.plants.end(),biological);
    if(count>=maxPlants) return 0;
    std::vector<std::pair<float,uint32_t>> nearby;
    for(auto& tile:tiles){
        if(distanceSquared(eye,tile.center,tile.extent)>radius*radius) continue;
        for(auto i=tile.first;i<tile.end;++i){
            auto& s=sites[i];
            if(s.living) continue;
            auto d=s.instance.root-eye;
            d.y=float(trees[s.source].y)-eye.y;
            if(dot(d,d)<=radius*radius) nearby.emplace_back(dot(d,d),i);
        }
    }
    std::sort(nearby.begin(),nearby.end());
    unsigned added=0;
    for(auto [distance,i]:nearby){
        if(count+added>=maxPlants || plants.plants.size()>=18432) break;
        auto& s=sites[i];
        Plant p;
        auto weather=establishment;
        weather.soilMoisture=s.instance.moisture;
        if(!initPlant(p,trees[s.source].placement(),weather)) continue;
        insertPlant(plants,std::move(p));
        s.living=true;
        ++added;
    }
    promoted+=added;
    return added;
}

void ForestView::select(Selection& out,const detail::View& view,const Frustum& volume,const Pass& pass){
    for(auto& group:out.groups) group.clear();
    out.counts={};
    out.total=0;
    const bool shadow=pass.shadowTexel>0;
    const int mirror=pass.mirror;
    V3 eye=view.eye;
    if(mirror) eye.y=2*pass.mirrorHeight-eye.y;
    const float focal=view.focal*pass.pixelRatio;
    const float limit2=pass.range*pass.range;
    for(const auto& tile:tiles){
        if(pass.cull && !volume.box(tile.center,tile.extent)) continue;
        // Use ground distance for residency so an aerial view retains
        // the stand. Projected size still uses full slant distance.
        if(distanceSquared({eye.x,tile.center.y,eye.z},tile.center,tile.extent)>limit2) continue;
        for(uint32_t i=tile.first;i<tile.end;++i){
            auto& site=sites[i];
            if(site.living || (pass.cull && !volume.box(site.center,site.extent))) continue;
            V3 offset=site.center-eye;
            if(offset.x*offset.x+offset.z*offset.z>limit2) continue;
            unsigned level=0;
            if(view.enabled){
                // Size in actual scene or shadow pixels. A small seeded
                // spread separates transitions of neighbouring crowns.
                float ppm=shadow ? 1/pass.shadowTexel : focal/std::sqrt(std::max(dot(offset,offset),1.f));
                float pixels=trees[site.source].height*ppm*(0.90f+0.20f*site.instance.phase)/view.tolerance;
                auto previous=site.level[mirror];
                for(float cut:{78.f,35.f,15.f}){
                    float factor=shadow || previous==255 ? 1 : previous<=level ? .9f : 1.1f;
                    if(pixels>=cut*factor) break;
                    ++level;
                }
                if(!shadow) site.level[mirror]=uint8_t(level);
            }
            out.groups[levels*site.variant+level].push_back(site.instance);
            ++out.counts[level];
            ++out.total;
        }
    }
}
} // namespace tl
