#include "world/surface_chart.h"
#include <cassert>
#include <cstdio>
#include <set>
using namespace tl;

static SurfaceLocal materialPosition(const PlanetSite& s,SurfaceLocal p) {
    const auto& b=s.basis;
    return {World::sectorWidth*double(s.tileX)+s.offset.x+b.x*p.x+b.y*p.z,
            World::sectorWidth*double(s.tileZ)+s.offset.y+b.z*p.x+b.w*p.z};
}

int main(){
    World w;
    int pairs=0;
    double materialError=0;
    assert(!w.generateSurface(1337,91,0));
    assert(!w.generateSurface(1337,0,180,-4));
    auto exercise=[&](double lat,double lon,SurfaceLocal anchor){
        assert(w.generateSurface(1337,lat,lon) && w.surfaceMode() && w.planet());
        auto original=w.planetSector;
        SurfaceFrame start,eye;
        assert(w.chartFrame(start));
        const auto cam=w.presets[0];
        assert(surfaceMove(start,{cam.x,cam.z},eye));
        SurfaceLeg leg;
        assert(surfaceLeg(eye.origin,{lat,lon},leg) && leg.distanceM<1e-4);
        assert(cam.eyeHeight+w.heightAt(cam.x,cam.z)>=1.5 && !w.site.biome.empty());
        assert(!w.loadSector(0) && w.planetSector==original);
        assert(!w.loadSector(150001) && w.planetSector==original);
        const auto oldHeight=w.heightAt(float(anchor.x),float(anchor.z));
        const auto heights=w.heights;
        const auto rocks=w.boulders;
        SurfaceTransfer move;
        assert(!surfaceCrossing(w,{0,0},78,move));
        assert(surfaceCrossing(w,anchor,78,move));
        const auto site=w.site;
        assert(move.destination!=original && w.loadSector(move.destination));
        assert(std::hypot(move.to.x,move.to.z)<surfaceRegionRadiusM);
        assert(std::abs(w.heightAt(float(move.to.x),float(move.to.z))-oldHeight)<0.025);
        SurfaceFrame end;
        assert(w.chartFrame(end));
        if((original-surfaceRegionTag)/surfaceFaceSize ==
            (move.destination-surfaceRegionTag)/surfaceFaceSize){
            for(int j=-3;j<=3;++j) for(int i=-3;i<=3;++i){
                SurfaceLocal loc{anchor.x+i*3.111,anchor.z+j*2.593};
                auto old=materialPosition(site,loc);
                double heading=0;
                assert(surfaceRebase(start,end,loc,heading));
                auto next=materialPosition(w.site,loc);
                materialError=std::max(materialError,std::hypot(old.x-next.x,old.z-next.z));
                ++pairs;
            }
        }
        double first=anchor.x+0.636,second=anchor.z-0.371;
        const double before=std::hypot(first-anchor.x,second-anchor.z);
        move.move(first,second);
        assert(std::abs(std::hypot(first-move.to.x,second-move.to.z)-before)<1.e-10);
        SurfaceLocal back=move.to;
        double yaw=move.yawDeg;
        assert(surfaceRebase(end,start,back,yaw));
        assert(std::hypot(back.x-anchor.x,back.z-anchor.z)<1.e-5 && std::abs(yaw-78)<1.e-6);
        int common=0;
        for(auto& a:rocks) for(auto& b:w.boulders) if(a.seed==b.seed){
            ++common;
            SurfaceLocal p{a.x,a.z};
            double angle=a.rot/phys::wgs84::deg;
            assert(surfaceRebase(start,end,p,angle));
            assert(std::hypot(p.x-b.x,p.z-b.z)<0.001);
            assert(std::abs(std::remainder(angle-b.rot/phys::wgs84::deg,360.))<0.001);
            assert(a.rx==b.rx && a.ry==b.ry && a.rz==b.rz);
        }
        if(!rocks.empty()) assert(common>0);
        SurfaceTransfer home;
        assert(surfaceJourney(w,move.to,move.yawDeg,{lat,lon},home));
        assert(home.destination==original && std::hypot(home.to.x-cam.x,home.to.z-cam.z)<0.001);
        assert(w.loadSector(original));
        assert(w.heights==heights && w.boulders.size()==rocks.size());
        std::printf("%.6f %.6f, %s, %zu rocks, %d shared, %.2f degrees of basis change\n",
                    lat,lon,w.site.biome.c_str(),rocks.size(),common,move.turnDeg);
    };
    exercise(0,-173.728953645914,{83,-30});
    exercise(45,-30,{-15,-94});
    exercise(0,179.99999,{95,5});
    exercise(90,12,{75,51});
    exercise(-90,0,{-58,-58});
    exercise(0,45,{91,-20});
    std::printf("%d overlapping sediment coordinates, peak shift %.3f mm\n",pairs,1e3*materialError);
    assert(pairs>=196 && materialError<0.002);
    assert(w.generatePlanet(1337,25,-71) && !w.surfaceMode());
    assert(!w.loadSector(surfaceRegion({45,60})));
    std::puts("PASS arbitrary surface charts, frame crossing, coast isolation and deterministic returns");
}
