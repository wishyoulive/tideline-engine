#include "physics/engine/plant_archive.h"
#include "physics/engine/range_workers.h"
#include "physics/engine/succession.h"
#include "render/foliage_geometry.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;

namespace {
bool near(double x,double y){return std::abs(x-y)<1e-10*(1+std::abs(y));}
FoliageWeather summer(){
    FoliageWeather e;
    e.airTempC=23;
    e.sunElevationRad=1.2;
    e.windSpeed=0;
    e.seaLevel=-2;
    e.soilMoisture=.95;
    e.saltSpray=0;
    e.humidity=.85;
    e.cloudCover=.15;
    return e;
}

FoliageSystem emerge(Species sp){
    auto e=summer();
    e.sunIntensity=.75;
    FoliageSystem f;
    f.initialize({{sp,0,0,0,0,1337,1}},e);
    assert(f.plants[0].nodes.size()==3);
    return f;
}

struct Balance {
    double water,carbon,dry;
    explicit Balance(const Plant& p):water(p.waterKg),carbon(.45*p.biomassKg+p.sugarKg),dry(p.biomassKg){}
    void check(const Plant& p) const {
        const auto& x=p.exchange;
        assert(near(p.waterKg,water+x.uptakeKg-x.transpiredKg-x.shedWaterKg));
        assert(near(.45*p.biomassKg+p.sugarKg,carbon+x.fixedCarbonKg-x.respiredCarbonKg-x.shedCarbonKg));
        if(x.shedCarbonKg==0) assert(near(.45*(p.biomassKg-dry),x.growthCarbonKg));
        assert(p.waterKg<=p.waterCapKg+1e-9 && p.sugarKg>=0 && p.sugarKg==p.carbonKg);
        assert(p.sugarKg<=.25*p.biomassKg+1e-12);
    }
};

void storage(const Plant& p){
    double water=0,sugar=0,dry=0,root=0;
    for(size_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        const auto& t=p.tissues[i];
        double sap=0,c=0;
        for(uint32_t j=0;j<n.cellCount;++j){
            const auto& cell=p.cells[n.firstCell+j];
            assert(cell.node==i);
            sap+=cell.water*cell.waterCapKg;
            c+=cell.carbon;
        }
        assert(near(sap,t.waterKg) && near(c,t.sugarKg));
        assert(t.sugarKg>=0 && t.waterKg>=0 && t.waterKg<=t.waterCapKg+1e-10);
        water+=sap;
        sugar+=c;
        dry+=t.biomassKg;
        root+=t.rootArea;
    }
    assert(near(water,p.waterKg) && near(sugar,p.sugarKg));
    assert(near(dry,p.biomassKg) && near(root,p.rootArea));
}

// Exercise the renderer's actual root, crown, blade, needle and frond
// builders, including small buds outside the mature generator's range.
void geometry(FoliageSystem& f){
    f.updateSnapshot();
    const auto& p=f.plants[0];
    const auto& s=f.snapshot;
    assert(s.structureVersion==f.structureVersion && s.nodes.size()==p.nodes.size());
    std::vector<float> verts;
    std::vector<uint32_t> full,coarse;
    const float collar=float(p.nodes[0].radiusBase);
    for(size_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        const auto& g=s.nodes[i];
        assert(n.length>0 && n.radiusBase>0 && n.radiusTip>0);
        for(int d=0;d<3;++d) assert(g.pos[d]==float(n.worldPos[d]));
        if(n.parent>=0){
            const auto& parent=p.nodes[n.parent];
            assert(n.parent<int(i) && n.attach[1]<=parent.length+1e-10);
            const auto& a=parent.worldQuat;
            rd::Quat q(a[3],a[0],a[1],a[2]);
            auto offset=q.rotate({n.attach[0],n.attach[1],n.attach[2]});
            assert(near(parent.worldPos[0]+offset.x,n.worldPos[0]));
            assert(near(parent.worldPos[1]+offset.y,n.worldPos[1]));
            assert(near(parent.worldPos[2]+offset.z,n.worldPos[2]));
        }
        if(n.kind==NodeKind::Stem || n.kind==NodeKind::Branch){
            assert(n.maxStress>0 && n.stiffness>0);
            if(i!=0 || collar<.012) continue;
        }
        const bool leaf=n.kind==NodeKind::Leaf;
        float width=leaf?float(p.leaves[n.leafIndex].width):2*float(n.radiusBase);
        canopy::OrganMesh mesh{verts,full,coarse,float(i),0,float(n.length),width,p.seed^uint32_t(i)};
        size_t faces=full.size();
        if(leaf){
            auto& l=p.leaves[n.leafIndex];
            assert(l.length==n.length && g.sizeM[0]==float(l.length) && g.sizeM[1]==width);
            if(p.species==Species::RiverSedge && l.shape==LeafShape::GrassBlade) mesh.sedgeBlade();
            else mesh.make(l.shape,n.leafIndex);
        } else if(n.kind==NodeKind::Root) mesh.root(n,collar);
        else mesh.rootCrown(collar);
        assert(full.size()>faces);
    }
    for(float x:verts) assert(std::isfinite(x));
    auto pos=[&](uint32_t i){
        assert(12*i+11<verts.size());
        return V3{verts[12*i],verts[12*i+1],verts[12*i+2]};
    };
    for(const auto* faces:{&full,&coarse}){
        assert(!faces->empty() && faces->size()%3==0);
        for(size_t i=0;i<faces->size();i+=3){
            auto a=pos((*faces)[i]),b=pos((*faces)[i+1]),c=pos((*faces)[i+2]);
            assert(length(cross(b-a,c-a))>1e-14f);
        }
    }
}

void reload(FoliageSystem& f){
    auto bytes=encodePlants(f);
    const bool wetland=std::any_of(f.plants.begin(),f.plants.end(),[](const Plant& p){
        return p.species==Species::RiverSedge;
    });
    assert(bytes.size()>4 && bytes[3]==(wetland?'5':'1'));
    FoliageSystem g;
    assert(decodePlants(g,bytes) && encodePlants(g)==bytes);
    f=std::move(g);
}

void nursery(Species sp){
    auto f=emerge(sp);
    auto e=summer();
    bool geometryOnly=false;
    const auto seed=f.plants[0];
    for(int step=0;step<24*365;++step){
        e.time=3600.*step;
        auto& p=f.plants[0];
        Balance before(p);
        auto nodes=p.nodes.size();
        auto version=f.structureVersion;
        auto divisions=p.meristemDivisions;
        f.stepPlants(3600,e,1,nullptr);
        before.check(p);
        if(divisions==p.meristemDivisions) continue;
        storage(p);
        assert(!p.dead && p.nodes.size()>=nodes && p.nodes[2].leafIndex==0);
        if(p.nodes.size()==nodes && f.structureVersion>version) geometryOnly=true;
        if(divisions<2 || divisions%15==0){
            geometry(f);
            reload(f);
        }
    }
    auto& p=f.plants[0];
    std::printf("Species %u at one year, height %.3f m, dry mass %.5f kg, area %.4f m2, %u divisions\n",
                unsigned(sp),p.height,p.biomassKg,p.leafArea,p.meristemDivisions);
    assert(p.height>seed.height*2 && p.biomassKg>seed.biomassKg*2 && p.leafArea>seed.leafArea*4);
    constexpr double minimum[]={.50,.90,.65,.40,.60},maximum[]={1.40,2.20,2.60,2.20,1.65};
    assert(p.height>minimum[int(sp)] && p.height<maximum[int(sp)]);
    assert(p.rootArea>seed.rootArea && p.nodes[0].parent<0 && !p.dead);
    if(sp==Species::CoconutPalm) assert(geometryOnly);
    geometry(f);
    reload(f);
    if(herbaceous(sp)){
        // Follow a recruit to a second paid generation. The grain has to
        // grow on the live shoot, ripen and pass ordinary habitat checks.
        auto& parent=f.plants.front();
        Balance before(parent);
        auto fruit=sp==Species::RiverSedge?LeafShape::SedgeSpike:LeafShape::SeedHead;
        assert(std::any_of(parent.leaves.begin(),parent.leaves.end(),[fruit](const auto& l){
            return l.shape==fruit && l.alive;
        }));
        SuccessionLimits limits;
        limits.intervalTicks=86400;
        std::optional<Seedling> seedling;
        e.windSpeed=6;
        for(unsigned i=1;i<=12 && !seedling;++i){
            f.plantTick=i*limits.intervalTicks;
            seedling=requestSeedling(f,e,{},limits);
        }
        assert(seedling && seedling->source==0 && seedling->plant.species==sp);
        Balance after(parent),child(seedling->plant);
        assert(near(before.water,after.water+child.water) && near(before.carbon,after.carbon+child.carbon));
        insertPlant(f,std::move(seedling->plant));
        reload(f);
    }
}

void limits(){
    for(auto sp:{Species::DuneGrass,Species::BeachShrub,Species::CoconutPalm,Species::CoastalPine}){
        auto f=emerge(sp);
        auto e=summer();
        for(int i=0;i<120;++i) f.stepPlants(3600,e,0,nullptr);
        assert(f.plants[0].nodes.size()==3);
        auto dry=f;
        auto& stem=dry.plants[0];
        stem.growthBudget=1;
        stem.waterKg*=.25;
        for(auto& t:stem.tissues) t.waterKg*=.25;
        std::vector<FoliageLocalEnv> ground(1);
        ground[0].availableWaterKg=0;
        Balance parched(stem);
        dry.stepPlants(.05,e,5000,&ground);
        parched.check(stem);
        assert(!stem.exchange.uptakeKg && stem.nodes.size()==3 && !stem.exchange.growthCarbonKg);
        auto& p=f.plants[0];
        p.growthBudget=1;
        for(auto& c:p.cells) c.carbon=0;
        for(auto& t:p.tissues) t.sugarKg=0;
        p.sugarKg=p.carbonKg=0;
        Balance before(p);
        f.stepPlants(.05,e,5000,nullptr);
        before.check(p);
        assert(p.nodes.size()==3 && !p.exchange.growthCarbonKg);
    }
}

void windAndWorkers(){
    auto e=summer();
    std::vector<PlantPlacement> sites;
    for(unsigned i=0;i<16;++i)
        sites.push_back({Species(i%4),2.*i,0,0,.5*i,1317+i,1});
    FoliageSystem a;
    a.initialize(sites,e);
    auto b=a;
    phys::RangeWorkers pool(2);
    e.windSpeed=4.5;
    // Individual cotyledons can spend their first month building the
    // reserve for a first shoot. Exercise a full quarter of daily cycles.
    for(int step=0;step<24*90;++step){
        e.time=step*3600.;
        e.sunElevationRad=1.2*std::sin(2*rd::kPi*step/24.);
        a.stepPlants(3600,e,1,nullptr);
        b.stepPlants(3600,e,1,nullptr,nullptr,&pool);
        if(step%200==0) reload(b);
    }
    auto bytes=encodePlants(a);
    assert(!bytes.empty() && bytes==encodePlants(b));
    assert(a.branches.empty());
    for(auto& p:a.plants) assert(!p.dead && p.nodes.size()>3);
}
}

int main(){
    for(auto sp:{Species::DuneGrass,Species::BeachShrub,Species::CoconutPalm,Species::CoastalPine,
                 Species::RiverSedge}) nursery(sp);
    limits();
    windAndWorkers();
    std::puts("PASS live juvenile structure, water and carbon, mesh rebuilds and checkpoint continuation");
}
