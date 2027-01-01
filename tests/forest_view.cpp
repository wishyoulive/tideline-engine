#include "render/forest_view.h"
#include "physics/engine/plant_archive.h"
#include <cassert>
#include <cstdio>

using namespace tl;
using namespace tl::phys::fol;
int main(){
    detail::View camera;
    camera.project({0,3,0},{0,0,-1},1280,720,58);
    camera.enabled=true;
    auto matrix=perspective(radians(58.f),1280.f/720,.15f,30000.f)*
                lookAt(camera.eye,camera.eye+camera.direction,{0,1,0});
    float rows[4][4];
    matRows(matrix,rows);
    Frustum frustum(rows);
    std::vector<ForestTree> trees;
    auto tree=[&](float x,float z){
        uint32_t seed=101+uint32_t(trees.size());
        trees.push_back({PlantPlacement{Species::CoastalPine,x,0,z,0,seed,1700},6.13f,2.16f,.72f});
    };
    tree(1,-10); tree(-4,-78); tree(16,-176); tree(0,-370);
    tree(100,-22); tree(-96,19);
    ForestView forest;
    FoliageWeather season;
    season.airTempC=20;
    forest.reset(std::move(trees),season);
    ForestView::Selection out;
    ForestView::Pass pass;
    auto select=[&](){
        forest.select(out,camera,frustum,pass);
        size_t sum=0;
        for(auto& group:out.groups) sum+=group.size();
        assert(sum==out.total);
        return out.total;
    };
    assert(select()==4);
    for(unsigned n:out.counts) assert(n==1);
    // The low detail heel extends into the soil without lowering the tip.
    for(auto& group:out.groups) for(const auto& instance:group){
        assert(instance.root.y<-.14f);
        assert(std::abs(instance.root.y+instance.heightScale*6.13f-6.13f)<1e-5f);
    }
    pass.cull=false;
    assert(select()==6);
    camera.eye.y=3000;
    assert(select()==6 && out.counts[3]==6);
    camera.eye.y=3;
    pass.range=180;
    assert(select()==5);
    pass.mirror=true;
    pass.mirrorHeight=300;
    assert(select()==5 && out.counts[3]==5);
    pass.mirror=false;
    assert(select()==5 && out.counts[0]==1);
    pass.shadowTexel=.75f;
    assert(select()==5 && out.counts[3]==5);
    pass.shadowTexel=0;
    camera.enabled=false;
    assert(select()==5 && out.counts[0]==5);
    camera.enabled=true;
    FoliageSystem plants;
    assert(forest.promote(plants,camera.eye,14,0)==0);
    assert(forest.promote(plants,camera.eye,14,2)==1);
    assert(forest.promote(plants,camera.eye,14,2)==0);
    assert(select()==4 && out.counts[0]==0);
    assert(plants.plants.size()==1 && plants.plants[0].seed==101);
    assert(plants.plants[0].y==0);
    assert(!plants.plants[0].cells.empty() && !plants.plants[0].leaves.empty());
    plants.updateSnapshot();
    auto saved=encodePlants(plants);
    assert(!saved.empty());
    assert(forest.promote(plants,{-5,2,-79},14,2)==1);
    assert(forest.promote(plants,{16,2,-177},14,2)==0);
    assert(forest.active()==2 && select()==3);
    FoliageSystem restored;
    assert(decodePlants(restored,saved));
    restored.plants[0].dead=true;
    forest.reconcile(restored);
    assert(forest.active()==1 && select()==4);
    assert(forest.promote(restored,{0,2,-10},14,2)==0);
    assert(forest.promote(restored,{16,2,-177},14,2)==1);
    assert(select()==3 && out.counts[0]==0);
    for(auto& group:out.groups) for(auto& instance:group)
        assert(instance.root.z!=-176 && instance.root.z!=-10);
    forest.reset({},season);
    assert(select()==0 && forest.active()==0);
    std::puts("PASS forest tiles, four projected LODs, aerial/mirror/shadow, promotion, cap, felling and replay");
}
