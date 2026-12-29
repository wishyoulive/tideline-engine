#include "physics/engine/foliage.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl::phys::fol;

int main(){
    int plants=0, nodes=0, cells=0;
    for(int species=0;species<4;++species) for(double age:{1.,14.,60.,-1.})
    for(unsigned seed=1;seed<=64;++seed){
        PlantPlacement q;
        q.species=Species(species);
        q.ageDays=age;
        q.seed=seed;
        Plant p;
        assert(initPlant(p,q,FoliageWeather{}));
        ++plants;
        std::vector<int> seen(p.cells.size());
        int stems=0;
        for(size_t i=0;i<p.nodes.size();++i){
            const auto& n=p.nodes[i];
            assert(n.parent<int(i));
            if(n.parent<0) {
                assert(n.kind==NodeKind::Root || n.kind==NodeKind::Stem);
                if(n.kind==NodeKind::Stem) ++stems;
            } else {
                const auto& link=p.nodes[n.parent];
                assert(link.kind==NodeKind::Stem || link.kind==NodeKind::Branch);
                assert(n.attach[1]<=link.length+1e-9 && n.attach[1]>=0);
            }
            assert(n.cellCount>0 && n.firstCell+n.cellCount<=p.cells.size());
            for(uint32_t k=n.firstCell;k<n.firstCell+n.cellCount;++k){
                const auto& c=p.cells[k];
                assert(c.node==i && ++seen[k]==1);
                assert(c.volume>0 && std::isfinite(c.volume));
                if(n.kind==NodeKind::Leaf){
                    assert(c.leaf==n.leafIndex && c.leaf<p.leaves.size());
                    const auto& leaf=p.leaves[c.leaf];
                    assert(leaf.node==int(i) && leaf.firstCell==n.firstCell && leaf.cellCount==n.cellCount);
                }
                if(c.type==CellType::Meristem) assert(n.kind==NodeKind::Stem || n.kind==NodeKind::Branch);
            }
        }
        for(int v:seen) assert(v==1);
        assert(stems==1);
        nodes+=p.nodes.size();
        cells+=p.cells.size();
    }
    std::printf("PASS %d plants, %d nodes, %d tissue records across seedling and mature forms\n",plants,nodes,cells);
}
