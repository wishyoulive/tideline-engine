#include "render/ground_mesh.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <limits>
using namespace tl;

// Area once projected perpendicular to the light or view ray. The two-sided
// area is an upper bound on canopy extinction where blades overlap.
static float projection(const GroundMesh& m,V3 dir){
    float total=0;
    for(size_t i=0;i<m.indices.size();i+=3){
        V3 a=m.vertices.at(m.indices[i]).position;
        V3 b=m.vertices.at(m.indices[i+1]).position;
        V3 c=m.vertices.at(m.indices[i+2]).position;
        auto area=cross(b-a,c-a);
        assert(length(area)>1.e-8f);
        total+=std::abs(dot(area,dir))*.5f;
    }
    return total;
}
int main(){
    for(unsigned kind=0;kind<3;++kind){
        size_t previous=std::numeric_limits<size_t>::max();
        auto full=groundMesh(kind,0);
        for(unsigned level=0;level<3;++level){
            auto mesh=groundMesh(kind,level);
            auto repeat=groundMesh(kind,level);
            assert(!mesh.vertices.empty() && !mesh.indices.empty() && mesh.indices.size()%3==0);
            assert(mesh.vertices.size()==repeat.vertices.size() && mesh.indices==repeat.indices);
            assert(!std::memcmp(mesh.vertices.data(),repeat.vertices.data(),mesh.vertices.size()*sizeof(GroundVertex)));
            assert(mesh.indices.size()<previous);
            previous=mesh.indices.size();
            int bases=0,tips=0;
            for(const auto& v:mesh.vertices){
                assert(v.part==kind && v.seed>=0 && v.seed<1);
                assert(v.u>=0 && v.u<=1 && v.v>=0 && v.v<=1);
                assert(std::abs(length(v.normal)-1)<1.e-5f);
                assert(v.position.y>=-.03f && v.position.y<=1.16f);
                assert(std::hypot(v.position.x,v.position.z)<.64f);
                if(v.v==0) ++bases;
                if(v.v==1) ++tips;
            }
            assert(tips>=2 && bases>=2*tips);
            float lo=10,hi=0,mean=0;
            for(int i=0;i<36;++i){
                float a=TAU*i/36;
                V3 eye=normalize({std::cos(a),.11f+(i%4)*.39f,std::sin(a)});
                float ratio=projection(mesh,eye)/projection(full,eye);
                lo=std::min(lo,ratio);
                hi=std::max(hi,ratio);
                mean+=ratio/36;
            }
            std::printf("kind %u level %u triangles %zu projected min %.3f mean %.3f max %.3f\n",
                        kind,level,mesh.indices.size()/3,lo,mean,hi);
            assert(hi<2.5f && lo>.30f && mean>.75f && mean<1.3f);
        }
    }
}
