#include "render/forest_mesh.h"
#include "core/math.h"
#include <array>
#include <bitset>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <set>

namespace {
using namespace tl;
// Parallel projection catches both edge-on collapses and changes in
// coverage. Test the geometry independently of colour and alpha cutouts.
constexpr int N=96;
using Mask=std::bitset<N*N>;
Mask project(const ForestMesh& m,float yaw,float elevation,float height,float radius) {
    V3 right{std::cos(yaw),0,std::sin(yaw)};
    V3 up{std::sin(elevation)*right.z,std::cos(elevation),-std::sin(elevation)*right.x};
    float pixels=N/(1.02f*std::max(2*radius,height*std::cos(elevation)+2*radius*std::sin(elevation)));
    std::vector<V2> p;
    for(const auto& v:m.vertices) {
        V3 local{v.x,v.y-height/2,v.z};
        p.push_back({N*.5f+dot(local,right)*pixels,N*.5f+dot(local,up)*pixels});
    }
    Mask mask;
    auto edge=[](V2 a,V2 b){return a.x*b.y-a.y*b.x;};
    for(size_t i=0;i<m.indices.size();i+=3){
        V2 a=p[m.indices[i]],b=p[m.indices[i+1]],c=p[m.indices[i+2]];
        float det=edge(b-a,c-a);
        if(std::abs(det)<1e-5f) continue;
        for(int y=int(std::min({a.y,b.y,c.y}));y<=int(std::max({a.y,b.y,c.y}));++y){
            for(int x=int(std::min({a.x,b.x,c.x}));x<=int(std::max({a.x,b.x,c.x}));++x){
                V2 d{x+0.5f-a.x,y+0.5f-a.y};
                float u=edge(d,c-a)/det,v=edge(b-a,d)/det;
                if(u>=0 && v>=0 && u+v<=1) mask.set(y*N+x);
            }
        }
    }
    return mask;
}


V3 point(const ForestVertex& v){ return {v.x,v.y,v.z}; }
V3 normal(const ForestVertex& v){ return {v.nx,v.ny,v.nz}; }

void validate(const ForestMesh& m,bool palm,unsigned variant,unsigned lod){
    assert(m.indices.size()%3==0);
    size_t count=m.indices.size()/3;
    constexpr size_t minimum[]={1500,300,55,8},maximum[]={3500,500,95,20};
    assert(count>=minimum[lod] && count<=maximum[lod]);
    auto same=buildForestTree(palm,variant+4,lod==3 ? 11 : lod);
    assert(same.indices==m.indices && same.vertices.size()==m.vertices.size());
    assert(!std::memcmp(same.vertices.data(),m.vertices.data(),m.vertices.size()*sizeof(ForestVertex)));

    float height=0,radius=0,flex=0,baseRadius=0;
    int foot=0;
    std::set<float> seeds;
    for(const auto& v:m.vertices){
        assert(v.y>=0 && std::isfinite(v.x+v.y+v.z));
        assert(v.kind==0 || v.kind==(palm ? 2:1));
        assert(std::abs(length(normal(v))-1)<1e-5f);
        assert(v.u>=0 && v.u<=1 && v.v>=0 && v.v<10);
        assert(v.shade>0 && v.shade<=1 && v.flex>=0 && v.flex<=1 && v.seed>=0 && v.seed<1);
        float r=std::hypot(v.x,v.z);
        if(v.y==0){
            ++foot;
            assert(v.kind==0 && v.flex==0);
            baseRadius=std::max(baseRadius,r);
        }
        if(v.kind){
            assert(v.v<=1 && v.y>0.5f);
            seeds.insert(v.seed);
        }
        flex=std::max(flex,v.flex);
        height=std::max(height,v.y);
        radius=std::max(radius,r);
    }
    assert(foot>=3 && baseRadius>0.12f && baseRadius<0.5f && flex>0.3f);
    assert(std::abs(height-(palm ? 8.f:6.13f))<1e-5f);
    assert(std::abs(radius-(palm ? 4.5f:2.16f))<1e-5f);
    if(palm) assert(seeds.size()==(lod==3 ? 14:16+variant));
    else assert(seeds.size()==(lod==3 ? 3:25+(variant&1)));

    std::vector<unsigned> use(m.vertices.size()),parent(m.vertices.size());
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](unsigned i){
        while(i!=parent[i]) i=parent[i];
        return i;
    };
    for(auto i:m.indices){
        assert(i<m.vertices.size());
        ++use[i];
    }
    assert(std::find(use.begin(),use.end(),0u)==use.end());
    for(size_t i=0;i<m.indices.size();i+=3){
        auto a=m.indices[i],b=m.indices[i+1],c=m.indices[i+2];
        const auto& x=m.vertices[a];
        const auto& y=m.vertices[b];
        const auto& z=m.vertices[c];
        assert(x.kind==y.kind && y.kind==z.kind && x.seed==y.seed && y.seed==z.seed);
        V3 area=cross(point(y)-point(x),point(z)-point(x));
        assert(length(area)>1e-6f);
        assert(dot(normalize(area),normalize(normal(x)+normal(y)+normal(z)))>0.5f);
        float uv=(y.u-x.u)*(z.v-x.v)-(z.u-x.u)*(y.v-x.v);
        assert(std::abs(uv)>1e-8f);
        parent[root(b)]=root(a);
        parent[root(c)]=root(a);
    }
    // At every level each palm frond is one connected indexed surface.
    // This catches detached pinnae, even if their unbent positions coincide.
    if(palm){
        std::set<unsigned> parts;
        for(unsigned i=0;i<parent.size();++i)
            if(m.vertices[i].kind==2) parts.insert(root(i));
        assert(parts.size()==seeds.size());
    }
}

void silhouettes(const std::array<ForestMesh,4>& meshes,bool palm){
    for(float elev:{0.08f,0.64f}){
        std::array<double,4> area{};
        for(int j=0;j<16;++j){
            Mask prev;
            for(unsigned i=0;i<4;++i){
                Mask cur=project(meshes[i],TAU*j/16,elev,palm?8.f:6.13f,palm?4.5f:2.16f);
                assert(cur.count()>N*N/20);
                area[i]+=cur.count();
                if(i){
                    double overlap=(prev&cur).count()/double((prev|cur).count());
                    constexpr double minimum[]={0,0.65,0.55,0.43};
                    assert(overlap>minimum[i]);
                }
                prev=cur;
            }
        }
        for(auto a:area) assert(a>0.75*area[0] && a<1.2*area[0]);
    }
}
} // namespace

int main(){
    size_t vertices=0,triangles=0;
    for(bool palm:{false,true}){
        std::set<float> variants;
        for(unsigned variant=0;variant<4;++variant){
            std::array<ForestMesh,4> meshes;
            for(unsigned lod=0;lod<4;++lod){
                auto& mesh=meshes[lod];
                mesh=buildForestTree(palm,variant,lod);
                validate(mesh,palm,variant,lod);
                vertices+=mesh.vertices.size();
                triangles+=mesh.indices.size()/3;
                variants.insert(mesh.vertices.front().seed);
            }
            silhouettes(meshes,palm);
        }
        assert(variants.size()==4);
    }
    std::printf("PASS 32 forest meshes, %zu vertices, %zu triangles, 1024 silhouette views\n",vertices,triangles);
}
