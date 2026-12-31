#include "render/river_mesh.h"
#include "world/surface_river.h"
#include "world/drainage.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <map>

namespace {
using namespace tl;
using namespace tl::phys;

double area(const RiverVertex& a,const RiverVertex& b,const RiverVertex& c){
    return (double(b.x)-a.x)*(double(c.z)-a.z)-(double(b.z)-a.z)*(double(c.x)-a.x);
}

// Check the vertex stream the GPU sees, including vertices created by cuts.
double verify(const RiverMesh& mesh,float extent,bool checkInterior=false){
    assert(mesh.indices.size()%3==0 && !mesh.indices.empty());
    std::vector<bool> used(mesh.vertices.size());
    for(auto i:mesh.indices){
        assert(i<used.size());
        used[i]=true;
    }
    std::map<std::pair<uint32_t,uint32_t>,int> edges;
    double sum=0;
    for(size_t i=0;i<mesh.indices.size();i+=3){
        auto a=mesh.indices[i],b=mesh.indices[i+1],c=mesh.indices[i+2];
        auto d=area(mesh.vertices[a],mesh.vertices[b],mesh.vertices[c]);
        assert(d>0);
        sum+=d*0.5;
        if(checkInterior){
            ++edges[std::minmax(a,b)];
            ++edges[std::minmax(b,c)];
            ++edges[std::minmax(c,a)];
        }
    }
    for(auto [edge,count]:edges){
        assert(count<=2);
        if(count==2) continue;
        auto a=mesh.vertices[edge.first],b=mesh.vertices[edge.second];
        assert((a.x==b.x && std::abs(a.x)==extent) || (a.z==b.z && std::abs(a.z)==extent) ||
               (std::abs(a.across)-a.halfWidth>1.499 && std::abs(b.across)-b.halfWidth>1.499));
    }
    for(size_t k=0;k<mesh.vertices.size();++k){
        const auto& p=mesh.vertices[k];
        assert(used[k] && std::abs(p.x)<=extent && std::abs(p.z)<=extent);
        assert(std::isfinite(p.stage) && std::isfinite(p.station));
        assert(std::isfinite(p.velocityX) && std::isfinite(p.velocityZ));
        assert(p.halfWidth>=0 && std::abs(p.across)-p.halfWidth<=1.501);
        assert(p.oceanBlend>=0 && p.oceanBlend<=1);
    }
    return sum;
}

// Sample all triangles, independently of the ribbon ordering and analytic
// channel lookup. Query locations are shifted away from exact shared edges.
struct Hit { int layers=0; double stage=0,station=0,across=0,vx=0,vz=0; };
Hit sample(const RiverMesh& mesh,float x,float z){
    Hit h;
    RiverVertex p{x,0,z,0,0,0,0,0,0};
    for(size_t i=0;i<mesh.indices.size();i+=3){
        auto& a=mesh.vertices[mesh.indices[i]];
        auto& b=mesh.vertices[mesh.indices[i+1]];
        auto& c=mesh.vertices[mesh.indices[i+2]];
        double u=area(b,c,p),v=area(c,a,p),w=area(a,b,p);
        if(u<=0 || v<=0 || w<=0) continue;
        auto at=[&](float x,float y,float z){return (x*u+y*v+z*w)/(u+v+w);};
        ++h.layers;
        h.stage=at(a.stage,b.stage,c.stage);
        h.station=at(a.stationM(),b.stationM(),c.stationM());
        h.across=at(a.across,b.across,c.across);
        h.vx=at(a.velocityX,b.velocityX,c.velocityX);
        h.vz=at(a.velocityZ,b.velocityZ,c.velocityZ);
    }
    return h;
}

SurfaceRiverStrip straight(bool east){
    SurfaceRiverStrip strip;
    strip.cell=east?2:1;
    strip.lengthM=24;
    strip.dischargeM3s=east?24:12;
    for(double s:{-12.,0.,12.}){
        double dx=east?1:0,dz=1-dx;
        strip.points.push_back({s*dx,s*dz,s+12,11-0.125*s,6,1,dx,dz,2,0,3*dz,-3*dx});
    }
    return strip;
}

void synthetic(){
    std::vector<SurfaceRiverStrip> strips{straight(false)};
    auto mesh=buildRiverMesh(strips,8);
    assert(!mesh.overlapping && verify(mesh,8,true)==9*16);
    for(auto& p:mesh.vertices){
        assert(p.stationM()==p.z+12 && p.across==p.x && p.halfWidth==3);
        assert(p.stage==11-0.125*p.z && p.oceanBlend==0);
        assert(p.velocityX==0 && p.velocityZ==2);
    }
    auto far=strips;
    for(auto& p:far.front().points) p.stationM+=700000.0005;
    auto distant=buildRiverMesh(far,8);
    assert(distant.vertices.size()==mesh.vertices.size());
    for(auto& p:distant.vertices){
        assert(std::abs(p.stationM()-(p.z+12+700000.0005))<2.e-5);
        assert(std::fmod(p.stationBase,256)==0);
    }
    // Two perpendicular streams whose stage ordering reverses inside
    // their intersection. Count the overlap once, including the apron.
    strips.push_back(straight(true));
    mesh=buildRiverMesh(strips,8);
    assert(!mesh.overlapping && std::abs(verify(mesh,8)-(2*9*16-9*9))<1e-5);
    for(int i=-39;i<40;++i) for(int j=-39;j<40;++j){
        float x=i*.2f+.017f,z=j*.2f+.031f;
        auto hit=sample(mesh,x,z);
        assert(hit.layers==(std::abs(x)<4.5 || std::abs(z)<4.5));
        if(std::abs(x)<3 && std::abs(z)<3){
            assert(std::abs(hit.stage-(11-0.125*std::min(x,z)))<1e-5);
            assert((hit.vx>1.9)==(x<z));
        }
    }
    // Coplanar junctions prefer the larger discharge regardless of input order.
    for(auto& s:strips) for(auto& p:s.points) p.stageM=2;
    for(int i=0;i<2;++i){
        std::reverse(strips.begin(),strips.end());
        mesh=buildRiverMesh(strips,8);
        auto hit=sample(mesh,0.15f,-0.25f);
        assert(hit.layers==1 && hit.vx==2);
    }
    strips.resize(300,straight(false));
    mesh=buildRiverMesh(strips,8);
    assert(mesh.overlapping && mesh.indices.size()<=strips.size()*48);
    verify(mesh,8);
    assert(buildRiverMesh({},1).vertices.empty());
    assert(buildRiverMesh(strips,NAN).vertices.empty());
    assert(buildRiverMesh(strips,0).vertices.empty());
    strips={straight(false)};
    for(auto& p:strips[0].points) p.x+=15;
    assert(buildRiverMesh(strips,8).indices.empty());
    strips[0].points[1].stageM=NAN;
    assert(buildRiverMesh(strips,50).indices.empty());
}

int samples=0,wet=0;
void chart(const PlanetTerrain& planet,SurfaceFrame frame,float extent,bool outlet=false){
    SurfaceRivers rivers;
    assert(rivers.build(planet,frame,extent));
    auto mesh=buildRiverMesh(rivers.strips(),extent);
    assert(!mesh.overlapping && verify(mesh,extent)<=(4.*extent*extent+0.05));
    bool atMouth=false;
    for(const auto& v:mesh.vertices){
        if(!outlet) assert(v.oceanBlend==0);
        if(v.oceanBlend==1){
            assert(v.stage<1e-4);
            atMouth=true;
        }
    }
    assert(atMouth==outlet);
    int covered=0;
    for(int j=-29;j<30;++j) for(int i=-29;i<30;++i){
        float x=(i+.183f)*extent/30,z=(j+.391f)*extent/30;
        auto s=rivers.sample(x,z);
        auto h=sample(mesh,x,z);
        ++samples;
        assert(h.layers<=1);
        if(s.cell<0 || s.bankM>1.51) assert(!h.layers);
        if(s.depthM<=0) continue;
        ++covered;
        assert(h.layers==1 && std::abs(h.stage-s.stageM)<0.001);
        if(rivers.strips().size()==1){
            assert(std::abs(h.across-s.acrossM)<0.1);
            assert(std::hypot(h.vx-s.velocityMps*s.dirX,h.vz-s.velocityMps*s.dirZ)<0.01);
        }
    }
    assert(covered>0);
    wet+=covered;
}

} // namespace

int main(){
    synthetic();
    PlanetTerrain planet(PlanetParams{.seed=splitmix64(1337),.detailSeed=splitmix64(1338)});
    auto graph=planetDrainage(planet);
    chart(planet,{{27.51408573480,-27.49557583849},37},511.5f);
    chart(planet,{{-29.6414399033,-180},225},128);
    for(int cell:{24,30,31,5586}) chart(planet,{graph->cells()[cell].center,137},511.5f);
    // Four-way crossings with overlapping diagonal boxes stay on the exact path.
    chart(planet,{graph->cells()[399].center,38.8},511.5f);
    chart(planet,{graph->cells()[3262].center,30.07},130.08f);
    chart(planet,{graph->cells()[759].center,39.77},511.5f);
    for(int cell:{19,27,28}) chart(planet,{graph->refineMouth(planet,cell).position,13},350,true);
    std::printf("PASS river ribbons, clipped banks, flow, junctions, outlets and bounded fallback: %d wet of %d samples\n",wet,samples);
}
