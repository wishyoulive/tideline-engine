// Geometry and conservation tests for vertical rigid boulder support.
// Independent references minimise over the full projected mesh.
#ifdef NDEBUG
#undef NDEBUG  // Keep the checks in optimized cross builds too.
#endif
#include "world/rock_support.h"
#include "world/world.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

using namespace tl;

namespace {
constexpr int N=World::HM;
constexpr double inf=std::numeric_limits<double>::infinity();

void close(double actual,double expected,double tolerance=1e-8){
    if(!(std::abs(actual-expected)<=tolerance)){
        std::fprintf(stderr,"Expected %.15g, got %.15g (tolerance %.3g)\n",expected,actual,tolerance);
        std::abort();
    }
}

World level(std::initializer_list<Boulder> stones){
    World w;
    w.heights.resize(N*N);
    w.boulders=stones;
    buildRockSpecs(w);
    return w;
}

struct Mesh {
    std::vector<V3> offsets;
    std::vector<uint32_t> indices;
    explicit Mesh(const RockRec& r){ rockContactMesh(r,offsets,indices); }
    double bottom() const {
        double y=inf;
        for(const auto& v:offsets) y=std::min(y,double(v.y));
        return y;
    }
};

void translate(RockRec& r,double dy){
    r.centerRad.y=float(r.centerRad.y+dy);
    r.pad[0].x=float(r.pad[0].x+dy);
    r.pad[0].y=float(r.pad[0].y+dy);
}

void matchVisible(const World& w,const Mesh& m){
    const auto c=w.rocks.front().centerRad;
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    generateRockMeshData(w,vertices,indices,false);
    assert(indices.size()>=m.indices.size() && vertices.size()>=12*m.offsets.size());
    assert(std::equal(m.indices.begin(),m.indices.end(),indices.begin()));
    for(size_t i=0;i<m.offsets.size();++i){
        const auto& p=m.offsets[i];
        assert(vertices[12*i]==c.x+p.x && vertices[12*i+1]==c.y+p.y && vertices[12*i+2]==c.z+p.z);
    }
}

void pristine(){
    World w;
    w.generate(1337);
    const auto rocks=w.rocks;
    RockSupportSolver solver;
    for(uint32_t i=0;i<w.rocks.size();++i){
        auto support=solver.evaluate(w,i);
        assert(support.valid && support.dropM==0 && support.terrainDropM==0);
        assert(support.workJ==0 && support.onRock<0);
        assert(support.supportM2>0 && support.supportM2<=support.footprintM2);
        close(w.heightAt(support.contact.x,support.contact.z),support.contact.y,2e-5);
    }
    assert(!std::memcmp(w.rocks.data(),rocks.data(),rocks.size()*sizeof(RockRec)));
    std::printf("Unchanged terrain supports %zu pristine rocks\n",w.rocks.size());
}

void excavation(){
    auto w=level({{.5f,.5f,1.83f,.70f,1.42f,.63f,65519u,3}});
    RockSupportSolver solver;
    auto& r=w.rocks[0];
    auto initial=solver.evaluate(w,0);
    assert(initial.valid && initial.dropM==0 && initial.supportM2>0);
    auto embedded=r;
    translate(r,.16);
    auto raised=solver.evaluate(w,0);
    assert(raised.dropM==0 && raised.supportM2<initial.supportM2);
    r=embedded;
    close(solver.evaluate(w,0).supportM2,initial.supportM2,0);
    close(solver.evaluate(w,0).supportM2,initial.supportM2,0);
    // Removing one texel excavates a deep pit under the centre. The rim
    // still supports the ends of the stone.
    w.heights[N*(N/2)+N/2]=-3;
    auto partial=solver.evaluate(w,0);
    assert(partial.valid && partial.dropM==0 && partial.supportM2>0);
    assert(partial.supportM2<initial.supportM2 && partial.footprintM2==initial.footprintM2);
    Mesh m(r);
    matchVisible(w,m);
    std::fill(w.heights.begin(),w.heights.end(),-3.f);
    auto suspended=solver.evaluate(w,0);
    assert(suspended.valid && suspended.dropM>2 && suspended.supportM2==0 && suspended.onRock==-1);
    close(suspended.terrainDropM,3+r.centerRad.y+m.bottom(),3e-7);
    close(suspended.dropM,suspended.terrainDropM);
    close(suspended.workJ,9.81*r.mass.y*suspended.dropM);
    w.isPlanet=true;
    w.site.gravity=9.788;
    auto other=solver.evaluate(w,0);
    close(other.workJ,w.site.gravity*r.mass.y*other.dropM);
    translate(r,-0.37);
    auto mid=solver.evaluate(w,0);
    close(mid.dropM,3.+r.centerRad.y+m.bottom());
    auto saved=r;
    translate(r,-mid.dropM);
    auto landed=solver.evaluate(w,0);
    assert(landed.valid && landed.dropM==0 && landed.workJ==0);
    assert(double(r.centerRad.y)+m.bottom()>=-3.000001);
    // A pristine cache, a moved cache and a retained cache must agree.
    r=saved;
    RockSupportSolver second(std::move(solver));
    close(second.evaluate(w,0).dropM,mid.dropM,0);
    second.clear();
    close(second.evaluate(w,0).dropM,mid.dropM,0);
    close(solver.evaluate(w,0).dropM,mid.dropM,0);
    // Nearby deposition embeds the stone without lifting it.
    w.heights[N*(N/2)+N/2]=4;
    assert(solver.evaluate(w,0).dropM==0 && r.centerRad.y==saved.centerRad.y);
}

// Independent reference for a stone entirely inside one bilinear patch.
// Recover the quadratic gap along every edge at t=0, 1/2, 1 and check
// its stationary point. Include all faces regardless of orientation.
void saddle(){
    auto w=level({{0,0,.31f,.14f,.32f,.31f,24u,1}});
    RockSupportSolver solver;
    auto& r=w.rocks[0];
    r.centerRad.y=5;
    Mesh m(r);
    int interior=0;
    for(int k=1;k<=64;++k){
        const float h00=1.5f*std::cos(k*0.323f),h10=2.3f*std::sin(k*0.713f);
        const float h01=2.7f*std::cos(k*0.413f),h11=1.3f*std::sin(k*0.137f);
        constexpr int a=N*(N/2-1)+N/2-1;
        w.heights[a]=h00; w.heights[a+1]=h10;
        w.heights[a+N]=h01; w.heights[a+N+1]=h11;
        auto height=[&](double x,double z){
            return std::lerp(std::lerp(double(h00),double(h10),x+.5),
                             std::lerp(double(h01),double(h11),x+.5),z+.5);
        };
        double least=inf,endpoints=inf;
        for(size_t i=0;i<m.indices.size();i+=3) for(int j=0;j<3;++j){
            auto p=m.offsets[m.indices[i+j]],q=m.offsets[m.indices[i+(j+1)%3]];
            assert(std::abs(p.x)<.5 && std::abs(p.z)<.5);
            auto gap=[&](double t){
                return 5.+std::lerp(double(p.y),double(q.y),t)
                    -height(std::lerp(double(p.x),double(q.x),t),std::lerp(double(p.z),double(q.z),t));
            };
            double start=gap(0),end=gap(1),half=gap(.5);
            double quadratic=2*(start+end-2*half);
            double linear=end-start-quadratic;
            endpoints=std::min(endpoints,start);
            if(quadratic>0)
                least=std::min(least,gap(std::clamp(-linear/(2*quadratic),0.,1.)));
        }
        if(least<endpoints-1e-5) ++interior;
        auto result=solver.evaluate(w,0);
        assert(result.valid);
        close(result.dropM,std::min(least,endpoints));
        close(result.contact.y,height(result.contact.x,result.contact.z),2e-6);
    }
    std::printf("Bilinear patch, %d/64 interior edge minima\n",interior);
    assert(interior>0);
}

void crater(){
    auto w=level({{0,0,.58f,.46f,.32f,.3f,123u,3}});
    std::fill(w.heights.begin(),w.heights.end(),-3.f);
    auto& r=w.rocks[0];
    RockSupportSolver solver;
    Mesh pristine(r);
    auto initial=solver.evaluate(w,0);
    assert(initial.dropM>0);
    auto bottom=*std::min_element(pristine.offsets.begin(),pristine.offsets.end(),
                                 [](V3 a,V3 b){return a.y<b.y;});
    const auto c=r.centerRad;
    auto hit=fractureRock(w,0,V3{c.x,c.y,c.z}+bottom,240);
    assert(hit.massKg>0 && r.pad[0].z==1);
    Mesh scar(r);
    assert(scar.indices.size()>pristine.indices.size());
    matchVisible(w,scar);
    auto after=solver.evaluate(w,0);
    assert(after.valid && after.dropM!=initial.dropM);
    close(after.dropM,double(r.centerRad.y)+scar.bottom()+3.);
    close(after.workJ,after.dropM*9.81*r.mass.y);
    // The cached crater must follow horizontal relocation and rotation.
    r.centerRad.x=511.85f;
    r.centerRad.z=-511.6f;
    r.radiiRot.w+=.8f;
    w.heights[N-1]=-1;
    close(solver.evaluate(w,0).dropM,RockSupportSolver{}.evaluate(w,0).dropM,0);
    assert(solver.evaluate(w,0).dropM<after.dropM);
    matchVisible(w,Mesh(r));
    // Changing only the display subdivision preserves the material
    // record while selecting the same triangles in both paths.
    w.boulders[0].subdiv=4;
    auto effective=r;
    effective.ident.w=4;
    Mesh refined(effective);
    matchVisible(w,refined);
    w.heights[N-1]=-3;
    close(solver.evaluate(w,0).dropM,double(r.centerRad.y)+refined.bottom()+3.);
}

struct Point { double x,y,z; };
struct Triangle { Point p[3]; };
std::vector<Triangle> triangles(const RockRec& r){
    Mesh m(r);
    std::vector<Triangle> result(m.indices.size()/3);
    auto c=r.centerRad;
    for(size_t i=0;i<m.indices.size();++i){
        auto v=m.offsets[m.indices[i]];
        result[i/3].p[i%3]={c.x+v.x,double(c.y)+v.y,c.z+v.z};
    }
    return result;
}

// Möller–Trumbore with a vertical ray. A projected vertex can be
// arbitrarily far above or below the triangle containing it.
double rayY(const Triangle& t,Point p){
    auto a=t.p[0],b=t.p[1],c=t.p[2];
    double det=(b.x-a.x)*(c.z-a.z)-(b.z-a.z)*(c.x-a.x);
    if(det==0) return inf;
    double u=((p.x-a.x)*(c.z-a.z)-(p.z-a.z)*(c.x-a.x))/det;
    double v=((b.x-a.x)*(p.z-a.z)-(b.z-a.z)*(p.x-a.x))/det;
    if(u<0 || v<0 || u+v>1) return inf;
    return a.y+u*(b.y-a.y)+v*(c.y-a.y);
}

void ridge(){
    auto w=level({{.23f,.17f,3.f,.64f,3.2f,.55f,366u,0}});
    auto& rock=w.rocks.front();
    rock.centerRad.y=3;
    // One intact texel under a large face. None of its mesh vertices
    // need be on the terrain peak for that peak to halt a drop.
    std::fill(w.heights.begin(),w.heights.end(),-3.f);
    w.heights[N*(N/2)+N/2]=1;
    double expected=inf;
    for(auto& t:triangles(rock))
        expected=std::min(expected,rayY(t,{.5,0,.5})-1);
    auto result=RockSupportSolver{}.evaluate(w,0);
    assert(result.valid && expected>0);
    close(result.terrainDropM,expected);
    close(result.contact.x,.5);
    close(result.contact.y,1);
    close(result.contact.z,.5);
}

// Brute force all triangle pairs. Enumerating every contained vertex
// and projected edge crossing gives an independent reference without
// clipping, winding tests, a spatial index or a fixed sample pattern.
double pairGap(const RockRec& above,const RockRec& below,double& vertexGap){
    double best=inf;
    vertexGap=inf;
    auto upper=triangles(above),lower=triangles(below);
    for(auto& a:upper) for(auto& b:lower) {
        for(auto p:a.p) {
            double y=rayY(b,p);
            if(y!=inf) vertexGap=std::min(vertexGap,p.y-y);
        }
        for(auto p:b.p) vertexGap=std::min(vertexGap,rayY(a,p)-p.y);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j){
            auto p=a.p[i],q=a.p[(i+1)%3],r=b.p[j],s=b.p[(j+1)%3];
            double dx=q.x-p.x,dz=q.z-p.z,ex=s.x-r.x,ez=s.z-r.z;
            double det=dx*ez-dz*ex;
            if(det==0) continue;
            double u=((r.x-p.x)*ez-(r.z-p.z)*ex)/det;
            double v=((r.x-p.x)*dz-(r.z-p.z)*dx)/det;
            if(u>=0 && u<=1 && v>=0 && v<=1)
                best=std::min(best,std::lerp(p.y,q.y,u)-std::lerp(r.y,s.y,v));
        }
    }
    return std::min(vertexGap,best);
}

void neighbours(){
    auto w=level({{0,0,.7f,.6f,.63f,.4f,72u,1},{0,0,.75f,.56f,.79f,.8f,154u,1}});
    auto& above=w.rocks[0];
    auto& below=w.rocks[1];
    above.centerRad.y=4;
    below.centerRad.y=1;
    RockSupportSolver solver;
    int crossings=0,contacts=0;
    for(int k=0;k<36;++k){
        below.radiiRot.w=.25f*k;
        below.centerRad.x=.044f*k;
        below.centerRad.z=.24f*std::sin(.41f*k);
        double vertexGap;
        double gap=pairGap(above,below,vertexGap);
        auto result=solver.evaluate(w,0);
        assert(result.valid && result.terrainDropM>0);
        // The upper rock cannot arrest the lower one's fall.
        auto lower=solver.evaluate(w,1);
        assert(lower.valid && lower.dropM==lower.terrainDropM && lower.onRock==-1 && lower.dropM>0);
        if(gap==inf){
            assert(result.onRock==-1 && result.dropM==result.terrainDropM);
            continue;
        }
        ++contacts;
        if(gap<vertexGap-1.e-5) ++crossings;
        assert(result.onRock==1 && result.dropM>0 && result.dropM<result.terrainDropM);
        close(result.dropM,gap);
        auto saved=above;
        translate(above,-result.dropM);
        auto rest=solver.evaluate(w,0);
        assert(rest.onRock==1 && rest.dropM==0 && rest.terrainDropM>0);
        close(pairGap(above,below,vertexGap),0,3e-7);
        assert(solver.evaluate(w,1).dropM==lower.terrainDropM);
        translate(below,-.125);
        close(solver.evaluate(w,0).dropM,.125,3e-7);
        translate(below,.125);
        above=saved;
    }
    std::printf("Rock pairs, %d edge crossings among %d contacts\n",crossings,contacts);
    assert(crossings>0 && contacts>0 && contacts<36);
    // Several rock tops in the path. Select the nearest first.
    below.centerRad.x=below.centerRad.z=0;
    w.rocks.push_back(w.rocks[1]);
    translate(w.rocks[2],1.5);
    assert(solver.evaluate(w,0).onRock==2);
    w.rocks[2].centerRad.x=100;
    assert(solver.evaluate(w,0).onRock==1);
    // A newly fractured supporting face invalidates cached intersections
    // even though neither centre moves.
    auto before=solver.evaluate(w,0);
    auto hit=fractureRock(w,1,before.contact,240);
    assert(hit.massKg>0);
    auto after=solver.evaluate(w,0);
    assert(after.valid && after.onRock==1 && before.dropM!=after.dropM);
    double vertexGap;
    close(after.dropM,pairGap(w.rocks[0],w.rocks[1],vertexGap));
}

void invalidInputs(){
    auto w=level({{0,0,.7f,.56f,.8f,.4f,72u,1}});
    RockSupportSolver solver;
    auto& r=w.rocks[0];
    r.centerRad.y=1;
    const auto saved=r;
    auto checkInvalid=[&]{
        assert(!solver.evaluate(w,0).valid);
        r=saved;
        assert(solver.evaluate(w,0).valid);
    };
    constexpr auto nan=std::numeric_limits<float>::quiet_NaN();
    assert(!solver.evaluate(w,1).valid);
    r.centerRad.y=nan; checkInvalid();
    r.radiiRot.x=0; checkInvalid();
    r.ident.w=50; checkInvalid();
    r.mass.y=-1; checkInvalid();
    r.strata.z=1.e20f; checkInvalid();
    r.clast.x=nan; checkInvalid();
    r.joints[2].w=-1; checkInvalid();
    r.pad[0].z=16; checkInvalid();
    r.pad[0].z=1; r.pad[1].w=nan; checkInvalid();
    w.isPlanet=true;
    w.site.gravity=nan;
    assert(!solver.evaluate(w,0).valid);
    w.site.gravity=0;
    assert(solver.evaluate(w,0).valid && solver.evaluate(w,0).workJ==0);
    w.heights[N*(N/2)+N/2]=nan;
    assert(!solver.evaluate(w,0).valid);
    w.heights[N*(N/2)+N/2]=0;
    assert(solver.evaluate(w,0).valid);
    w.heights.pop_back();
    assert(!solver.evaluate(w,0).valid);
}
} // namespace

int main(){
    pristine();
    excavation();
    saddle();
    crater();
    ridge();
    neighbours();
    invalidInputs();
    std::puts("Rock support geometry passed");
}
