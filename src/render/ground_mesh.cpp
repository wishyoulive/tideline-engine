#include "render/ground_mesh.h"
#include <algorithm>
#include <cmath>

namespace tl {
namespace {
constexpr V3 up={0,1,0};
constexpr float goldenAngle=2.39996323f;

struct Shoot {
    V3 direction, side, start;
    float height,reach,bow,width,twist,seed,part;

    // The blade leans away from its neighbours. A high bow makes a
    // downward-pointing tip even when the leaf base grows upright.
    V3 position(float t) const {
        return start+direction*(reach*t*(.24f+.76f*t))+
            side*(twist*reach*.24f*t*t)+up*(height*t+bow*t*(1-t));
    }

    void emit(GroundMesh& out,unsigned steps,bool fold,float widthGain) const {
        uint32_t prev=0;
        const int columns=fold ? 3 : 2;
        for(unsigned row=0;row<=steps;++row){
            float t=float(row)/steps;
            V3 mid=position(t);
            V3 along=normalize(direction*(reach*(.24f+1.52f*t))+
                     side*(.48f*twist*reach*t)+up*(height+bow*(1-2*t)));
            V3 across=normalize(cross(along,cross(side,along)));
            V3 upper=normalize(cross(across,along));
            if(upper.y<0) upper=upper*(-1);
            float rotation=twist*t*(.8f+.5f*t);
            V3 tangent=across*std::cos(rotation)+upper*std::sin(rotation);
            V3 normal=upper*std::cos(rotation)-across*std::sin(rotation);
            float taper=part<.5f ? (1-t*t)*(.66f+.58f*t)
                : .06f+.94f*std::sin(PI*std::pow(t,1.25f));
            float half=width*widthGain*taper*.5f;
            uint32_t first=uint32_t(out.vertices.size());
            if(row==steps){
                out.vertices.push_back({mid,normal,.5f,1,seed,part});
                for(int k=1;k<columns;++k) out.indices.insert(out.indices.end(),
                    {prev+uint32_t(k)-1,prev+uint32_t(k),first});
                break;
            }
            for(int k=0;k<columns;++k){
                float u=float(k)/(columns-1);
                float span=2*u-1;
                float curl=part<.5f ? .33f : -.24f;
                V3 n=normalize(normal-tangent*(span*curl));
                V3 p=mid+tangent*(span*half);
                if(fold) p+=normal*(half*curl*std::abs(span));
                out.vertices.push_back({p,n,u,t,seed,part});
                if(row && k){
                    uint32_t a=prev+k-1,b=first+k-1;
                    out.indices.insert(out.indices.end(),{a,a+1,b,b,a+1,b+1});
                }
            }
            prev=first;
        }
    }
};
} // namespace

GroundMesh groundMesh(unsigned kind,unsigned level){
    level=std::min(level,2u);
    kind=std::min(kind,2u);
    // Keep the same dominant blades at all resolutions. Widen the
    // remainder to preserve projected area after individual blades merge.
    constexpr unsigned number[3][3]={{17,10,6},{9,7,5},{4,3,2}};
    constexpr unsigned subdivisions[3][3]={{5,3,1},{6,3,2},{4,2,2}};
    constexpr float gain[3][3]={{1,1.53f,4.3f},{1,1.25f,1.9f},{1,1.25f,1.8f}};
    GroundMesh mesh;
    RNG rng(0xde2c001e081f00ull+kind);
    for(unsigned k=0;k<number[kind][level];++k){
        float a=goldenAngle*k+rng.range(-.42f,.42f);
        V3 d{std::sin(a),0,std::cos(a)},side{d.z,0,-d.x};
        float lean=rng.f(),seed=rng.f(),twist=rng.range(-.75f,.75f);
        Shoot shoot{};
        shoot.seed=seed;
        shoot.part=float(kind);
        shoot.direction=d;
        shoot.side=side;
        shoot.twist=twist;
        if(kind==0){
            float r=.04f+.122f*lean;
            shoot.start=d*r;
            shoot.height=k==0 ? 1 : rng.range(.71f,.99f)*(1-.61f*lean);
            shoot.reach=.071f+lean*.366f;
            shoot.bow=rng.range(.17f,.53f)+lean*.45f;
            shoot.width=rng.range(.017f,.035f);
        }else if(kind==1){
            shoot.start=d*.008f;
            shoot.height=k==0 ? 1 : rng.range(.73f,1.f)*(1-.64f*lean);
            shoot.reach=.15f+.33f*lean;
            shoot.bow=.25f+.52f*lean;
            shoot.width=rng.range(.105f,.19f);
            shoot.twist*=.52f;
        }else{
            shoot.start=d*(-.23f)+side*rng.range(-.19f,.19f);
            shoot.reach=rng.range(.42f,.65f);
            shoot.height=rng.range(.09f,.46f);
            shoot.bow=rng.range(.61f,1.45f);
            shoot.width=rng.range(.063f,.17f);
            shoot.twist*=.28f;
        }
        shoot.emit(mesh,subdivisions[kind][level],level==0,gain[kind][level]);
    }
    return mesh;
}
} // namespace tl
