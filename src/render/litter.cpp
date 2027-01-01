#include "render/litter.h"
#include "core/math.h"
#include "world/world.h"
#include <cmath>

namespace tl {
namespace {
constexpr int N=LitterMap::size;
constexpr int wrap(int x,int y){ return (x&(N-1))+N*(y&(N-1)); }
uint8_t quantize(float value){ return uint8_t(std::clamp(value*255+.5f,0.f,255.f)); }

// A fallen needle, twig or folded leaf. Rasterise along the axis at
// half-pixel spacing, keeping both pigment and the topmost height. Pixel
// lengths correspond to ~2 mm. Periodicity includes height derivatives.
struct Duff {
    struct Flake { float height=0, pigment=0; };
    std::vector<Flake> field;
    RNG rng;
    explicit Duff(uint32_t seed):field(N*N),rng(0xC3A451559F0CULL^seed){}
    void scatter(int n,bool leaf,bool twig){
        for(int item=0;item<n;++item){
            const float x=rng.range(0,N),y=rng.range(0,N),angle=rng.range(0,TAU);
            float dx=std::cos(angle),dy=std::sin(angle);
            float len=twig?rng.range(22,85):leaf?rng.range(11,36):rng.range(7,37);
            float radius=leaf?len*rng.range(.15f,.34f):twig?rng.range(.7f,2.1f):rng.range(.38f,.75f);
            float curvature=rng.range(-.10f,.10f)*len;
            float pigment=twig?rng.range(.075f,.31f):leaf?rng.range(.25f,.91f):rng.range(.22f,.77f);
            float h=rng.range(.09f,.6f);
            const int steps=int(std::ceil(len*1.5f));
            for(int j=0;j<=steps;++j){
                float t=float(j)/steps,mid=4*t*(1-t);
                float width=.15f+radius*(leaf?mid:1-.32f*t);
                float arc=mid*curvature;
                float x0=x+dx*len*t-dy*arc,y0=y+dy*len*t+dx*arc;
                for(int k=-int(width);k<=int(width);++k){
                    float f=std::abs(float(k)/width);
                    auto& a=field[wrap(int(x0+.5f-dy*k+N),int(y0+.5f+dx*k+N))];
                    float ridge=leaf ? mid*(.33f+.47f*f+.17f*(k==0)) :
                        (.37f+(twig?.79f:.16f))*(1.-.69f*f*f);
                    float top=h+ridge;
                    if(top>a.height) a={top,pigment*(1-.28f*f)+.08f*(k==0)};
                }
            }
        }
    }
};
} // namespace

void LitterMap::build(std::span<const GroundCrown> crowns,uint32_t seed){
    static_assert(World::HM_SPAN==size);
    size_t total=0;
    for(int i=0;i<levels;++i){
        offset[i]=total;
        total+=size_t(size>>i)*(size>>i);
    }
    pixels.assign(total,{});
    // Deposition decays with squared distance. Each root adds to the
    // fraction already covered, independent of ground draw distance.
    for(auto c:crowns){
        if(!std::isfinite(c.x+c.z+c.radius) || c.radius<=0) continue;
        const float r=std::clamp(c.radius*2.9f,2.f,12.f);
        const float x=c.x-World::HM_MIN-.5f,z=c.z-World::HM_MIN-.5f;
        if(x<-r || z<-r || x>N+r || z>N+r) continue;
        const int left=std::max(0,int(x-r)),right=std::min(N-1,int(x+r));
        const int top=std::max(0,int(z-r)),bottom=std::min(N-1,int(z+r));
        const float inv=1/(r*r);
        for(int j=top;j<=bottom;++j) for(int i=left;i<=right;++i){
            float fall=1-((i-x)*(i-x)+(j-z)*(j-z))*inv;
            if(fall<=0) continue;
            auto& density=pixels[j*N+i][0];
            density+=uint8_t((255-density)*fall*fall*.96f+.5f);
        }
    }
    Duff material(seed);
    material.scatter(7800,false,false);
    material.scatter(610,true,false);
    material.scatter(480,false,true);
    const auto& d=material.field;
    for(int y=0;y<N;++y) for(int x=0;x<N;++x){
        auto& p=pixels[y*N+x];
        float dx=d[wrap(x-1,y)].height-d[wrap(x+1,y)].height;
        float dy=d[wrap(x,y-1)].height-d[wrap(x,y+1)].height;
        p[1]=quantize(.5f+.24f*dx);
        p[2]=quantize(.5f+.24f*dy);
        p[3]=quantize(d[y*N+x].pigment);
    }
    for(int level=1;level<levels;++level){
        const int width=size>>level;
        const auto* prev=pixels.data()+offset[level-1];
        for(int j=0;j<width;++j) for(int i=0;i<width;++i){
            const auto* a=prev+4*width*j+2*i;
            auto& p=pixels[offset[level]+j*width+i];
            for(int c=0;c<4;++c)
                p[c]=uint8_t((a[0][c]+a[1][c]+a[2*width][c]+a[2*width+1][c]+2)/4);
        }
    }
}
} // namespace tl
