#include "world/ground_cover.h"
#include "world/surface_river.h"
#include "world/world.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace tl {
namespace {
using phys::Vec3;
constexpr int tileSize=GroundCoverField::tileSize;
constexpr int tiles=World::HM/tileSize;
constexpr float tau=6.28318530718f;
constexpr double pitch=2, halo=2.2, climatePitch=1000;
constexpr int slots=40;

float unit(float x) { return std::clamp(x,0.f,1.f); }
float ramp(float lo,float hi,float x) {
    float t=unit((x-lo)/(hi-lo));
    return t*t*(3-2*t);
}
float draw(uint32_t key) { return float(hash32(key)>>8)*0x1p-24f; }
int bin(int x,int z) { return (z+tiles/2)*tiles+x+tiles/2; }
int cell(double p) { return int(std::floor(p/climatePitch)); }

// Keep the one-cell apron used by the root height and all four normal
// samples in a contiguous block. Match World::heightAt's texel-centre
// rounding before subtracting the integer tile offset.
struct Terrain {
    static_assert(World::HM_SPAN==World::HM && World::HM_MIN==-World::HM/2);
    static constexpr int size=tileSize+2;
    float h[size][size], high=.12f;
    int baseX,baseZ;
    Terrain(const World& w,int x0,int z0):baseX(x0+World::HM/2-1),baseZ(z0+World::HM/2-1) {
        for(int z=0;z<size;++z) {
            int row=std::clamp(baseZ+z,0,World::HM-1)*World::HM;
            for(int x=0;x<size;++x) {
                h[z][x]=w.heights[row+std::clamp(baseX+x,0,World::HM-1)];
                high=std::max(high,h[z][x]);
            }
        }
    }
    float height(float x,float z) const {
        float u=x-World::HM_MIN-.5f-baseX,v=z-World::HM_MIN-.5f-baseZ;
        int i=int(u),j=int(v);
        return mixf(mixf(h[j][i],h[j][i+1],u-i),
                    mixf(h[j+1][i],h[j+1][i+1],u-i),v-j);
    }
    V3 normal(float x,float z) const {
        constexpr float e=.35f;
        return normalize({-(height(x+e,z)-height(x-e,z)),2*e,-(height(x,z+e)-height(x,z-e))});
    }
};

// A 24-bit permutation preserves distinct wind seeds in a 128 m window.
// Actual germination and shape decisions use the full world coordinates.
float windSeed(int i,int j,int k,int slot,uint32_t seed) {
    uint32_t pos=(((uint32_t(i)&63)<<18)|((uint32_t(j)&63)<<12)|
                  ((uint32_t(k)&63)<<6)|uint32_t(slot));
    pos^=seed&0xffffff;
    pos=((pos^(pos>>11))*0x7feb352du)&0xffffff;
    pos=((pos^(pos>>13))*0x846ca68bu)&0xffffff;
    return float(pos^(pos>>11))*0x1p-24f;
}

// Rotate, stretch and perturb this equal-area disk separately at each
// patch. Only the roots belong to a tile. Patches can grow across its edges.
struct Offset { float x,z; };
const auto disk=[] {
    std::array<Offset,slots> points;
    for(int i=0;i<slots;++i) {
        float r=std::sqrt((i+.5f)/slots), a=i*2.39996323f;
        points[i]={r*std::cos(a),r*std::sin(a)};
    }
    return points;
}();

// Intersect a jittered cubic lattice with a two metre shell around
// WGS84. Solve the local tangent slab along its dominant normal component.
// Over the height map the surface departs from that plane by < 6 cm.
template<class F> void patches(Vec3 center,Vec3 up,bool globe,F visit) {
    constexpr double reach=tileSize*.707107+halo+1.1;
    if(!globe) {
        for(int z=int(std::floor((center.z-reach)/pitch));z<=(center.z+reach)/pitch;++z)
            for(int x=int(std::floor((center.x-reach)/pitch));x<=(center.x+reach)/pitch;++x)
                visit(x,0,z);
        return;
    }
    double c[]{center.x,center.y,center.z}, n[]{up.x,up.y,up.z};
    int axis=0;
    for(int d=1;d<3;++d) if(std::abs(n[d])>std::abs(n[axis])) axis=d;
    const int u=(axis+1)%3,v=(axis+2)%3;
    double span=(1.06+pitch*.5*(std::abs(up.x)+std::abs(up.y)+std::abs(up.z)))/
                (pitch*std::abs(n[axis]));
    int p[3];
    for(int j=int(std::floor((c[v]-reach)/pitch));j<=(c[v]+reach)/pitch;++j) {
        p[v]=j;
        for(int i=int(std::floor((c[u]-reach)/pitch));i<=(c[u]+reach)/pitch;++i) {
            p[u]=i;
            double dot=((i+.5)*pitch-c[u])*n[u]+((j+.5)*pitch-c[v])*n[v];
            double a=(c[axis]-dot/n[axis])/pitch-.5;
            for(int k=int(std::ceil(a-span));k<=a+span;++k) {
                p[axis]=k;
                visit(p[0],p[1],p[2]);
            }
        }
    }
}
} // namespace

void GroundCoverField::reset(const World& w,std::span<const GroundCrown> crowns) {
    cover.clear();
    heads.assign(tiles*tiles,-1);
    if(w.heights.size()!=size_t(World::HM)*World::HM) { climates.clear(); return; }
    SurfaceFrame f;
    globe=w.chartFrame(f);
    const auto* planet=w.planet();
    const auto key=phys::splitmix64(w.seed^0xf9851e3aaf72c019ull);
    bool cached=globe && planet && seed==key && cachedRegion==w.planetSector && !climates.empty();
    if(!cached) climates.clear();
    cachedRegion=globe && planet ? w.planetSector : 0;
    seed=key;
    if(globe) {
        const auto basis=phys::localFrameAt(f.origin.latDeg,f.origin.lonDeg);
        double a=f.zBearingDeg*phys::wgs84::deg;
        origin=basis.originEcef;
        ex=basis.east*std::cos(a)-basis.north*std::sin(a);
        ez=basis.north*std::cos(a)+basis.east*std::sin(a);
        up=basis.up;
    } else {
        if(w.isPlanet && !regionKeyValid(w.planetSector,false)) return;
        origin={w.isPlanet?w.planetSector*double(World::sectorWidth):0,1,0};
        ex={1,0,0};
        ez={0,0,1};
        up={0,1,0};
    }

    // Climate and soil are expensive. Cache the kilometre cells touched by
    // the whole chart so neighbouring charts evaluate a patch identically.
    if(globe && planet && !cached) {
        auto extent=[](double a,double b){ return (World::HM_SPAN*.5+halo)*(std::abs(a)+std::abs(b))+.1; };
        double x=extent(ex.x,ez.x),y=extent(ex.y,ez.y),z=extent(ex.z,ez.z);
        for(int k=cell(origin.z-z);k<=cell(origin.z+z);++k)
            for(int j=cell(origin.y-y);j<=cell(origin.y+y);++j)
                for(int i=cell(origin.x-x);i<=cell(origin.x+x);++i) {
                    Vec3 delta=Vec3{i+.5,j+.5,k+.5}*climatePitch-origin;
                    double span=.5*climatePitch*(std::abs(up.x)+std::abs(up.y)+std::abs(up.z));
                    if(std::abs(dot(delta,up))>span+.1) continue;
                    auto u=phys::normalized({i+.5,j+.5,k+.5});
                    auto c=planet->climateSummary(u);
                    auto s=planet->soilAt(u);
                    float summer=float(*std::max_element(c.monthlyTempC,c.monthlyTempC+12));
                    float store=ramp(.01f,.15f,float(s.depthM*(s.fieldCapacity-s.wiltingPoint)));
                    float soil=ramp(.015f,.18f,float(s.depthM))*(.78f+.22f*store);
                    float rain=float(c.annualPrecipM), arid=float(c.aridityIndex);
                    float water=std::sqrt(ramp(.015f,.56f,rain)*ramp(.055f,.54f,arid));
                    float forest=ramp(.45f,1.5f,rain)*ramp(.48f,1.25f,arid)*ramp(9,14,summer);
                    climates.push_back({i,j,k,summer,float(c.elevationM),soil,water,forest,float(s.sandFrac)});
                }
    } else if(w.isPlanet && !cached) {
        float rain=float(w.site.annualRainM);
        climates.push_back({0,0,0,float(w.site.annualTempC)+7,0,1,ramp(.025f,.63f,rain),
                            ramp(.5f,1.4f,rain),float(w.site.sandFraction)});
    } else if(!w.isPlanet) {
        // Reference island has a warm maritime climate and sandy hinterland.
        climates.push_back({0,0,0,25,0,.92f,.88f,.58f,.72f});
    }

    // Index only the disks overlapping a tile. Shade is a maximum rather
    // than a sum so caller order and duplicated promotion sites do not matter.
    cover.reserve(crowns.size()*3+w.rocks.size()+w.clasts.size());
    auto add=[&](float x,float z,float block,float shade) {
        float r=std::max(block,shade);
        if(!std::isfinite(x+z+r) || !(r>0) ||
           std::abs(x)>-World::HM_MIN+r || std::abs(z)>-World::HM_MIN+r) return;
        auto edge=[](float p) {
            return int(std::floor(std::clamp(p/tileSize,-tiles*.5f,tiles*.5f-1)));
        };
        for(int j=edge(z-r);j<=edge(z+r);++j)
            for(int i=edge(x-r);i<=edge(x+r);++i) {
                auto& head=heads[bin(i,j)];
                cover.push_back({x,z,block*block,shade*shade,head});
                head=int(cover.size())-1;
            }
    };
    for(const auto& c:crowns)
        if(c.radius>0 && std::isfinite(c.radius))
            add(c.x,c.z,std::clamp(.12f*c.radius,.16f,.30f),std::min(c.radius,8.f));
    for(const auto& r:w.rocks)
        add(r.centerRad.x,r.centerRad.z,1.6f*std::max(r.radiiRot.x,r.radiiRot.z)+.09f,0);
    if(w.rocks.empty()) for(const auto& b:w.boulders)
        add(b.x,b.z,1.6f*std::max(b.rx,b.rz)+.09f,0);
    for(const auto& c:w.clasts) add(c.center.x,c.center.z,c.radius+.05f,0);
}

void GroundCoverField::tile(const World& w,int tx,int tz,std::vector<GroundTuft>& out,float density) const {
    out.clear();
    if(climates.empty() || !(density>0 && std::isfinite(density)) ||
       tx< -tiles/2 || tx>=tiles/2 || tz< -tiles/2 || tz>=tiles/2 ||
       w.heights.size()!=size_t(World::HM)*World::HM) return;
    density=std::min(1.f,density);
    const int x0=tx*tileSize,z0=tz*tileSize;
    // Bilinear heights cannot exceed the highest corner in this small
    // rectangle. Reject open water before enumerating any roots.
    const Terrain terrain(w,x0,z0);
    if(terrain.high<=.12f) return;
    const auto* rivers=w.rivers();
    const bool material=w.matTex.size()==size_t(SHORE_NX)*SHORE_NZ*4;
    const int head=heads[bin(tx,tz)];
    const Vec3 center=origin+ex*(x0+tileSize*.5)+ez*(z0+tileSize*.5);
    patches(center,up,globe,[&](int i,int j,int k) {
        const uint64_t key=phys::hash3i(i,j,k,seed);
        auto jitter=[&](int n){ return phys::hashToUnit(phys::splitmix64(key+n)); };
        Vec3 p{(i+jitter(0))*pitch,globe?(j+jitter(1))*pitch:1,(k+jitter(2))*pitch};
        if(globe) {
            double r=std::sqrt(p.x*p.x+p.y*p.y+p.z*p.z/(1-phys::wgs84::e2));
            if(std::abs(r-phys::wgs84::a)>=1) return;
            p=p*(phys::wgs84::a/r);
        }
        const double cx=dot(p-origin,ex),cz=dot(p-origin,ez);
        if(cx<x0-halo || cx>x0+tileSize+halo || cz<z0-halo || cz>z0+tileSize+halo) return;
        const Climate* climate=&climates.front();
        if(climates.size()>1) {
            int u=cell(p.x),v=cell(p.y),t=cell(p.z);
            for(const auto& c:climates)
                if(c.i==u && c.j==v && c.k==t) { climate=&c; break; }
        }
        const auto& site=*climate;
        const float available=(rivers || w.riverMode()) ? 1.f : site.water;
        if(!(site.soil>0 && available>0)) return;
        // Fix the patch axis in the local tangent at the germination
        // site. Rotating or rebasing a chart then preserves its shape.
        float angle=tau*float(jitter(3));
        if(globe) {
            Vec3 normal=phys::normalized({p.x,p.y,p.z/(1-phys::wgs84::e2)});
            Vec3 axis=normalized(cross(normal,std::abs(normal.z)<.85?Vec3{0,0,1}:Vec3{1,0,0}));
            angle+=float(std::atan2(dot(axis,ex),dot(axis,ez)));
            if(angle<0) angle+=tau;
            if(angle>=tau) angle-=tau;
        }
        const float c=std::cos(angle),s=std::sin(angle);
        const float major=1.14f+.70f*float(jitter(4)),minor=major*(.54f+.41f*float(jitter(5)));
        const float patch=unit(.5f+float(phys::gradientNoise3D(p*(1./7),seed+1)));
        const float abundance=unit((.70f+.55f*float(jitter(6)))*(.40f+.65f*ramp(.12f,.82f,patch)));
        const float growth=density*site.soil*available*abundance;
        const uint32_t group=uint32_t(key)^uint32_t(key>>32);
        for(int index=0;index<slots;++index) {
            const uint32_t id=hash32(group+index);
            const float rank=draw(id);
            if(rank>=growth) continue;
            const float a=minor*(disk[index].x+.15f*(draw(id+1)-.5f));
            const float b=major*(disk[index].z+.15f*(draw(id+2)-.5f));
            const float x=float(cx+(c*a+s*b)),z=float(cz+(c*b-s*a));
            if(x<x0 || z<z0 || x>=x0+tileSize || z>=z0+tileSize) continue;
            const float y=terrain.height(x,z);
            if(!(y>.12f && std::isfinite(y))) continue;
            float summer=site.summer-.0065f*(y-site.elevation);
            float warmth=ramp(.5f,10,summer)*(1-ramp(36,50,summer));
            float inland=ramp(1.1f,3.4f,y);
            float shelter=ramp(.12f,.62f,y)*(.08f+.17f*ramp(.34f,1.35f,y)+.75f*inland);
            float chance=growth*warmth*shelter;
            if(rank>=chance) continue;
            int mat=material?w.materialIndexAt(x,z):MAT_SAND;
            if(mat>=MAT_SANDSTONE) continue;
            if(mat==MAT_GRAVEL) chance*=.28f;
            float shade=.27f*site.forest*inland*(.5f+patch);
            bool blocked=false;
            for(int h=head;h>=0;h=cover[h].next) {
                const auto& v=cover[h];
                float d2=(v.x-x)*(v.x-x)+(v.z-z)*(v.z-z);
                if(d2<v.blocked2) { blocked=true; break; }
                if(d2<v.canopy2) shade=std::max(shade,1-ramp(.08f,1,d2/v.canopy2));
            }
            chance*=unit(.79f+.1f*site.forest+.21f*shade);
            if(blocked || rank>=chance) continue;
            const auto normal=terrain.normal(x,z);
            if(!(normal.y>.91f)) continue;
            float bank=0;
            if(rivers) {
                auto q=rivers->sample(x,z);
                if(q.cell>=0) {
                    if(q.bankM<.12 || y<=q.stageM) continue;
                    bank=1-ramp(.12f,3,float(q.bankM));
                }
            } else if(w.riverMode()) {
                const auto& r=w.site.river;
                const double d=std::abs(x-r.centerX(z))-.5*r.widthAt(z);
                if(d<.12) continue;
                bank=1-ramp(.12f,3,float(d));
            }
            // Allow a narrow riparian strip even in a dry inland climate.
            if(rank*available>=chance*unit(site.water+.8f*bank)) continue;
            float moisture=unit(.13f+.54f*site.water+.16f*shade+.38f*bank-.15f*site.sand
                                -.19f*(1-inland)+.18f*(patch-.5f)+.12f*(draw(id+3)-.5f));
            const float litter=.04f+.26f*shade+.18f*(1-moisture)+.54f*(1-ramp(.2f,.7f,y));
            const float herb=.32f*moisture*(.55f+.45f*inland);
            float roll=draw(id+4),kind=roll<litter?2.f:roll<litter+herb?1.f:0.f;
            float scale=.68f+.54f*draw(id+5)+.18f*patch;
            float height=kind==2?.017f:kind==1?.08f+.09f*moisture:.095f+.18f*moisture;
            float width=kind==2?.15f:kind==1?.21f:.18f;
            float yaw=angle+tau*draw(id+7);
            if(yaw>=tau) yaw-=tau;
            out.push_back({x,y,z,yaw,scale*height,scale*width*(.7f+.6f*draw(id+6)),
                kind,windSeed(i,j,k,index,uint32_t(seed)),normal.x,normal.z,moisture,shade});
        }
    });
}

} // namespace tl
