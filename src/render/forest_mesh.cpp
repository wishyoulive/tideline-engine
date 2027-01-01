#include "render/forest_mesh.h"
#include "core/math.h"
#include "physics/engine/tree_form.h"
#include <array>
#include <utility>

namespace tl {
namespace {
constexpr V3 up{0,1,0};
namespace tree=phys::fol::tree;
constexpr float goldenAngle=float(tree::goldenAngle);

V3 radial(float angle) { return {std::cos(angle),0,std::sin(angle)}; }
V3 pos(const ForestVertex& v) { return {v.x,v.y,v.z}; }
V3 normal(const ForestVertex& v) { return {v.nx,v.ny,v.nz}; }

struct Mesh {
    ForestMesh out;
    float kind=0,seed=0;

    uint32_t vertex(V3 p,V3 n,float u,float v,float shade,float flex=0) {
        n=normalize(n);
        out.vertices.push_back({p.x,p.y,p.z,n.x,n.y,n.z,u,v,kind,shade,flex,seed});
        return uint32_t(out.vertices.size()-1);
    }
    void tri(uint32_t a,uint32_t b,uint32_t c) {
        // Paired pinnae and sprays roll to opposite sides of their shafts.
        // Keep geometric winding consistent with the optical upper surface.
        auto& v=out.vertices;
        V3 area=cross(pos(v[b])-pos(v[a]),pos(v[c])-pos(v[a]));
        if(dot(area,normal(v[a])+normal(v[b])+normal(v[c]))<0) std::swap(b,c);
        out.indices.insert(out.indices.end(),{a,b,c});
    }
    void quad(uint32_t a,uint32_t b) {
        tri(a,a+1,b);
        tri(b,a+1,b+1);
    }

    // A row of a folded spray, connected either to a point or another
    // row. The centre vertex preserves the ridge all the way to the tip.
    uint32_t fold(uint32_t prev,V3 centre,V3 side,V3 n,float fall,
                  float v,float shade,float flex,bool first) {
        V3 across=normalize(side);
        auto row=vertex(centre-side-n*fall,n-across*0.53f,0,v,shade,flex);
        vertex(centre,n,0.5f,v,shade*0.87f,flex);
        vertex(centre+side-n*fall,n+across*0.53f,1,v,shade,flex);
        if(first) {
            tri(prev,row,row+1);
            tri(prev,row+1,row+2);
        } else {
            quad(prev,row);
            quad(prev+1,row+1);
        }
        return row;
    }
    void tip(uint32_t row,V3 p,V3 n,float shade,float flex) {
        auto end=vertex(p,n,0.5f,1,shade,flex);
        tri(row,row+1,end);
        tri(row+1,row+2,end);
    }
    void diamond(V3 base,V3 mid,V3 side,V3 end,V3 n,float shade,float flex,float attach=0) {
        auto a=vertex(base,n,0.5f,0,0.50f*shade,attach);
        auto b=vertex(mid-side,n-normalize(side)*0.45f,0,0.55f,0.8f*shade,mixf(attach,flex,0.4f));
        auto c=vertex(mid+side,n+normalize(side)*0.45f,1,0.55f,0.8f*shade,mixf(attach,flex,0.4f));
        auto d=vertex(end,n,0.5f,1,shade,flex);
        tri(a,b,c);
        tri(b,c,d);
    }
};

struct Stem {
    V3 lean,bow;
    float height,radius;
    bool palm;
    V3 axis(float t) const {
        return up*(height*t)+lean*(t*(0.62f+0.38f*t))+bow*(4*t*(1-t));
    }
    float width(float t) const {
        float taper=mixf(1,palm?0.59f:0.13f,t);
        float collar=0.42f*(1-smoothstep(0,0.16f,t));
        float bole=palm?0.35f*smoothstep(0.85f,1,t):0;
        return radius*(taper+collar+bole);
    }
};

void trunk(Mesh& mesh,const Stem& stem,unsigned lod) {
    const int sides=std::array{9,5,3,3}[lod];
    const int bands=std::array{10,5,2,1}[lod];
    mesh.kind=0;
    float distance=0;
    for(int i=0;i<=bands;++i){
        const float t=float(i)/bands;
        V3 p=stem.axis(t);
        if(i) distance+=length(p-stem.axis(float(i-1)/bands));
        V3 tangent=normalize(stem.axis(t+0.01f)-stem.axis(t-0.01f));
        float slope=(stem.width(t-0.01f)-stem.width(t+0.01f))/(0.02f*stem.height);
        float radius=stem.width(t)*(sides==3?1.20f:1.f);
        for(int j=0;j<=sides;++j){
            float u=float(j)/sides;
            V3 r=radial(TAU*(mesh.seed+float(j%sides)/sides));
            V3 n=r+tangent*(slope-dot(r,tangent));
            float shade=0.67f+0.17f*smoothstep(0,0.2f,t)-0.22f*t*t;
            auto k=mesh.vertex(p+r*radius,n,u,distance,shade);
            if(i && j) mesh.quad(k-sides-2,k-1);
        }
    }
}

struct Bough {
    V3 root,out,side;
    float reach,bend,lift,sag,span;
    V3 axis(float t) const {
        return root+out*(reach*t)+side*(bend*t*t)+up*(lift*t-4*sag*t*(1-t));
    }
    V3 tangent(float t) const {
        return normalize(out*reach+side*(2*bend*t)+up*(lift-4*sag*(1-2*t)));
    }
    static float flex(float t) { return 0.36f*t*t; }
};

void branch(Mesh& mesh,const Bough& b) {
    mesh.kind=0;
    float radius=0.026f+0.006f*b.reach;
    constexpr int sides=3,bands=3;
    for(int k=0;k<=bands;++k) {
        float t=0.31f*k;
        V3 dir=b.tangent(t), n=normalize(cross(b.side,dir));
        V3 side=cross(dir,n);
        for(int j=0;j<=sides;++j) {
            float a=TAU*float(j%sides)/sides;
            V3 r=n*std::cos(a)+side*std::sin(a);
            auto id=mesh.vertex(b.axis(t)+r*(radius*(1-0.8f*t)),r,float(j)/sides,
                                t*b.reach,0.65f,Bough::flex(t));
            if(k && j) mesh.quad(id-sides-2,id-1);
        }
    }
}

// Peripheral short shoots carry splayed needle clusters. Vary the roll
// around the shoot itself, keeping a folded section even in profile.
void spray(Mesh& mesh,V3 start,V3 axis,V3 side,float span,float baseFlex,float tipFlex,
           float shade,bool simple) {
    V3 n=normalize(cross(side,axis));
    side=normalize(cross(axis,n));
    auto row=mesh.vertex(start,n,0.5f,0,0.46f*shade,baseFlex);
    const int count=simple ? 1 : 2;
    for(int i=0;i<count;++i) {
        float t=simple ? 0.51f : i ? 0.72f : 0.33f;
        V3 centre=start+axis*t+n*(span*0.32f);
        row=mesh.fold(row,centre,side*(span*(i?0.76f:1.f)),n,0.58f*span,t,
                      shade*(0.62f+0.38f*t),mixf(baseFlex,tipFlex,t),i==0);
    }
    mesh.tip(row,start+axis,n,shade,tipFlex);
}

void needles(Mesh& mesh,const Bough& b,unsigned lod,int j,RNG& rng) {
    mesh.kind=1;
    const float shade=rng.range(0.85f,1);
    const float spread=b.span*(lod==0 ? 0.42f : lod==1 ? 0.79f : 1.13f);
    const float roll=rng.range(-0.38f,0.38f);
    V3 side=b.side*std::cos(roll)+up*std::sin(roll);
    V3 start=lod ? b.root : mix(b.root,b.axis(0.31f),0.12f/0.31f);
    V3 end=b.axis(1)+up*((lod==2 ? 0.53f:0.18f)*b.span);
    if(lod==2 && j>=2) {
        mesh.diamond(start,b.axis(0.61f)+up*(0.58f*spread),(side+up*0.29f)*spread,end,
                     normalize(cross(side,b.tangent(0.55f))),shade,0.49f);
        return;
    }
    auto row=mesh.vertex(start,up,0.5f,0,0.44f*shade,lod ? 0:Bough::flex(0.31f)*(0.12f/0.31f));
    const int rows=lod ? 1 : 3;
    for(int k=0;k<rows;++k) {
        float t=rows==1?0.60f:std::array{0.35f,0.62f,0.84f}[k];
        float width=spread*(rows==1?1.f:std::array{0.68f,1.f,0.68f}[k]);
        V3 n=normalize(cross(side,b.tangent(t)));
        V3 centre=b.axis(t)+up*((lod==2 ? 0.92f:lod==1?.41f:.53f)*width);
        row=mesh.fold(row,centre,side*width,n,(lod==2 ? 1.08f:0.8f)*width,t,shade*(0.55f+0.4f*t),
                      Bough::flex(t),k==0);
    }
    mesh.tip(row,end,up,shade,0.49f);
    if(lod==2) return;
    // Connect every short shoot to an interpolated point on its actual
    // supporting segment, including the same interpolation of wind weight.
    constexpr int shoots=20;
    for(int k=0;k<shoots;++k) {
        float t=0.09f+0.84f*(k+rng.range(0.18f,0.82f))/shoots;
        float sign=k%2 ? 1.f:-1.f;
        V3 forward=b.tangent(t);
        // Combed lateral fans, with the younger shoots at the tip
        // turning up. Leave windows between the whorls in side view.
        float spreadAngle=rng.range(-.24f,1.24f)+.15f*t;
        V3 out=side*(sign*std::cos(spreadAngle))+up*std::sin(spreadAngle);
        float along=b.reach*std::min(1.08f-t,rng.range(0.09f,0.31f));
        V3 axis=forward*along+out*(b.span*rng.range(0.83f,1.34f)*(1.09f-.26f*t*t));
        V3 across=normalize(cross(axis,up)+up*rng.range(-0.28f,0.28f));
        float width=b.span*rng.range(.215f,.397f);
        if(lod) {
            // Reuse six of the twenty tips in the lower resolution
            // silhouette, keeping the same azimuth, roll and sweep.
            if(k%3!=1 || k>16) continue;
            V3 mid=b.axis(0.60f)+up*(.41f*spread);
            V3 a=t<0.60f ? mix(start,mid,t/0.60f) : mix(mid,end,(t-0.60f)/0.4f);
            float flex=t<0.6f ? Bough::flex(0.6f)*(t/0.6f):
                                mixf(Bough::flex(0.6f),0.49f,(t-0.6f)/0.4f);
            mesh.diamond(a,a+axis*0.56f,across*(2.09f*width),a+axis,
                         normalize(cross(across,axis)),shade,0.41f+0.34f*t,flex);
        } else {
            float lo=std::min(2.f,std::floor(t/0.31f))*0.31f,hi=lo+0.31f;
            float u=(t-lo)/0.31f;
            V3 a=mix(b.axis(lo),b.axis(hi),u);
            float flex=mixf(Bough::flex(lo),Bough::flex(hi),u);
            // The smallest peripheral sprays are only a few pixels
            // wide at the first transition. Keep their tip and shoulders
            // but use a single sloping plane between the folded fans.
            if(k%3==0){
                V3 n=normalize(cross(across,axis));
                mesh.diamond(a,a+axis*.51f+n*(.25f*width),normalize(cross(axis,n))*width,
                             a+axis,n,shade,.31f+.30f*t,flex);
            } else spray(mesh,a,axis,across,width,flex,.31f+.30f*t,shade,true);
        }
    }
}

void pine(Mesh& mesh,const Stem& stem,unsigned lod,unsigned variant,RNG& rng) {
    const float phase=float(tree::habit(false,variant).phase);
    constexpr float height=6.13f;
    if(lod==3) {
        // The coarsest crowns still have volume and a broken silhouette
        // from above. Stagger three tiers and vary the hanging margins.
        mesh.kind=1;
        for(int layer=0;layer<3;++layer) {
            mesh.seed=rng.f();
            int nside=layer==2 ? 4:5;
            V3 tip=layer==2 ? stem.axis(1)+up*(height-stem.height) :
                              stem.axis(0.61f+0.23f*layer);
            float step=TAU/nside, offset=phase+layer*goldenAngle;
            auto edge=[&](int i){
                float h=0.218f+0.224f*layer+0.063f*std::sin(i*3.2f+offset);
                return stem.axis(h)+radial(offset+i*step)*
                    ((1.98f-0.5f*layer)*(1+0.11f*std::sin(i*5.1f+offset)));
            };
            auto apex=mesh.vertex(tip,up,0.5f,1,0.81f+0.085f*layer,0.1f);
            for(int i=0;i<=nside;++i) {
                int j=i%nside;
                V3 n=radial(offset+j*step)+up*0.64f;
                auto k=mesh.vertex(edge(j),n,float(i%2),0,0.61f,0.35f);
                if(i) mesh.tri(k-1,k,apex);
            }
        }
        return;
    }
    // The same seven whorls, three or four boughs apiece, are sampled
    // at all three nearer resolutions. Detail draws use a separate RNG.
    for(int whorl=0;whorl<7;++whorl) {
        int count=3+((whorl+variant)&1);
        float t=whorl/6.f;
        for(int j=0;j<count;++j) {
            float yaw=phase+goldenAngle*whorl+TAU*j/count+rng.range(-0.28f,0.28f);
            float h=0.216f+0.693f*t+rng.range(-0.036f,0.036f);
            float reach=float(tree::reach(t))*rng.range(0.88f,1.09f);
            float lift=rng.range(-0.124f,0.23f)+0.26f*t;
            Bough b{stem.axis(h),radial(yaw),radial(yaw+PI/2),reach,
                    reach*rng.range(-0.16f,0.16f),lift,rng.range(0.05f,0.19f)*(1-0.64f*t),
                    0.169f+0.234f*reach};
            mesh.seed=rng.f();
            RNG detail(rng.u32());
            if(!lod) branch(mesh,b);
            needles(mesh,b,lod,j,detail);
        }
    }
    mesh.kind=1;
    mesh.seed=rng.f();
    V3 crown=stem.axis(1);
    if(lod==2) {
        auto apex=mesh.vertex(crown+up*(height-stem.height),up,0.5f,1,1,0.48f);
        for(int i=0;i<=4;++i){
            V3 side=radial(phase+(i%4-0.5f)*PI/2);
            auto k=mesh.vertex(crown+side*0.44f-up*0.48f,side+up*0.42f,float(i%2),0,0.65f);
            if(i) mesh.tri(k-1,k,apex);
        }
        return;
    }
    const int leaders=lod?5:9;
    for(int k=0;k<leaders;++k){
        V3 out=radial(phase+k*goldenAngle);
        V3 axis=up*(height-stem.height+0.20f);
        if(k) {
            float rise=rng.range(0.44f,0.69f);
            axis=up*rise+out*rng.range(0.16f,0.43f);
        }
        spray(mesh,crown-up*(k?0.36f:0.20f),axis,cross(out,up),0.19f,0,0.52f,0.99f,lod!=0);
    }
}

// Equal arc-length increments along the palm rachis, from an ascending
// young spear to an older drooping frond. A twisted frame follows it.
struct Frond {
    static constexpr int steps=15;
    struct Knot { V3 p,side,n; };
    std::array<Knot,steps+1> knots;
    float seed,age,span,shade;

    Frond(V3 root,float yaw,int index,RNG& rng) {
        seed=rng.f();
        age=float(tree::frondAge(index));
        shade=rng.range(0.93f,1.f)-0.17f*age;
        const float rise=PI/2+float(tree::frondRise(age)-tree::frondPitch(age))+rng.range(-.085f,.085f);
        const float arc=float(tree::frondArc(age))+rng.range(-.14f,.14f);
        const float len=index==0 ? 3.56f : rng.range(3.72f,4.36f)*(1-.075f*age);
        span=len*rng.range(.143f,.183f);
        const float bend=rng.range(-0.24f,0.24f);
        const float twist=rng.range(-0.47f,0.47f);
        auto dir=[&](float t) {
            float a=rise-arc*float(tree::frondBend(t));
            return radial(yaw+bend*t)*std::cos(a)+up*std::sin(a);
        };
        V3 p=root;
        for(int i=0;i<=steps;++i) {
            const float t=float(i)/steps;
            if(i) p+=dir(t-0.5f/steps)*(len/steps);
            V3 axis=dir(t);
            V3 lateral=radial(yaw+bend*t+PI/2);
            V3 side=lateral*std::cos(twist*t)+cross(lateral,axis)*std::sin(twist*t);
            knots[i]={p,side,cross(side,axis)};
        }
    }
    V3 edge(int i,int sign) const {
        float t=float(i)/steps;
        float sheath=.091f*(1-smoothstep(0,.13f,t));
        return knots[i].p+knots[i].side*(sign*(mixf(.056f,.006f,t)+sheath));
    }
    float width(float t) const {
        return span*std::sqrt(std::max(0.f,std::sin(PI*t)))*(1.11f-0.31f*t);
    }
    static float flex(float t) { return t*(0.26f+0.61f*t); }
};

void pinnae(Mesh& mesh,const Frond& f,RNG& rng) {
    // A tapered central rib, with each lateral bundle anchored to an
    // actual edge. The tapered tips separate in space before the shader
    // subdivides a bundle into the remaining fine parallel leaflets.
    constexpr int steps=Frond::steps;
    const uint32_t rib=uint32_t(mesh.out.vertices.size());
    for(int i=0;i<=steps;++i) {
        float t=float(i)/steps;
        for(int sign:{-1,1}) {
            auto k=mesh.vertex(f.edge(i,sign),f.knots[i].n,0.5f+0.02f*sign,t,
                               f.shade*mixf(0.44f,0.91f,t),Frond::flex(t));
            if(i && sign==1) mesh.quad(k-3,k-1);
        }
    }
    for(int sign:{-1,1}) for(int i=1;i<steps;++i) {
        const float t=(i+0.5f)/steps;
        auto a=f.knots[i],b=f.knots[i+1];
        V3 forward=normalize(b.p-a.p),n=normalize(a.n+b.n);
        V3 out=normalize(a.side+b.side)*float(sign);
        float comb=std::sin(0.91f*i+1.2f*sign+TAU*f.seed);
        float width=f.width(t)*rng.range(0.89f,1.13f);
        if(f.age>0.54f && rng.f()<0.08f) width*=0.45f;
        float sweep=0.32f+0.39f*t*t+0.11f*comb;
        float roll=0.19f*comb+rng.range(-0.16f,0.16f);
        auto blade=[&](float x,float delta){
            float t0=t+delta/steps;
            float fall=(0.41f+0.40f*f.age)*x;
            V3 origin=mix(f.edge(i,sign),f.edge(i+1,sign),0.5f+delta);
            V3 p=origin+(out+forward*sweep+n*(roll-fall))*width*x;
            V3 optical=n+out*(2*fall-roll);
            float u=0.5f+sign*(0.02f+0.48f*x);
            float v=t0+x*std::min(1.6f/34,0.65f*(1-t0));
            float flex=Frond::flex(t0)+0.11f*x*x;
            return mesh.vertex(p,optical,u,v,f.shade*(0.55f+0.24f*t+0.20f*x),flex);
        };
        const uint32_t base=rib+2*i+(sign+1)/2;
        // Narrow pinnae at the root and tip keep one curved shoulder
        // and their pointed end. Reserve the extra fold for the broad
        // middle section where it changes profile in the near view.
        if(i<=2 || i>10){
            auto k=blade(.63f,-.46f);
            blade(.63f,.46f);
            blade(1,0);
            mesh.tri(base,base+2,k);
            mesh.tri(base+2,k,k+1);
            mesh.tri(k,k+1,k+2);
            continue;
        }
        auto k=blade(0.50f,-0.50f);
        blade(0.50f,0.50f);
        blade(0.85f,-0.36f);
        blade(0.85f,0.36f);
        blade(1,0);
        mesh.tri(base,base+2,k);
        mesh.tri(base+2,k,k+1);
        mesh.quad(k,k+2);
        mesh.tri(k+2,k+3,k+4);
    }
}

void palm(Mesh& mesh,const Stem& stem,unsigned lod,unsigned variant,RNG& rng) {
    mesh.kind=2;
    float phase=float(tree::habit(true,variant).phase);
    const int count=16+variant;
    for(int i=0;i<count;++i) {
        float yaw=phase+goldenAngle*i+rng.range(-0.16f,0.16f);
        V3 root=stem.axis(1-.064f*i/(count-1));
        Frond f(root,yaw,i,rng);
        mesh.seed=f.seed;
        RNG detail(rng.u32());
        if(!lod) {
            pinnae(mesh,f,detail);
            continue;
        }
        const auto& tip=f.knots.back();
        if(lod==3) {
            // Keep fourteen directions across the full age distribution.
            // At subpixel leaflet width one curved half of a frond
            // retains its droop better than dropping whole age groups.
            if(i%3==2 && i<3*(count-14)) continue;
            const auto& mid=f.knots[8];
            V3 side=mid.side;
            auto a=mesh.vertex(root,mid.n,0.5f,0,0.5f*f.shade);
            mesh.vertex(mid.p+side*((1.99f+0.12f*variant)*f.span),mid.n,0,0.5f,0.8f*f.shade,0.38f);
            mesh.vertex(tip.p-side*(0.34f*f.span),mid.n,0.5f,1,f.shade,0.87f);
            mesh.tri(a,a+1,a+2);
            continue;
        }
        auto row=mesh.vertex(root,f.knots[0].n,0.5f,0,0.42f*f.shade);
        int rows=lod==2 ? 1 : 5;
        for(int k=0;k<rows;++k) {
            int j=rows==1 ? 8 : std::array{2,5,8,11,13}[k];
            const auto& knot=f.knots[j];
            float t=float(j)/Frond::steps;
            float w=f.width(t)*(rows==1 ? 1.18f:0.86f+0.095f*std::sin(f.seed*11+2.9f*k));
            float sag=w*(0.32f+0.21f*f.age);
            row=mesh.fold(row,knot.p,knot.side*w,knot.n,sag,t,f.shade*(0.65f+0.31f*t),
                          Frond::flex(t),k==0);
        }
        mesh.tip(row,tip.p,tip.n,f.shade,Frond::flex(1));
    }
}
} // namespace

ForestMesh buildForestTree(bool isPalm,unsigned variant,unsigned lod) {
    lod=std::min(lod,3u);
    variant%=4;
    RNG rng(hash32(49217u+variant+(isPalm?101:0)));
    auto habit=tree::habit(isPalm,variant);
    V3 heading=radial(float(habit.heading));
    Stem stem{heading*float(habit.lean),cross(heading,up)*float(habit.bow),
              float(isPalm?tree::palmStem:tree::pineStem),isPalm?0.20f:0.17f,isPalm};
    Mesh mesh;
    mesh.seed=rng.f();
    mesh.out.vertices.reserve(std::array{3500u,800u,140u,50u}[lod]);
    mesh.out.indices.reserve(std::array{3500u,500u,96u,20u}[lod]*3);
    trunk(mesh,stem,lod);
    if(isPalm) palm(mesh,stem,lod,variant,rng);
    else pine(mesh,stem,lod,variant,rng);

    // Match the forest stand's two independent instance dimensions.
    // Apply the inverse transpose to normals for this nonuniform scale.
    float height=0,radius2=0;
    for(const auto& v:mesh.out.vertices){
        height=std::max(height,v.y);
        radius2=std::max(radius2,v.x*v.x+v.z*v.z);
    }
    // A pine's uppermost shoots can project above its leader. Preserve
    // the trunk and lower branches when fitting those outlying tips.
    const float hinge=isPalm?0.f:stem.height;
    const float topScale=((isPalm?8.f:6.13f)-hinge)/(height-hinge);
    const float sr=(isPalm?4.5f:2.16f)/std::sqrt(radius2);
    for(auto& v:mesh.out.vertices) {
        v.x*=sr;
        v.z*=sr;
        float sy=v.y>hinge ? topScale:1.f;
        if(v.y>hinge) v.y=hinge+(v.y-hinge)*sy;
        V3 n=normalize(V3{v.nx/sr,v.ny/sy,v.nz/sr});
        v.nx=n.x;
        v.ny=n.y;
        v.nz=n.z;
    }
    return std::move(mesh.out);
}
} // namespace tl
