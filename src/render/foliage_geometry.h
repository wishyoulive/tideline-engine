#pragma once
#include "core/math.h"
#include "physics/engine/foliage.h"
#include "physics/engine/tree_form.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <vector>

namespace tl::canopy {
// A knot describes a leaf cross section in the parent node's frame. X is
// across the blade, Y follows its axis, Z points out of the upper epidermis.
// The live node supplies orientation, expansion, water and pigment separately.
struct Knot {
    V3 centre, edge;
    float t;
};

struct OrganMesh {
    std::vector<float>& vertices;
    std::vector<uint32_t>& full;
    std::vector<uint32_t>& coarse;
    float node, plant, lengthM, widthM;
    uint32_t randomState;
    float random() {
        randomState ^= randomState << 13;
        randomState ^= randomState >> 17;
        randomState ^= randomState << 5;
        return float(randomState >> 8) * (1.0f / 16777216.0f);
    }
    uint32_t vertex(V3 p, V3 n, float u, float t, float tissue, float ao) {
        auto index=uint32_t(vertices.size()/12);
        vertices.insert(vertices.end(), {p.x,p.y,p.z,n.x,n.y,n.z,u,t,node,plant,tissue,ao});
        return index;
    }
    void solid(std::initializer_list<uint32_t> face) {
        full.insert(full.end(),face);
        coarse.insert(coarse.end(),face);
    }

    // The two index streams use the same roots, silhouette points and tips.
    // A single vertex closes a pointed tip, avoiding zero-area triangles.
    template<size_t N>
    void strip(const std::array<Knot,N>& knots, float tissue, float roll,
               float occlusion, float light=1.0f, float uvTile=0) {
        static_assert(N>=2);
        const uint32_t base=uint32_t(vertices.size()/12);
        const bool pointed=dot(knots.back().edge,knots.back().edge)<1e-16f;
        for(size_t i=0; i<N; ++i) {
            const auto& k=knots[i];
            auto& prev=knots[i>0?i-1:0];
            auto& next=knots[std::min(i+1,N-1)];
            const bool tip=pointed && i==N-1;
            V3 side=tip?prev.edge:k.edge;
            V3 along=next.centre-prev.centre;
            V3 norm=normalize(cross(side,along));
            const float ao=mixf(occlusion,light,k.t);
            if(tip) {
                vertex(k.centre,norm,tissue==1?0:uvTile+0.5f,k.t,tissue,ao);
            } else {
                // Face derivatives follow the actual twist of the strip.
                V3 torsion=next.edge-prev.edge;
                V3 bend=normalize(side)*roll;
                V3 left=normalize(normalize(cross(side,along-torsion))+bend);
                V3 right=normalize(normalize(cross(side,along+torsion))-bend);
                const float width=tissue==1?length(k.edge):0.5f;
                const float axis=tissue==1?0:uvTile+0.5f;
                vertex(k.centre-k.edge,left,axis-width,k.t,tissue,ao);
                vertex(k.centre+k.edge,right,axis+width,k.t,tissue,ao);
            }
        }
        auto connect=[&](std::vector<uint32_t>& stream, uint32_t stride) {
            for(uint32_t i=0; i+1<N;) {
                uint32_t j=std::min<uint32_t>(i+stride,N-1);
                if (j>i+1) {
                    // Match the 5 cm bound projected by the renderer. Keep
                    // high-curvature knots even on a distant blade.
                    const auto& mid=knots[i+1];
                    float t=(mid.t-knots[i].t)/(knots[j].t-knots[i].t);
                    V3 p=mid.centre-mix(knots[i].centre,knots[j].centre,t);
                    V3 d=mid.edge-mix(knots[i].edge,knots[j].edge,t);
                    if(std::max(dot(p+d,p+d),dot(p-d,p-d))>0.05f*0.05f) --j;
                }
                uint32_t a=base+i*2,b=base+j*2;
                stream.insert(stream.end(),{a,a+1,b});
                if(!pointed || j+1<N) stream.insert(stream.end(),{a+1,b+1,b});
                i=j;
            }
        };
        connect(full,1);
        connect(coarse,2);
    }

    // Root rings carry their local radius for bark shading. The vertex
    // stage uses the actual root pose, including yaw and any uprooting.
    struct Ring { V3 centre; float radius; };
    template<size_t N>
    void taperedTube(const std::array<Ring,N>& rows, V3 side, int sides, float tissue=0.25f) {
        static_assert(N>=2);
        const bool crown=tissue==0.375f;
        const bool stalk=tissue>=6.5f;
        const uint32_t base=uint32_t(vertices.size()/12);
        uint32_t caps[2]{};
        float along=0;
        for(size_t j=0;j<N;++j) {
            const auto& a=rows[j>0?j-1:0];
            const auto& b=rows[std::min(j+1,N-1)];
            const auto& p=rows[j];
            V3 tangent=normalize(b.centre-a.centre);
            side=side-tangent*dot(side,tangent);
            if(dot(side,side)<1e-10f)
                side=cross(tangent,std::abs(tangent.x)<0.8f?V3{1,0,0}:V3{0,0,1});
            side=normalize(side);
            V3 up=cross(side,tangent);
            float taper=(a.radius-b.radius)/std::max(1e-7f,length(b.centre-a.centre));
            if(j) along+=length(p.centre-a.centre);
            for(int k=0;k<=sides;++k) {
                float angle=TAU*(float(k%sides)+(sides==6?0.41f:0.0f))/sides;
                V3 radial=side*std::cos(angle)+up*std::sin(angle);
                vertex(p.centre+radial*p.radius,normalize(radial+tangent*taper),
                       float(k)/sides,crown?p.centre.y:along,tissue,stalk?0.80f:p.radius);
            }
        }
        // A fallen tree can expose the entire underside, including the
        // measured terminal diameter. Cap the rings in both index streams.
        caps[0]=vertex(rows.front().centre,normalize(rows[0].centre-rows[1].centre),
                       0.5f,0,tissue,stalk?0.94f:rows.front().radius);
        caps[1]=vertex(rows.back().centre,normalize(rows[N-1].centre-rows[N-2].centre),
                       0.5f,along,tissue,stalk?0.65f:rows.back().radius);
        auto connect=[&](std::vector<uint32_t>& stream, uint32_t step) {
            const uint32_t width=sides+1;
            for(uint32_t k=0;k<uint32_t(sides);k+=step) {
                uint32_t a=base+k;
                stream.insert(stream.end(),{caps[0],a,a+step});
                for(size_t j=1;j<N;++j) {
                    uint32_t b=a+width;
                    stream.insert(stream.end(),{a,b,a+step,a+step,b,b+step});
                    a=b;
                }
                stream.insert(stream.end(),{caps[1],a+step,a});
            }
        };
        connect(full,1);
        if(crown || stalk) connect(coarse,1);
        else if(sides==6) connect(coarse,2);
    }

    // Match the first stem's twelve-sided base ring in both index streams.
    // A tapered heel surrounds the deeply driven primary roots.
    void rootCrown(float r) {
        taperedTube(std::array<Ring,5>{{
            {{0,-1.23f*r,0},0.24f*r},{{0,-0.91f*r,0},0.70f*r},
            {{0,-0.56f*r,0},0.95f*r},{{0,-0.24f*r,0},1.07f*r},{{},r}
        }},{1,0,0},12,0.375f);
    }

    void root(const phys::fol::SkeletonNode& n, float collar) {
        const float r=float(n.radiusBase);
        const bool woody=r>=0.012f;
        // Preserve the straight axis used for tissue volume and pore
        // contact. Fine roots use just a triangular prism at near LOD.
        taperedTube(std::array<Ring,2>{{
            {{},r},{{0,lengthM,0},float(n.radiusTip)}
        }},{1,0,0},woody?6:3);
        V3 radial{float(n.attach[0]),0,float(n.attach[2])};
        if(!woody || collar<=0 || dot(radial,radial)<1e-10f) return;

        // Resolve the shoulder inside the stem and the deeper lateral
        // against this root's own axis. The rest frame keeps them aligned
        // when a tilted plant is rebuilt from its save.
        const auto& q=n.restQuat;
        const phys::rd::Quat rest(q[3],q[0],q[1],q[2]);
        auto local=[&](V3 p) {
            auto v=rest.invRotate({p.x,p.y,p.z});
            return V3{float(v.x),float(v.y),float(v.z)};
        };
        V3 out=local(normalize(radial)), up=local({0,1,0}), side=cross(out,up);
        float turn=(random()-0.5f)*2.0f;
        float spread=1.34f*collar+r*(3.5f+3.0f*random());
        float reach=std::max(lengthM*(0.57f+0.35f*random()),spread);
        float elbow=1.05f*collar;
        float lift=r*(0.16f+0.72f*random());
        float thick=r*(1.05f+0.34f*random());
        float depth=lengthM*(0.58f+0.34f*random());
        float outer=reach-elbow;
        V3 collarStart=out*(0.46f*collar)+up*(0.61f*collar);
        V3 shoulder=out*(0.74f*collar)+up*(lift+1.30f*r)+side*(turn*0.68f*r);
        V3 fork=out*elbow+up*lift+side*(turn*1.5f*r);
        V3 bend=out*(elbow+0.24f*outer)-up*(0.75f*r)+side*(turn*1.15f*r);
        V3 knee=out*(elbow+0.45f*outer)-up*(0.32f*depth)+side*(turn*1.9f*r);
        V3 dip=out*(elbow+0.67f*outer)-up*(0.62f*depth)+side*(turn*2.2f*r);
        V3 end=out*reach-up*depth+side*(turn*3.8f*r);
        taperedTube(std::array<Ring,7>{{
            {collarStart,1.00f*thick},{shoulder,1.33f*thick},{fork,1.20f*thick},
            {bend,0.67f*thick},{knee,0.42f*thick},{dip,0.30f*thick},{end,0.12f*thick}
        }},side,6);
        // Split into finer downward contacts near the exposed elbow.
        float sign=turn<0?-1.0f:1.0f;
        V3 branch=bend+side*(sign*2.2f*r)+out*(0.93f*r)-up*(0.95f*r);
        V3 sink=branch+side*(sign*1.8f*r)+out*(1.5f*r)-up*(0.17f*lengthM);
        V3 tip=sink+side*(sign*1.1f*r)+out*(0.38f*r)-up*(0.24f*lengthM);
        taperedTube(std::array<Ring,4>{{
            {bend,thick*0.45f},{branch,thick*0.29f},{sink,thick*0.16f},{tip,thick*0.07f}
        }},out,3);
        V3 start={0,0.19f*lengthM,0};
        V3 joint=start+out*(0.72f*collar)-up*(0.11f*lengthM)-side*(sign*2.4f*r);
        V3 contact=joint+out*(0.43f*collar)-up*(0.17f*lengthM)-side*(sign*1.8f*r);
        V3 deep=contact+out*(0.82f*r)-up*(0.25f*lengthM)-side*(sign*1.1f*r);
        taperedTube(std::array<Ring,4>{{
            {start,0.89f*r},{joint,0.79f*r},{contact,0.51f*r},{deep,0.18f*r}
        }},side,3);
    }

    void grass() {
        // A constant-length circular blade with a helically rolled margin.
        std::array<Knot,6> rows;
        float turn=0.20f+1.42f*random();
        float twist=2.1f*(random()-0.5f), root=0.64f*(random()-0.5f);
        for(int k=0;k<6;++k) {
            float t=k*0.20f;
            float half=0.53f*widthM*(0.75f+0.25f*std::sin(PI*t))*std::sqrt(1-t);
            float s=std::sin(t*turn),c=std::cos(t*turn);
            float roll=root+twist*t;
            V3 right{std::cos(roll),s*std::sin(roll),c*std::sin(roll)};
            rows[k]={V3{0,s,c-1}*(lengthM/turn),right*half,t};
        }
        strip(rows,2,0.56f,0.19f,0.89f+random()*0.11f);
    }

    // The lower blade stays erect. Most of the bend occurs above the
    // sheath and the parallel edges narrow abruptly near the point.
    void sedgeBlade(){
        std::array<Knot,7> rows;
        float bend=.42f+1.36f*random(), twist=1.60f*(random()-.5f);
        V3 centre{};
        for(int i=0;i<=6;++i){
            float t=i/6.f, mid=(i-.5f)/6;
            float a=bend*mid*mid;
            if(i) centre=centre+V3{0,std::cos(a),-std::sin(a)}*(lengthM/6);
            float pitch=bend*t*t,roll=twist*t;
            V3 side{std::cos(roll),std::sin(pitch)*std::sin(roll),std::cos(pitch)*std::sin(roll)};
            float width=(.39f+.11f*std::sin(t*PI))*(1-t*t*t);
            rows[i]={centre,side*(widthM*width),t};
        }
        strip(rows,2.0625f,.77f,.17f,.88f+.12f*random());
    }

    void broadLeaf() {
        // Concentrate knots at the petiole, shoulder and tip. Vary twist
        // and centre offset along the blade to break up mirrored margins.
        constexpr std::array<float,9> steps{0,0.076f,0.17f,0.31f,0.48f,0.66f,0.81f,0.92f,1};
        std::array<Knot,steps.size()> rows;
        float curl=0.10f+random()*0.23f, skew=(random()-0.5f)*0.13f;
        float twist=(random()-0.5f)*1.13f, shoulder=0.53f+0.19f*random();
        float phase=TAU*random(), bias=(random()-0.5f)*0.11f;
        for(size_t k=0;k<steps.size();++k) {
            float t=steps[k], s=std::sin(PI*t);
            float shape=k<2 ? 0.036f : (k+1==steps.size() ? 0 :
                std::pow(std::sin(PI*(t-0.076f)/0.924f),shoulder));
            float half=0.493f*widthM*shape*(1.08f-0.15f*t);
            float wave=phase+11.2f*t;
            V3 axis{skew*s,t,0.038f*s-curl*t*t+0.010f*s*std::sin(wave)};
            float angle=twist*t+0.12f*std::sin(wave)*s;
            V3 right{std::cos(angle),0,std::sin(angle)};
            float offset=s*(bias+0.035f*std::cos(wave));
            float span=1+0.043f*(random()-0.5f)*s;
            rows[k]={axis*lengthM+right*(offset*half),right*(half*span),t};
        }
        strip(rows,1,0.37f,0.43f,0.96f);
    }

    void palm(float age) {
        // The rachis is integrated in arc length. A young spear rises above
        // the crown, an older one curves back under the weight of its pinnae.
        constexpr int segments=12;
        std::array<Knot,segments+1> rows;
        float rise=float(phys::fol::tree::frondRise(age))+.09f*(random()-.5f);
        float arc=float(phys::fol::tree::frondArc(age))+.38f*(random()-.5f);
        float twist=(random()-0.5f)*1.06f;
        float sweepTip=(random()-0.5f)*0.39f;
        V3 p{};
        for(int k=0; k<=segments; ++k) {
            float t=float(k)/segments;
            float tMid=std::max(0.0f,t-0.5f/segments);
            float angle=rise-arc*float(phys::fol::tree::frondBend(tMid));
            float yaw=sweepTip*tMid;
            V3 dir{std::sin(yaw)*std::cos(angle),std::cos(yaw)*std::cos(angle),std::sin(angle)};
            if(k) p+=dir*(lengthM/segments);
            float torsion=twist*t;
            V3 right{std::cos(yaw),-std::sin(yaw),0};
            V3 across=right*std::cos(torsion)+cross(right,dir)*std::sin(torsion);
            // The base embraces the swollen bole before it narrows to
            // a pliable petiole. Keep the sheath on the same moving rib.
            float sheath=.026f*(1-smoothstep(0,.13f,t));
            rows[k]={p,across*(lengthM*(0.016f-0.015f*t+sheath)),t};
        }
        strip(rows,3.25f+0.125f*age,1.1f,0.29f,0.95f);

        // Distinct insertions on either side of each knot follow its actual
        // straight segment. All pinnae therefore stay attached during motion.
        int count=std::clamp(int(lengthM*10.1f),26,42);
        float twistPhase=random()*TAU;
        for(int side : {-1,1}) for(int k=0; k<count; ++k) {
            float u=(k+0.52f+0.20f*side+0.48f*(random()-0.5f))/count;
            float t=0.069f+0.92f*u;
            int a=int(segments*t);
            float s=segments*t-a;
            V3 root=mix(rows[a].centre,rows[a+1].centre,s);
            V3 axis=normalize(rows[a+1].centre-rows[a].centre);
            V3 lateral=normalize(mix(rows[a].edge,rows[a+1].edge,s));
            V3 up=normalize(cross(lateral,axis));
            float profile=std::sqrt(std::max(0.0f,std::sin(PI*(0.035f+0.96f*u))));
            float len=widthM*(0.56f+random()*0.18f)*profile*(1.13f-.26f*u);
            // Neighbours form smaller, wind-combed groups with occasional
            // gaps where a brittle leaflet has broken below the tip.
            float comb=std::sin(twistPhase+k*0.93f+side*1.27f);
            if(random()<0.048f*age) len*=0.28f+0.42f*random();
            float sweep=0.26f+u*u*0.76f+0.25f*comb+0.26f*random();
            V3 fwd=normalize(lateral*float(side)+axis*sweep);
            float opening=0.54f-0.36f*age+0.19f*comb+0.30f*(random()-0.5f);
            float fall=0.77f+age*0.47f+0.53f*random();
            float roll=0.60f*comb+0.65f*(random()-0.5f);
            float width=(0.292f+0.15f*random())*lengthM/count*(0.54f+0.46f*profile);
            V3 edge=normalize(cross(fwd,up));
            std::array<Knot,4> blade;
            V3 centre=root;
            for(int j=0;j<4;++j) {
                float x=j/3.0f;
                float slope=opening-fall*(x-1.0f/6.0f);
                if(j) centre+=(fwd*std::cos(slope)+up*std::sin(slope))*(len/3);
                V3 normal=up*std::cos(slope)-fwd*std::sin(slope);
                float angle=roll*(0.32f+1.48f*x);
                V3 across=edge*std::cos(angle)+normal*std::sin(angle);
                float span=j==3?0:(j==0?0.63f:j==1?1:0.72f);
                blade[j]={centre,across*(width*span),x};
            }
            // A UV tile gives each leaflet its own pigment and flutter phase.
            strip(blade,3+0.125f*age,0.37f,0.46f+u*0.26f,0.94f,float(2*k+(side+1)*count));
        }
    }

    void pine() {
        // The leading shoot bears four three-needle sheaths. Each
        // lateral has two pairs and a triplet, for 26 tips overall.
        constexpr int tips=26;
        V3 up{0,0,1};
        V3 twig=V3{.11f*(random()-.5f),.71f,.17f*(random()-.55f)}*lengthM;
        auto shoot=[&](V3 root,V3 stem,int count,float radius){
            V3 axis=normalize(stem),side=normalize(cross(axis,up)),upper=cross(side,axis);
            V3 edge=side*(lengthM*radius);
            strip(std::array<Knot,2>{{{root,edge,0},{root+stem,edge*.4f,1}}},4.25f,.65f,.4f,.83f);
            float phase=random()*TAU;
            for(int k=0;k<count;++k){
                float t=(k+.43f)/count;
                float phi=phase+2.39996323f*k;
                V3 lateral=side*std::cos(phi)+upper*std::sin(phi);
                V3 v=normalize(lateral*(1-t*.59f)+axis*(.48f+t));
                V3 right=normalize(cross(v,lateral-axis*.4f));
                float len=lengthM*(.43f+random()*.22f)*(1-t*t*.33f);
                V3 base=root+stem*t;
                // Half width times length is the one-sided area of a
                // triangular bundle. Reserve the remaining area for wood.
                float half=widthM*lengthM*.655f/(tips*len);
                V3 normal=normalize(cross(right,v));
                V3 spread=right*half;
                float density=0.42f+0.22f*t;
                uint32_t a=vertex(base-spread,normalize(normal+right*0.55f),0,0,4,density);
                uint32_t b=vertex(base+spread,normalize(normal-right*0.55f),1,0,4,density);
                float fork=1.78f+1.71f*random();
                // Splay the tips out of plane around the shared sheath.
                float splay=.25f+.21f*random();
                V3 dir1=normalize(v+normal*splay),dir2=normalize(v-normal*splay);
                uint32_t c=vertex(base+dir1*(0.93f*len)-spread*fork,cross(right,dir1),0.5f,1,4,0.92f);
                uint32_t d=vertex(base+dir2*(1.07f*len)+spread*fork,cross(right,dir2),0.5f,1,4,0.99f);
                solid({a,b,c,a,b,d});
                if(count==4 || k==2){
                    auto e=vertex(base+v*len,normal,.5f,1,4,.96f);
                    solid({a,b,e});
                }
            }
        };
        shoot({},twig,4,.009f);
        float side=random()>.5f?1.f:-1.f;
        for(int k=0;k<2;++k){
            V3 lateral{side*(.24f+.11f*random()),.28f+.06f*random(),.22f*(random()-.28f)};
            shoot(twig*(.18f+.25f*k),lateral*lengthM,3,.006f);
            side=-side;
        }
    }

    void blossom() {
        V3 stalk{0,lengthM,0};
        V3 support{widthM*0.025f,0,0};
        strip(std::array<Knot,2>{{{{},support,0},{stalk,support*0.5f,1}}},2.25f,0.45f,0.61f);
        float phase=random()*TAU;
        for(int k=0;k<4;++k) {
            float angle=phase+k*2.39996323f;
            V3 r{std::cos(angle),0,std::sin(angle)};
            V3 centre=stalk*(0.44f+0.19f*k)+r*(0.42f*widthM);
            V3 base=stalk*(0.28f+0.19f*k);
            V3 tilt=normalize(r*0.79f+V3{0.0f,0.48f,0.0f});
            V3 a=normalize(cross(tilt,stalk)),b=cross(tilt,a);
            strip(std::array<Knot,2>{{{base,a*(widthM*0.019f),0},
                  {centre,a*(widthM*0.015f),1}}},2.25f,0.42f,0.61f);
            float radius=widthM*(0.32f+0.085f*random());
            uint32_t hub=vertex(centre+tilt*(0.13f*radius),tilt,0.5f,0.5f,9,0.98f);
            for(int j=0;j<5;++j) {
                float phi=j*(TAU/5);
                V3 ray=a*std::cos(phi)+b*std::sin(phi);
                vertex(centre+ray*(0.27f*radius),normalize(tilt+ray),0.5f+0.5f*std::cos(phi),
                       0.5f+0.5f*std::sin(phi),9,0.87f);
                solid({hub,hub+j+1,hub+(j+1)%5+1});
            }
            for(int j=0;j<5;++j) {
                float phi=TAU*(j+0.05f*random())/5;
                V3 ray=a*std::cos(phi)+b*std::sin(phi);
                V3 side=cross(ray,tilt);
                V3 tip=centre+ray*radius+tilt*((0.22f+0.10f*random())*radius);
                float span=radius*(0.37f+0.066f*random());
                strip(std::array<Knot,4>{{
                    {centre+ray*(radius*0.10f),side*(0.34f*span),0},
                    {centre+ray*(radius*0.59f)+tilt*(0.06f*radius),side*span,0.54f},
                    {mix(tip,centre,0.12f),side*(0.79f*span),0.87f},
                    {tip,{},1}
                }},5,0.54f,0.76f);
            }
        }
    }

    void grains() {
        std::array<Knot,5> shaft;
        float phase=random()*TAU;
        for(int j=0; j<5; ++j) {
            float t=0.25f*j;
            shaft[j]={V3{0,t,-0.16f*t*t}*lengthM,V3{0.083f-0.05f*t,0,0}*widthM,t};
        }
        strip(shaft,2.25f,0.52f,0.42f);
        for(int j=0; j<9; ++j) {
            float t=0.48f+0.061f*j;
            int k=int(t*4);
            V3 p=mix(shaft[k].centre,shaft[k+1].centre,t*4-k);
            float angle=phase+2.46f*j;
            V3 side{std::cos(angle),0,std::sin(angle)};
            V3 dir=normalize(side*(1.45f-t)+V3{0,1,-0.31f*t});
            V3 across=normalize(cross(dir,side));
            float len=lengthM*(0.10f+0.065f*random());
            strip(std::array<Knot,3>{{
                {p,across*(widthM*0.05f),0},
                {p+dir*(len*0.4f),across*(widthM*0.24f),0.4f},
                {p+dir*len,{},1}
            }},6,0.63f,0.51f,0.91f);
        }
    }

    // Triangular culm, projecting leaf-like bracts and hanging lateral
    // spikes below an upright terminal spike. The grasp point lies in
    // the straight unbranched section at 44% of the total length.
    void sedgeSpike(){
        float phase=random()*TAU;
        V3 axis{0,lengthM,0};
        auto radial=[&](float a){return V3{std::cos(a),0,std::sin(a)};};
        auto stalk=[&](V3 from,V3 to,V3 side,float radius){
            V3 across=normalize(cross(to-from,side));
            auto corner=[&](int i){ return side*std::cos(i*TAU/3)+across*std::sin(i*TAU/3); };
            for(int i=0;i<3;++i){
                V3 a=corner(i),b=corner(i+1),n=normalize(a+b);
                auto base=vertex(from+a*radius,n,0,0,2.25f,.36f);
                vertex(from+b*radius,n,1,0,2.25f,.36f);
                vertex(to+a*(.75f*radius),n,0,1,2.25f,.84f);
                vertex(to+b*(.75f*radius),n,1,1,2.25f,.84f);
                solid({base,base+1,base+2,base+1,base+3,base+2});
            }
        };
        stalk({},axis*.963f,radial(phase),widthM*.118f);
        for(int k=0;k<4;++k){
            float a=phase+k*2.4f;
            V3 out=radial(a), side=radial(a+PI*.5f);
            V3 root=axis*(.72f+.078f*k);
            V3 head=root, tip=axis;
            if(k<3){
                V3 upper=root+out*(1.1f*widthM)+axis*.027f;
                V3 end=upper+out*((2.2f-.35f*k)*widthM)-axis*(.12f-.04f*k);
                stalk(root,upper,side,widthM*.067f);
                strip(std::array<Knot,3>{{{root,side*(.13f*widthM),0},
                      {upper,side*(.11f*widthM),.33f},{end,{},1}}},2.25f,.5f,.52f);
                head=upper;
                tip=head+out*(widthM*.55f)-axis*(.099f-.012f*k);
            }
            // A solid tapered head keeps its silhouette when seen end-on.
            V3 along=normalize(tip-head),transverse=cross(along,side);
            auto start=vertex(head,-along,.5f,0,6,.37f);
            auto end=vertex(tip,along,.5f,1,6,.75f);
            for(int i=0;i<6;++i){
                float phi=i*TAU/6;
                V3 n=side*std::cos(phi)+transverse*std::sin(phi);
                V3 edge=n*(widthM*(.175f+.05f*random()));
                auto b=end+1+2*((i+1)%6);
                auto a0=vertex(mix(head,tip,.23f)+edge,normalize(n-along*.3f),i/6.f,.23f,6,.52f);
                vertex(mix(head,tip,.77f)+edge*.8f,normalize(n+along*.25f),i/6.f,.77f,6,.62f);
                solid({start,b,a0,a0,b,a0+1,a0+1,b,b+1,a0+1,b+1,end});
            }
        }
    }

    // Two whorls of persistent sepals hug the shoulder of each attached
    // husk. The stalk penetrates the centre of the innermost whorl.
    void calyx(V3 centre, float w, float h, float phase) {
        for(int j=0;j<6;++j) {
            float a=phase+j*(TAU/6);
            V3 ray{std::cos(a),0,std::sin(a)}, side{-ray.z,0,ray.x};
            float s=(j%2?0.78f:1.0f)+0.04f*std::sin(7.39f*a);
            auto knot=[&](float t, float r, float width) -> Knot {
                float d=s*r, b=width*s;
                float y=1.05f-0.76f*(d*d+b*b)+0.047f*(j%2);
                return {centre+ray*(w*d)+V3{0,y*h,0},side*(b*w),t};
            };
            strip(std::array<Knot,4>{{knot(0,0,0.075f),knot(0.30f,0.15f,0.21f),
                    knot(0.68f,0.32f,0.185f),knot(1,0.525f,0)}},7.25f,0.5f,0.38f,0.91f);
        }
    }

    // Each woody scale follows the meridian of a tapered cone. A pointed
    // base sits inside the core, with a raised boss and a bevel on the lip.
    // Divergence by the golden angle gives interlocking spiral rows.
    void scales(V3 centre, float w, float h, float phase) {
        constexpr int count=86;
        for(int j=0;j<count;++j) {
            float a=phase+j*2.3999632f;
            V3 ray{std::cos(a),0,std::sin(a)}, side{-ray.z,0,ray.x};
            float y=(j+0.5f)*(1.94f/count)-0.97f;
            float z=std::sqrt(1-y*y);
            float dr=-y*(1-0.21f*y)/z-0.21f*z;
            V3 tangent=normalize(ray*(w*dr)+V3{0,h,0});
            V3 outer=cross(tangent,side);
            V3 c=centre+ray*(w*z*(1-0.21f*y))+V3{0,h*y,0};
            float size=w*(0.58f+0.42f*z)*(0.96f+0.08f*std::sin(7*a));
            V3 base=c-tangent*(0.39f*size)-outer*(0.17f*size);
            V3 shoulder=c+outer*(0.10f*size);
            V3 lip=shoulder+(tangent*0.22f+outer*0.14f)*size;
            V3 rim=lip+(tangent*0.10f-outer*0.13f)*size;
            float tile=2.f*(j%13);
            strip(std::array<Knot,5>{{{base,side*(0.063f*size),0},
                 {shoulder,side*(0.25f*size),0.46f},{lip,side*(0.198f*size),0.76f},
                 {rim,side*(0.14f*size),0.94f},{rim+tangent*(0.048f*size),{},1}}},
                 8.25f,0.63f,0.25f,1.0f,tile);
        }
    }

    // Preserve the same seed sequence, size and cluster axes at every
    // distance. Only the hand's inspection mesh resolves the individual
    // scales, pedicels, sepals and shallow longitudinal ridges.
    void fruit(bool coconut, bool inspect=false) {
        // Encode the organ variant in whole UV tiles. Node and plant
        // buffer addresses change during growth and when crossing sectors.
        float variant=float((randomState*0x9e3779b9u)>>26);
        const int sides=inspect?(coconut?44:24):(coconut?9:6);
        const int rings=inspect?(coconut?24:14):(coconut?5:3);
        float phase=random()*TAU;
        const float radius=widthM*(coconut?0.313f:0.244f);
        V3 axis{0,(coconut?-0.54f:0.37f)*lengthM,0};
        V3 stem{widthM*0.029f,0,0};
        V3 junction=axis*0.30f;
        if(inspect) {
            V3 bend{std::cos(phase)*stem.x,0,std::sin(phase)*stem.x};
            taperedTube(std::array<Ring,5>{{{{},stem.x*1.23f},
                {junction*0.18f+bend*0.35f,stem.x*1.04f},
                {junction*0.53f+bend*0.63f,stem.x*0.86f},
                {junction*0.87f+bend*0.23f,stem.x*0.88f},
                {junction,stem.x*1.10f}}},{1,0,0},12,6.75f);
        } else strip(std::array<Knot,2>{{{{},stem,0},{junction,stem*0.58f,1}}},0,0.67f,0.53f);
        for(int f=0;f<3;++f) {
            float phi=phase+f*(TAU/3);
            float w=radius*(0.83f+0.16f*random());
            float h=w*(coconut?1.24f:1.85f);
            V3 centre=axis+V3{std::cos(phi),0.26f*(f-1),std::sin(phi)}*(w*1.04f);
            // A short pedicel enters each husk near its proximal pole.
            V3 socket=centre+V3{0,(coconut?0.83f:-0.83f)*h,0};
            V3 across=V3{std::sin(phi),0,-std::cos(phi)}*(widthM*0.019f);
            if(inspect) {
                float rad=length(across);
                V3 bend=across*(1.38f*std::sin(phi*5.73f))+V3{0,h*(coconut?0.16f:-0.16f),0};
                taperedTube(std::array<Ring,5>{{{junction,rad*1.61f},
                    {mix(junction,socket,0.22f)+bend*0.79f,rad*1.07f},
                    {mix(junction,socket,0.56f)+bend,rad*0.96f},
                    {mix(junction,socket,0.82f)+bend*0.35f,rad*1.55f},
                    {socket,rad*2.20f}}},across,10,6.75f);
                if(coconut) calyx(centre,w,h,phi);
                else scales(centre,w,h,phi);
            } else strip(std::array<Knot,2>{{{junction,across,0},{socket,across*0.71f,1}}},0,0.60f,0.62f);
            float tissue=coconut?7.0f:8.0f;
            float tile=inspect?2.f*(f+1+3*variant):0.f;
            uint32_t top=vertex(centre+V3{0,h,0},{0,1,0},tile+0.5f,0,tissue,0.59f);
            uint32_t bottom=vertex(centre-V3{0,h,0},{0,-1,0},tile+0.5f,1,tissue,0.94f);
            for(int j=1;j<rings;++j) {
                float t=float(j)/rings;
                float lat=PI*t;
                float y=std::cos(lat);
                float bulge=std::sin(lat)*(1-(coconut?0.13f:0.21f)*y);
                uint32_t row=uint32_t(vertices.size()/12);
                for(int i=0;i<=sides;++i) {
                    float lon=(i%sides)*(TAU/sides)+phi;
                    float r=bulge*(1+0.035f*std::cos(3*lon));
                    V3 n{r*std::cos(lon),y,r*std::sin(lon)};
                    float ao=0.58f+0.38f*t;
                    if(inspect) {
                        float s=std::sin(lat), flare=coconut?0.13f:0.21f;
                        float rib=3*lon+0.28f*y, groove=11*lon+phi+0.35f*y;
                        float ripple=0.052f*std::cos(rib)+0.009f*std::sin(groove);
                        float profile=1+s*ripple;
                        r=bulge*profile;
                        float dLon=s*(-0.156f*std::sin(rib)+0.099f*std::cos(groove));
                        float dLat=y*ripple+s*s*(0.01456f*std::sin(rib)-0.00315f*std::cos(groove));
                        float dr=(y*(1-flare*y)+flare*s*s)*profile+bulge*dLat;
                        V3 ray{std::cos(lon),0,std::sin(lon)};
                        V3 side{-ray.z,0,ray.x};
                        n=normalize(ray*s-side*(s*dLon/profile)+V3{0,w*dr/h,0});
                        float inner=std::max(0.f,-std::cos(lon-phi))*s;
                        ao=(0.90f-0.48f*inner*inner)*(coconut?1-0.48f*std::max(y,0.f):0.52f);
                        vertex(centre+ray*(w*r)+V3{0,h*y,0},n,tile+float(i)/sides,t,tissue,ao);
                        continue;
                    }
                    V3 p=centre+V3{w*n.x,h*y,w*n.z};
                    n=normalize({n.x,y*(w/h),n.z});
                    vertex(p,n,float(i)/sides,t,tissue,ao);
                }
                for(int i=0;i<sides;++i) {
                    auto a=row+i;
                    if(j==1) solid({top,a+1,a});
                    else {
                        auto prev=a-sides-1;
                        solid({prev,prev+1,a,a,prev+1,a+1});
                    }
                    if(j==rings-1) solid({bottom,a,a+1});
                }
            }
        }
    }

    void make(phys::fol::LeafShape shape, uint32_t leafIndex) {
        using enum phys::fol::LeafShape;
        switch(shape) {
            case GrassBlade: grass(); break;
            case BroadLeaf: broadLeaf(); break;
            case PalmFrond: palm(float(phys::fol::tree::frondAge(leafIndex))); break;
            case PineCluster: pine(); break;
            case FlowerCluster: blossom(); break;
            case SeedHead: grains(); break;
            case SedgeSpike: sedgeSpike(); break;
            case CoconutCluster: fruit(true); break;
            case PineCone: fruit(false); break;
        }
    }
};
} // namespace tl::canopy
