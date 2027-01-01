#pragma once
#include "render/foliage_geometry.h"

namespace tl::canopy {
namespace plumage {
using Bird=phys::fol::Shorebird;
using Ring=OrganMesh::Ring;

// Exact binary fractions on the rigid side of the organ stream. The
// shader decodes these only for a bird rig. Leave .25 and .375 for roots.
constexpr float body=1.f/32, head=2.f/32, neck=3.f/32, wing=4.f/32,
                feather=5.f/32, bill=6.f/32, leg=7.f/32, eye=9.f/32, orbital=10.f/32;

// Ellipsoids run aft to fore along Z. The U seam follows the crown and
// spine so the paired head stripes and the light belly track the pose.
inline void oval(OrganMesh& m,V3 at,V3 radius,float part,int sides,int bands) {
    // Keep polar UVs local to each wedge. A single U=0 pole spreads
    // the dorsal pigment across the whole breast at oblique angles.
    uint32_t poles=uint32_t(m.vertices.size()/12);
    for(int k=0;k<sides;++k){
        float u=(k+.5f)/sides;
        m.vertex(at-V3{0,0,radius.z},{0,0,-1},u,0,part,.81f);
        m.vertex(at+V3{0,0,radius.z},{0,0,1},u,1,part,.91f);
    }
    uint32_t first=uint32_t(m.vertices.size()/12);
    for(int j=1;j<bands;++j) {
        float t=float(j)/bands,r=std::sin(PI*t),z=-std::cos(PI*t);
        // Full breast tapering to the rump and a narrower forehead.
        float taper=part==body?.19f:(part==head?-.11f:0.f);
        float width=1+taper*z;
        for(int i=0;i<=sides;++i) {
            float angle=TAU*float(i%sides)/sides;
            float x=r*std::sin(angle),y=r*std::cos(angle);
            V3 n=normalize({x/radius.x,y/radius.y,(width*z-r*r*taper)/radius.z});
            V3 p=at+V3{radius.x*x*width,radius.y*y*width,radius.z*z};
            m.vertex(p,n,float(i)/sides,t,part,.84f+.12f*y);
        }
    }
    auto connect=[&](std::vector<uint32_t>& index,int step) {
        for(int i=0;i<sides;i+=step) {
            uint32_t a=first+i,k=step;
            index.insert(index.end(),{poles+2*i,a,a+k});
            for(int j=1;j<bands-1;j+=step) {
                uint32_t b=a+(sides+1)*step;
                index.insert(index.end(),{a,b,a+k,a+k,b,b+k});
                a=b;
            }
            index.insert(index.end(),{poles+2*i+1,a+k,a});
        }
    };
    // Even side counts and even band counts preserve both end rings.
    connect(m.full,1);
    connect(m.coarse,2);
}

template<size_t N>
inline void tube(OrganMesh& m,float part,const std::array<Ring,N>& rows) {
    size_t first=m.vertices.size();
    m.taperedTube(rows,{1,0,0},6,part);
    // The last attribute is radius on a root and occlusion on a bird.
    for(size_t k=first+11;k<m.vertices.size();k+=12) m.vertices[k]=.86f;
}

// Curved overlapping flight feathers. UV restarts at each shaft, the
// integral tile distinguishes adjacent feathers without another buffer.
inline void vane(OrganMesh& m,V3 root,V3 tip,float width,float tile) {
    V3 edge=normalize(cross(tip-root,V3{0,1,0}))*width;
    auto section=[&](float t,float w){
        auto p=mix(root,tip,t);
        p.y+=.019f*t*(1-t);
        return Knot{p,edge*w,t};
    };
    m.strip(std::array{section(0,.58f),section(.41f,1),section(.77f,.85f),
                       section(.94f,.5f),section(1,0)},feather,.24f,.61f,.96f,tile);
}

// Closed leading edge and cambered coverts. Both surfaces remain visible
// during wrist rotation. The longer flight feathers project behind them.
struct Section { float span, height, leading, trailing, thickness; };
template<size_t N>
inline void coverts(OrganMesh& m,float sign,const std::array<Section,N>& rows) {
    auto point=[&](const Section& s,float y,float z){
        return V3{sign*s.span,s.height+s.thickness*y,mixf(s.trailing,s.leading,.5f+.5f*z)};
    };
    uint32_t start=m.vertex(point(rows.front(),0,0),{-sign,0,0},.5f,0,wing,.78f);
    uint32_t end=m.vertex(point(rows.back(),0,0),{sign,0,0},.5f,1,wing,.88f);
    constexpr int sides=8;
    for(size_t i=0;i<N;++i) {
        const auto& s=rows[i];
        for(int k=0;k<=sides;++k) {
            float t=TAU*(k%sides)/sides,y=std::sin(t),z=std::cos(t);
            auto along=point(rows[std::min(i+1,N-1)],y,z)-point(rows[i?i-1:i],y,z);
            V3 tangent{0,s.thickness*z,-.5f*(s.leading-s.trailing)*y};
            auto n=normalize(cross(along,tangent))*sign;
            m.vertex(point(s,y,z),n,float(k)/sides,float(i)/(N-1),wing,.87f+.07f*y);
        }
    }
    auto connect=[&](std::vector<uint32_t>& out,uint32_t step){
        auto triangle=[&](uint32_t a,uint32_t b,uint32_t c) {
            if(sign<0) std::swap(b,c);
            out.insert(out.end(),{a,b,c});
        };
        for(uint32_t k=0;k<sides;k+=step) {
            uint32_t a=end+1+k;
            triangle(start,a,a+step);
            for(size_t i=1;i<N;++i) {
                uint32_t b=a+sides+1;
                triangle(a,b,a+step);
                triangle(a+step,b,b+step);
                a=b;
            }
            triangle(end,a+step,a);
        }
    };
    connect(m.full,1);
    connect(m.coarse,2);
}

inline void flightFeathers(OrganMesh& m,float sign,bool hand) {
    constexpr float arm=float(Bird::arm);
    if(!hand){
        coverts(m,sign,std::array<Section,5>{{
            {-.014f,0,.011f,-.066f,.012f},{.019f,.002f,.017f,-.088f,.019f},
            {.063f,.004f,.018f,-.081f,.017f},{.096f,.003f,.015f,-.076f,.014f},
            {arm,.001f,.009f,-.049f,.012f}
        }});
        for(int i=0;i<7;++i) {
            float u=i/6.f;
            vane(m,{sign*(.004f+.108f*u),.001f,-.012f},
                   {sign*(.003f+.129f*u),-.019f+.006f*u,-.129f+.028f*u},.015f,2.f*i);
        }
        return;
    }
    coverts(m,sign,std::array<Section,8>{{
        {-.012f,0,.004f,-.033f,.008f},{.010f,-.004f,.013f,-.072f,.015f},
        {.044f,-.008f,.014f,-.082f,.019f},{.082f,-.011f,.009f,-.079f,.017f},
        {.118f,-.014f,-.002f,-.074f,.015f},{.152f,-.017f,-.010f,-.062f,.012f},
        {.184f,-.022f,-.017f,-.051f,.008f},{.218f,-.026f,-.024f,-.035f,.003f}
    }});
    for(int i=0;i<10;++i) {
        float u=i/9.f;
        float span=.016f+.222f*(1-(1-u)*(1-u));
        float sweep=-.085f+.067f*u-.016f*std::sin(PI*u);
        vane(m,{sign*(.005f+.111f*u),.001f-.008f*u,-.009f-.012f*u},
               {sign*span,-.017f-.012f*u,sweep},.024f-.011f*u,2.f*i);
    }
}
} // namespace plumage

inline void shorebirdPart(OrganMesh& m,unsigned joint) {
    using namespace plumage;
    switch(joint) {
    case Bird::Body:
        oval(m,{0,0,0},{.063f,.071f,.124f},body,20,12);
        break;
    case Bird::Head: {
        oval(m,{0,0,0},{.034f,.034f,.039f},head,16,10);
        for(float sign:{-1.f,1.f}){
            oval(m,{sign*.031f,.007f,.005f},{.0032f,.0069f,.0072f},orbital,8,6);
            oval(m,{sign*.031f,.007f,.005f},{.0058f,.0053f,.0055f},eye,8,6);
        }
        constexpr auto tip=Bird::billTip;
        tube(m,bill,std::array<Ring,6>{{
            {{0,.000f,.024f},.009f},{{0,-.001f,.040f},.007f},
            {{0,-.004f,.064f},.005f},{{0,-.011f,.090f},.0039f},
            {{0,-.019f,.106f},.0032f},{{float(tip.x),float(tip.y),float(tip.z)},.0016f}
        }});
        break;
    }
    case Bird::Neck:
        tube(m,neck,std::array<Ring,5>{{
            {{0,-.014f,0},.046f},{{0,.022f,0},.039f},{{0,.051f,-.004f},.026f},
            {{0,.073f,-.003f},.022f},{{0,float(Bird::throat),0},.023f}
        }});
        break;
    case Bird::Tail:
        for(int i=-4;i<=4;++i) {
            float u=i*.25f;
            vane(m,{u*.023f,.013f,0},{u*.041f,-.004f*u*u,-.099f+.015f*u*u},.0095f,2.f*(i+4));
        }
        break;
    case Bird::LeftLeg: case Bird::RightLeg:
        tube(m,leg,std::array<Ring,4>{{
            {{},.013f},{{0,.039f,0},.0085f},{{0,.056f,0},.0047f},
            {{0,float(Bird::upper),0},.0041f}
        }});
        break;
    case Bird::LeftShin: case Bird::RightShin:
        tube(m,leg,std::array<Ring,3>{{
            {{0,-.003f,0},.005f},{{0,.009f,0},.0037f},{{0,float(Bird::lower),0},.0029f}
        }});
        break;
    case Bird::LeftFoot: case Bird::RightFoot:
        for(int i=-1;i<=1;++i) {
            tube(m,leg,std::array<Ring,3>{{
                {{},.0029f},{{i*.011f,-.002f,.014f},.0019f},
                {{i*.023f,-.004f,.042f-.012f*i*i},.0007f}
            }});
        }
        tube(m,leg,std::array<Ring,2>{{{{},.002f},{{0,-.003f,-.012f},.0007f}}});
        break;
    case Bird::LeftWing: case Bird::RightWing:
        flightFeathers(m,joint==Bird::LeftWing?-1.f:1.f,false);
        break;
    case Bird::LeftHand: case Bird::RightHand:
        flightFeathers(m,joint==Bird::LeftHand?-1.f:1.f,true);
        break;
    }
}
} // namespace tl::canopy
