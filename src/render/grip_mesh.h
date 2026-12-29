#pragma once
#include "core/math.h"
#include "physics/engine/grip.h"
#include <array>
#include <cstdint>
#include <vector>

namespace tl {

// Positions, normals and contact response use the same dimensions as the
// gameplay hand. The last two attributes match the solid debris stream.
struct GripMesh {
    struct Vertex { V3 p,n,uvWet,info; };
    static_assert(sizeof(Vertex)==48);
    std::vector<Vertex> vertices;
    std::vector<uint32_t> indices;

    void build(const phys::GripPose& pose,float wetness){
        vertices.clear();
        indices.clear();
        const size_t count=std::min<size_t>(pose.count,pose.hands.size());
        vertices.reserve(2200*count);
        indices.reserve(12000*count);
        wet=clampf(wetness,0,1);
        for(size_t i=0;i<count;++i){
            const auto& h=pose.hands[i];
            sleeve(h);
            auto begin=offset();
            palm(h);
            auto thumb=offset();
            finger(h,0);
            thumbWeb(h,begin,thumb);
            for(int digit=1;digit<5;++digit) finger(h,digit);
        }
    }

private:
    using Hand=phys::GripHand;
    float wet=0;
    static V3 v(phys::rd::Vec3 a){return {float(a.x),float(a.y),float(a.z)};}
    static float sq(float x){return x*x;}
    static V3 unit(V3 direction,V3 fallback){
        float l=dot(direction,direction);
        return l>1e-12f ? direction/std::sqrt(l) : fallback;
    }
    struct Frame { V3 across,back; };
    static Frame frame(V3 tangent,V3 across,V3 out,bool reverse){
        V3 back=unit(cross(tangent,across)*(reverse?-1.f:1.f),out);
        return {cross(back,tangent)*(reverse?-1.f:1.f),back};
    }
    uint32_t offset() const {return uint32_t(vertices.size());}
    void vertex(V3 p,V3 n,float u,float t,float material,float tone,float relief){
        vertices.push_back({p,n,{u,t,wet},{material,tone,relief}});
    }
    void triangle(uint32_t a,uint32_t b,uint32_t c,bool reverse){
        indices.push_back(a);
        indices.push_back(reverse?c:b);
        indices.push_back(reverse?b:c);
    }
    template<int sides,class Emit> void ring(Emit emit){
        // Keep the UV seam underneath the arm or against the held object.
        static const auto circle=[]{
            std::array<V2,sides> a{};
            for(int j=0;j<sides;++j){
                float phi=TAU*j/sides;
                a[j]={std::sin(phi),-std::cos(phi)};
            }
            return a;
        }();
        for(int j=0;j<=sides;++j){
            V2 p=circle[j%sides];
            emit(p.x,p.y,float(j)/sides);
        }
    }
    // Central differences preserve the shape of the changing cross section.
    // Both seam vertices use the same neighbours. Blend with the section
    // direction to soften creases on the palm and outer finger joints.
    template<int sides>
    void loft(uint32_t start,bool reverse,V3 bottom,V3 top,float soften=0.2f){
        constexpr int pitch=sides+1;
        int rows=int(offset()-start)/pitch;
        uint32_t end=start+(rows-1)*pitch;
        for(int r=0;r<rows;++r){
            uint32_t base=start+r*pitch;
            for(int s=0;s<=sides;++s){
                uint32_t a=base+s;
                auto& vertex=vertices[a];
                V3 u=vertices[base+(s+1)%sides].p-vertices[base+(s+sides-1)%sides].p;
                V3 t=(r+1<rows?vertices[a+pitch].p:top)-
                     (r>0?vertices[a-pitch].p:bottom);
                auto normal=unit(cross(u,t)*(reverse?-1.f:1.f),vertex.n);
                vertex.n=unit(mix(normal,vertex.n,soften),vertex.n);
                if(s==sides || r+1==rows) continue;
                triangle(a,a+1,a+pitch,reverse);
                triangle(a+pitch,a+1,a+pitch+1,reverse);
            }
        }
        uint32_t cap=offset();
        auto a=vertices[start],b=vertices[end];
        a.p=bottom;b.p=top;
        auto center=[&](uint32_t i){return (vertices[i].p+vertices[i+sides/2].p)*0.5f;};
        a.n=unit(bottom-center(start+pitch),{-1,0,0});
        b.n=unit(top-center(end-pitch),{1,0,0});
        vertices.push_back(a); vertices.push_back(b);
        for(int s=0;s<sides;++s){
            triangle(cap,start+s+1,start+s,reverse);
            triangle(cap+1,end+s,end+s+1,reverse);
        }
    }

    void sleeve(const Hand& h){
        V3 elbow=v(h.elbow),cuff=v(h.cuff),axis=normalize(cuff-elbow);
        auto [A,D]=frame(axis,v(h.across),-v(h.normal),h.left);
        float size=length(cuff-elbow);
        // Two oblique compression folds accumulate against the cuff. An
        // oval profile broadens over the forearm muscle below the elbow.
        struct Section {float t,fullness,fold;};
        static constexpr Section profile[]={
            {-0.65f,1.11f,0},{-0.2f,1.10f,0.1f},{0,1.12f,0.4f},
            {0.15f,1.16f,0.5f},{0.38f,1.14f,0.4f},{0.51f,1.10f,0.6f},
            {0.59f,1.06f,0.9f},{0.65f,1.15f,1},{0.72f,1.04f,1},
            {0.76f,1.11f,0.8f},{0.82f,1.16f,0.6f},{0.856f,1.07f,0.4f},
            {0.88f,1.0f,0.2f},{0.94f,0.93f,0}};
        auto start=offset();
        for(auto [t,fullness,fold]:profile){
            float radius=mixf(float(h.elbowRadius),float(h.cuffRadius),std::max(0.f,t))*fullness;
            ring<16>([&](float x,float y,float u){
                float bias=0.009f*fold*(x+0.45f*y);
                float rumple=(x*y*(2*x*x-1)+0.26f*x)*fold;
                V3 normal=A*x+D*y;
                V3 p=elbow+axis*(size*t+bias)+
                     (A*(1.04f*x)+D*(0.93f*y))*(radius+rumple*0.006f);
                vertex(p,normal,u*0.263f,t*size,2,0,clampf(fullness-0.13f+rumple*0.08f,0,1));
            });
        }
        loft<16>(start,h.left,elbow-axis*(0.70f*size),elbow+axis*(0.97f*size),0.12f);

        // A sewn band rolls inward around the exposed wrist. Carry the
        // hidden inner edge below the skin to avoid a daylight gap.
        start=offset();
        static constexpr V2 band[]={{-0.031f,0.96f},{-0.028f,1.08f},{-0.024f,1.09f},
            {-0.021f,1.05f},{-0.006f,1.02f},{0,1.03f},{0.003f,0.96f},{0.0035f,0.60f}};
        for(auto [t,scale]:band){
            ring<16>([&](float x,float y,float u){
                V3 normal=A*x+D*y;
                V3 p=cuff+axis*(t+0.002f*x)+
                     (A*(1.04f*x)+D*(0.93f*y))*(scale*float(h.cuffRadius));
                vertex(p,normal,0.236f*u,t,3,0,t>0.003f?0.42f:0.96f);
            });
        }
        loft<16>(start,h.left,cuff-axis*0.032f,cuff+axis*0.004f);
    }
    void palm(const Hand& h){
        V3 wrist=v(h.wrist),axis=normalize(wrist-v(h.cuff));
        V3 P=v(h.palm),F=v(h.forward),out=-v(h.normal),across=v(h.across);
        V3 knuckles{};
        for(int d=1;d<5;++d) knuckles+=v(h.fingers[d].joint[0])*0.25f;
        struct Section {V3 center;float turn,width,depth,thenar,ridge,ao;};
        // Distribute wrist rotation over both sides of the joint. At
        // full extension a sharp turn folds the inner rings into the cuff.
        const Section sections[]={
            {wrist-axis*0.054f,0,0.031f,0.024f,0,0,0.35f},
            {wrist-axis*0.042f,0,0.030f,0.022f,0,0,0.60f},
            {wrist-axis*0.035f,0.08f,0.029f,0.021f,0,0,0.88f},
            {wrist-axis*0.019f,0.26f,0.028f,0.020f,0,0.1f,0.94f},
            {wrist-axis*0.007f,0.415f,0.027f,0.019f,0,0.2f,0.87f},
            {wrist,0.50f,0.028f,0.018f,0,0.3f,0.97f},
            {mix(wrist,P,0.32f),0.67f,0.034f,0.019f,0.4f,0.4f,0.99f},
            {mix(wrist,P,0.64f),0.84f,0.038f,0.018f,1,0.55f,0.98f},
            {P,1,0.040f,0.016f,0.95f,0.7f,0.98f},
            {mix(P,knuckles,0.35f),1,0.041f,0.014f,0.45f,0.8f,0.98f},
            {mix(P,knuckles,0.68f),1,0.040f,0.012f,0.20f,0.95f,0.97f},
            {mix(P,knuckles,0.90f),1,0.039f,0.011f,0.05f,1,0.96f},
            {knuckles+F*0.001f,1,0.038f,0.010f,0,1,0.92f},
            {knuckles+F*0.006f,1,0.034f,0.007f,0,0.75f,0.70f}};
        auto start=offset();
        for(auto [center,turn,w,d,thenar,ridge,ao]:sections){
            auto [A,D]=frame(unit(mix(axis,F,turn),F),across,out,h.left);
            ring<24>([&](float x,float y,float u){
                // Rounded trapezoid with an oblique heel, a fuller muscle
                // under the thumb and a hollow between the two palm pads.
                float a=x*(1+0.19f*(1-x*x)*turn);
                float z=y*(1+0.30f*(1-y*y)*turn);
                float thumb=thenar*sq(std::max(0.f,x));
                float h0=d*z*(1+0.11f*a);
                float cords=0;
                for(float k:{-0.73f,-0.25f,0.25f,0.73f}){
                    float q=std::max(0.f,1-14*sq(a-k));
                    cords+=q*q;
                }
                h0+=0.0019f*ridge*cords*std::max(0.f,y);
                h0+=0.002f*thenar*std::max(0.f,-y)*(1-2*a*a);
                float pad=thenar*std::max(0.f,-y)*std::max(0.f,1-3*sq(a-0.47f));
                V3 p=center+A*(w*a+0.004f*thumb)+D*(h0-0.002f*thumb-0.006f*pad);
                p+=F*(0.004f*ridge*std::min(a,0.f)+0.003f*ridge*cords-0.004f*pad);
                auto normal=unit(A*(0.60f*x)+D*y,D);
                float tone=clampf(0.52f+0.43f*y+0.11f*ridge*cords,0,1);
                vertex(p,normal,0.183f*u,dot(center-wrist,F),0,tone,
                       ao*(1-0.09f*std::max(0.f,-y)));
            });
        }
        loft<24>(start,h.left,wrist-axis*0.056f,knuckles+F*0.008f,0.27f);
    }

    // Blend the skin normals over the saddle where the broad base of the
    // thumb emerges from the thenar pad. Keep the free joint and nail
    // independent so opposition never stretches the palm across the grip.
    void thumbWeb(const Hand& h,uint32_t begin,uint32_t thumb){
        V3 A=v(h.across),D=-v(h.normal),T=v(h.forward),P=v(h.palm);
        V3 a=v(h.fingers[0].joint[0]),link=v(h.fingers[0].joint[1])-a;
        float inv=1.f/std::max(1e-10f,dot(link,link));
        auto blend=[](Vertex& v,V3 n,float strength){
            float agreement=smoothstep(-0.15f,0.35f,dot(n,v.n));
            v.n=unit(mix(v.n,n,0.50f*strength*agreement),v.n);
            v.info.y=mixf(v.info.y,0.45f,strength*0.55f);
        };
        for(auto i=begin;i<thumb;++i){
            auto& vert=vertices[i];
            V3 diff=vert.p-a;
            float t=clampf(dot(diff,link)*inv,0,1);
            diff=diff-link*t;
            float d=dot(diff,diff);
            if(d>0.0009f) continue;
            float distance=std::sqrt(d);
            float fade=(1-smoothstep(0.003f,0.014f,std::abs(distance-0.014f)))*
                       (1-smoothstep(0.55f,1.f,t));
            blend(vert,diff/std::max(distance,1e-6f),fade);
        }
        for(auto i=thumb;i<thumb+6*13;++i){
            auto& vert=vertices[i];
            V3 diff=vert.p-P;
            float x=dot(diff,A)/0.043f,y=dot(diff,D)/0.020f,z=dot(diff,T)/0.047f;
            V3 n=unit(A*(0.47f*x)+D*y+T*(0.42f*z),vert.n);
            float fade=1-smoothstep(0.22f,0.80f,std::abs(std::sqrt(x*x+y*y+z*z)-1));
            blend(vert,n,fade);
        }
    }

    // A thin, curved plate follows the distal phalanx. The rounded
    // cuticle root and wider free edge share the local finger frame.
    void nail(V3 base,V3 tangent,V3 A,V3 D,float length,float r0,float r1,
              bool thumb,bool reverse){
        const int width=7,rows=6;
        for(int j=0;j<rows;++j){
            float t=float(j)/(rows-1);
            for(int i=0;i<width;++i){
                float x=2.f*i/(width-1)-1;
                float arch=t+(0.165f-0.28f*t)*sq(x);
                float along=mixf(length*(thumb?0.30f:0.35f),length+0.21f*r1,arch);
                float r=mixf(r0,r1,std::min(along/length,1.f));
                float lateral=x*(thumb?0.75f:0.69f)*(1-0.26f*sq(2*t-1));
                float crown=std::sqrt(1-sq(lateral));
                float height=r*(0.91f*crown+0.035f)+0.00014f;
                V3 p=base+tangent*along+A*(r*lateral)+D*height;
                V3 normal=unit(A*(0.93f*lateral)+D*crown+tangent*((r0-r1)/length+0.09f*t),D);
                vertex(p,normal,0.5f+0.5f*x,t,1,thumb?1.f:0.f,1);
                if(!i || !j) continue;
                uint32_t k=offset()-1;
                triangle(k-width-1,k-width,k,!reverse);
                triangle(k-width-1,k,k-1,!reverse);
            }
        }
    }

    void finger(const Hand& h,int digit){
        const auto& f=h.fingers[digit];
        bool thumb=digit==0,reverse=h.left!=thumb;
        V3 A=v(h.across),O=-v(h.normal);
        V3 point[4],dir[3];
        float radius[4],span[3],distance[4]{};
        for(int j=0;j<4;++j){
            point[j]=v(f.joint[j]);
            radius[j]=float(f.radius[j]);
            if(j==0) continue;
            V3 segment=point[j]-point[j-1];
            dir[j-1]=unit(segment,v(h.forward));
            span[j-1]=length(segment);
            distance[j]=distance[j-1]+span[j-1];
        }
        // Round the hinge with a pair of rings on either side of it.
        // Slightly fuller pads and a flatter back leave room for the nail.
        struct Slice {int segment;float u,width,depth,bend,fold;};
        static constexpr Slice section[]={
            {0,-0.34f,0.82f,0.84f,0,0.76f},{0,-0.15f,1.06f,1.09f,0,0.94f},
            {0,0.00f,1.08f,1.10f,0,1},{0,0.20f,1,1,0,0.94f},
            {0,0.51f,0.93f,0.94f,0,1},{0,0.72f,0.96f,0.96f,0.02f,0.98f},
            {0,1,1.04f,1.08f,0.5f,0.92f},{1,0.37f,0.96f,0.97f,0,0.98f},
            {1,0.55f,0.92f,0.94f,0,1},{1,0.74f,0.96f,0.97f,0.06f,0.96f},
            {1,1,1.01f,1.03f,0.5f,0.90f},{2,0.23f,0.98f,0.94f,0,0.97f},
            {2,0.40f,1,0.91f,0,1},{2,0.70f,1,0.91f,0,1},
            {2,1,1,0.91f,0,0.98f},{2,1.44f,0.89f,0.81f,0,0.99f},
            {2,1.77f,0.63f,0.57f,0,0.98f},{2,1.94f,0.34f,0.30f,0,0.97f}};
        float pressure=clampf(float(f.normalN)/17.f,0,1);
        V3 contact=v(f.contact);
        auto start=offset();
        Frame distal{};
        for(auto [j,t,width,depth,bend,fold]:section){
            float delta=t<=1?t*span[j]:span[j]+(t-1)*radius[3];
            float r=mixf(radius[j],radius[j+1],clampf(t,0,1));
            V3 p=point[j]+dir[j]*delta;
            if(j==0 && t<0){
                // Hide the roots within the metacarpal arch.
                if(thumb) p+=A*(t*0.016f);
                else p+=O*(std::abs(t)*0.007f);
            }
            if(thumb && j==0){
                float mound=smoothstep(-0.36f,0.2f,t)*(1-smoothstep(0.24f,1.f,t));
                width+=0.45f*mound;
                depth+=0.27f*mound;
                p+=A*(-0.003f*mound);
            }
            V3 tangent=dir[j];
            if(j<2 && bend>0) tangent=unit(mix(tangent,dir[j+1],bend),tangent);
            if(j>0 && t<0.4f) tangent=unit(mix(dir[j-1],dir[j],0.78f),tangent);
            Frame axes=frame(tangent,A,O,reverse);
            // Thumb opposition rolls its nail toward the index side.
            if(thumb){
                V3 back=axes.back*0.9396926f+axes.across*0.3420201f;
                axes.across=axes.across*0.9396926f-axes.back*0.3420201f;
                axes.back=back;
            }
            if(j==2) distal=axes;
            float support=f.touching?std::max(0.f,1-1400*dot(p-contact,p-contact)):0;
            float bendShadow=(1-fold)*(1+0.45f*std::min(1.f,float(f.flexion[j])));
            ring<12>([&](float x,float y,float u){
                float pad=std::max(0.f,-y);
                float fullness=j==2?0.14f:0.05f;
                float dy=depth*y*(1+fullness*pad-0.07f*support*pad);
                auto normal=axes.across*x+axes.back*y;
                V3 skin=p+axes.across*(r*width*x)+axes.back*(r*dy);
                float tone=0.44f+0.35f*y+(j==2?0.07f:0.f);
                float relief=1-bendShadow*(0.75f+pad)-0.14f*support+0.39f*support*pad*pressure;
                vertex(skin,normal,TAU*radius[0]*u,distance[j]+delta,0,tone,relief);
            });
        }
        V3 end=point[3]+dir[2]*radius[3];
        V3 base=point[0]-dir[0]*(0.4f*span[0])-(thumb?A*0.006f:V3{});
        loft<12>(start,reverse,base,end,0.14f);
        nail(point[2],dir[2],distal.across,distal.back,span[2],radius[2],radius[3],thumb,reverse);
    }
};
} // namespace tl
