#include "physics/engine/fabric.h"
#include "physics/engine/timestep.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace tl::phys {
using namespace rd;
namespace {
bool bounded(Vec3 v, double limit=1e8){
    return std::abs(v.x)<=limit && std::abs(v.y)<=limit && std::abs(v.z)<=limit;
}
bool valid(const Fabric::Material& m){
    return m.arealMass>=0.001 && m.arealMass<=100 && m.capacity>=0 && m.capacity<=100 &&
        m.dryingTime>=0.01 && m.dryingTime<=1e9 && m.warp>0 && m.warp<=1e9 &&
        m.weft>0 && m.weft<=1e9 && m.shear>=0 && m.shear<=1e9 &&
        m.bending>=0 && m.bending<=1e6 && m.normalDrag>=0 && m.normalDrag<=10 &&
        m.skinDrag>=0 && m.skinDrag<=10 && m.tearStrain>=0 && m.tearStrain<=10 &&
        m.tearTime>0 && m.tearTime<=1e9 && m.contactRadius>=0 && m.contactRadius<=1 &&
        m.friction>=0 && m.friction<=10;
}
}

bool Fabric::grid(Vec3 o,Vec3 u,Vec3 v,int x,int y,unsigned mask){
    const double a=length(u), b=length(v);
    if(!bounded(o) || x<1 || y<1 || x>64 || y>64 || mask>Border ||
       !(a>=0.001*x && a<=1e4 && b>=0.001*y && b<=1e4) ||
       std::abs(dot(u,v))>1e-8*a*b || !valid(material)) return false;
    origin=o; axisU=u; axisV=v; nx=x; ny=y; pins=mask;
    phase=0; ticks=dropped=0;
    cells.resize(nx*ny);
    seams.clear();
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i){
        const int q=j*nx+i;
        if(i+1<nx) seams.push_back({q,q+1,true});
        if(j+1<ny) seams.push_back({q,q+nx,false});
    }
    rebuild(false);
    return true;
}

bool Fabric::shelter(Vec3 base){
    // The sheet lies above the rafters and is laced along all four beams.
    return grid(base+Vec3{-1.04,1.812+0.51*0.92,-0.92},
                {2.08,0,0},{0,-0.51*1.84,1.84},10,10,Border);
}

void Fabric::rebuild(bool split){
    // Each corner initially belongs to one panel. Weld across intact seams only.
    // Splitting a joint copies its velocity and absorbed mass per area.
    const double du=length(axisU)/nx, dv=length(axisV)/ny, area=du*dv;
    std::vector<int> parent(maxNodes()), lookup(maxNodes(),-1);
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int a){
        while(parent[a]!=a) a=parent[a]=parent[parent[a]];
        return a;
    };
    for(auto& s:seams) if(s.damage<1){
        const int k=s.acrossU ? 1 : 2;
        for(int edge:{0,3-k})
            parent[root(4*s.right+edge)]=root(4*s.left+edge+k);
    }
    auto old=std::move(nodes);
    nodes.clear();
    nodes.reserve((nx+1)*(ny+1));
    for(int j=0;j<=ny;++j) for(int i=0;i<=nx;++i){
        for(int c=0;c<4;++c){
            const int x=i-(c&1), y=j-(c>>1);
            if(x<0 || x>=nx || y<0 || y>=ny) continue;
            const int q=y*nx+x;
            auto& id=lookup[root(4*q+c)];
            if(id<0){
                id=int(nodes.size());
                Node n;
                n.u=double(i)/nx; n.v=double(j)/ny;
                n.pinned=(i==0 && (pins&U0)) || (i==nx && (pins&U1)) ||
                         (j==0 && (pins&V0)) || (j==ny && (pins&V1));
                if(split){
                    const auto& previous=old[cells[q][c]];
                    n.pos=previous.pos; n.vel=previous.vel; n.water=previous.water;
                }else n.pos=origin+n.u*axisU+n.v*axisV;
                nodes.push_back(n);
            }
            cells[q][c]=id;
            nodes[id].area+=0.25*area;
        }
    }
    work.resize(nodes.size());
    links.clear(); bends.clear(); indices.clear();
    std::map<std::pair<int,int>,size_t> existing;
    auto spring=[&](int a,int b,double rest,double k){
        if(k==0) return;
        auto [entry,inserted]=existing.emplace(std::make_pair(a,b),links.size());
        if(inserted) links.push_back({a,b,rest,k});
        else links[entry->second].k+=k;
    };
    const double diagonal=std::hypot(du,dv);
    // Match the work done by small simple shear across this panel with
    // the extension of its two diagonals, including non-square panels.
    const double shear=0.5*material.shear*diagonal*diagonal/area;
    for(auto [a,b,c,d]:cells){
        for(int i:{a,c,b,b,c,d}) indices.push_back(uint32_t(i));
        spring(a,b,du,0.5*material.warp*dv/du);
        spring(c,d,du,0.5*material.warp*dv/du);
        spring(a,c,dv,0.5*material.weft*du/dv);
        spring(b,d,dv,0.5*material.weft*du/dv);
        spring(a,d,diagonal,shear);
        spring(b,c,diagonal,shear);
    }
    // Integrate the squared second spatial difference along warp and weft.
    // Broken seams transmit neither curvature constraints nor traction.
    if(material.bending>0) for(auto& s:seams) if(s.damage<1){
        const auto& a=cells[s.left]; const auto& b=cells[s.right];
        const int k=s.acrossU ? 1 : 2;
        const double l=s.acrossU ? du : dv;
        for(int e:{0,3-k}) bends.push_back({a[e],a[e+k],b[e+k],
            0.5*material.bending*area/(l*l*l*l)});
    }
    // Components only change on seam rupture. Reuse the weld scratch
    // space to label every panel still carrying a load to a fixed rim.
    std::iota(parent.begin(),parent.end(),0);
    for(const auto& c:cells){
        const int id=root(c[0]);
        for(int i:c) parent[root(i)]=id;
    }
    for(size_t i=0;i<nodes.size();++i) if(nodes[i].pinned) nodes[root(int(i))].attached=true;
    for(size_t i=0;i<nodes.size();++i) nodes[i].attached=nodes[root(int(i))].attached;
    normals();
}

void Fabric::normals(){
    for(auto& n:nodes) n.normal={};
    for(auto& c:cells){
        Vec3 areaVector=0.125*cross(nodes[c[2]].pos-nodes[c[1]].pos,
                                  nodes[c[3]].pos-nodes[c[0]].pos);
        for(int i:c) nodes[i].normal+=areaVector;
    }
    const Vec3 rest=normalized(cross(axisV,axisU));
    for(size_t i=0;i<nodes.size();++i){
        auto& n=nodes[i];
        work[i].area=length(n.normal);
        n.normal=work[i].area>1e-15 ? n.normal/work[i].area : rest;
    }
}

void Fabric::solve(){
    // Small-step XPBD, one projection per constraint per prediction. The
    // multiplier starts at zero on each substep. Compliance is in l.scale.
    for(const auto& l:links){
        const double wa=work[l.a].inverseMass, wb=work[l.b].inverseMass;
        if(wa+wb==0) continue;
        Vec3& a=nodes[l.a].pos; Vec3& b=nodes[l.b].pos;
        const Vec3 edge=b-a;
        const double d=length(edge);
        if(d<1e-12) continue;
        const Vec3 correction=edge*(l.scale*(l.rest/d-1));
        a-=wa*correction; b+=wb*correction;
    }
    for(const auto& l:bends){
        const double wa=work[l.a].inverseMass, wb=work[l.b].inverseMass, wc=work[l.c].inverseMass;
        Vec3& a=nodes[l.a].pos; Vec3& b=nodes[l.b].pos; Vec3& c=nodes[l.c].pos;
        const Vec3 delta=l.scale*(2*b-a-c);
        a+=wa*delta; b-=2*wb*delta; c+=wc*delta;
    }
}

bool Fabric::damage(){
    if(material.tearStrain<=0) return false;
    bool split=false;
    const double dx=length(axisU)/nx,dy=length(axisV)/ny;
    for(auto& s:seams){
        if(s.damage>=1) continue;
        const auto& a=cells[s.left]; const auto& b=cells[s.right];
        const int k=s.acrossU ? 1 : 2;
        double tension=0;
        for(int e:{0,3-k}){
            const Vec3 p=nodes[a[e+k]].pos;
            tension+=length(nodes[a[e]].pos-p)+length(nodes[b[e+k]].pos-p);
        }
        double strain=tension/(4*(s.acrossU ? dx : dy))-1;
        if(strain<=material.tearStrain) continue;
        const double excess=strain/material.tearStrain-1;
        s.damage=std::min(1.,s.damage+interval*excess*excess/material.tearTime);
        if(s.damage>=1) split=true;
    }
    return split;
}

namespace {
// Integrate quadratic drag exactly over one substep for a fixed local normal,
// area and fluid velocity. Even a storm cannot accelerate a free point past
// the gust velocity by overshooting an explicit drag step.
Vec3 flowDrag(Vec3 relative,Vec3 normal,double scale,const Fabric::Material& m){
    const double vn=dot(relative,normal);
    Vec3 tangent=relative-vn*normal;
    const double n=scale*m.normalDrag*std::abs(vn), t=scale*m.skinDrag*length(tangent);
    return vn*(n/(1+n))*normal+(t/(1+t))*tangent;
}
void resolve(Fabric::Node& n,Vec3 normal,double depth,Vec3 velocity,double friction){
    if(!(depth>0) || !std::isfinite(depth) || !bounded(normal)) return;
    normal=normalized(normal);
    n.pos+=depth*normal;
    Vec3 relative=n.vel-velocity;
    double approach=-dot(relative,normal);
    if(approach<=0) return;
    relative+=approach*normal;
    const double scale=std::max(0.,1-friction*approach/std::max(1e-12,length(relative)));
    n.vel=velocity+scale*relative;
}
// Reject fast travel in empty space with one enclosing sphere. On a hit,
// sample the swept path at no more than one radius apart up to a finite
// work limit, then slide the endpoint along the first obstructing face.
void slide(Fabric::Node& n,Vec3 start,const SceneQuery& scene,double radius,double friction){
    if(!scene.overlap || radius<=0) return;
    Obstacle hit;
    const Vec3 path=n.pos-start;
    const double dist=length(path);
    if(dist>radius){
        if(!scene.overlap(scene.user,start+0.5*path,radius+0.5*dist,hit)) return;
        const int count=int(std::min(48.,std::ceil(dist/radius)));
        for(int i=1;i<count;++i){
            const Vec3 probe=start+path*(double(i)/count);
            if(!scene.overlap(scene.user,probe,radius,hit)) continue;
            const double depth=hit.penetration+dot(probe-n.pos,hit.normal);
            if(depth<=0) continue;
            resolve(n,hit.normal,depth,{},friction);
            break;
        }
    }
    if(scene.overlap(scene.user,n.pos,radius,hit))
        resolve(n,hit.normal,hit.penetration,{},friction);
}
}

void Fabric::tick(const SceneQuery& scene,Vec3 wind,double rain,int substeps){
    const double gravity=std::isfinite(scene.gravity) ? std::clamp(scene.gravity,0.,1e5) : 0;
    const double drying=std::exp(-interval*(1+0.22*length(wind))/material.dryingTime);
    const double radius=material.contactRadius;
    const double step=interval/substeps;
    for(size_t i=0;i<nodes.size();++i){
        auto& n=nodes[i]; auto& w=work[i];
        const double dryWater=n.water*drying;
        const double projected=w.area*std::abs(n.normal.y);
        n.water=std::min(material.capacity,dryWater+interval*rain*projected/n.area);
        const double massPerArea=material.arealMass+n.water;
        w.inverseMass=n.pinned ? 0 : 1/(n.area*massPerArea);
        if(n.pinned) continue;
        w.start=n.pos;
        // Water that evaporates carries the velocity of the sheet. Newly
        // captured rain brings its own downward momentum.
        n.vel+=(Vec3{0,-5,0}-n.vel)*((n.water-dryWater)/massPerArea);
    }
    // Water changes mass once per tick. Share the inverse effective mass
    // over every projection until that mass changes again.
    const double invDt2=1/(step*step);
    for(auto& l:links)
        l.scale=1/(work[l.a].inverseMass+work[l.b].inverseMass+invDt2/l.k);
    for(auto& l:bends)
        l.scale=1/(work[l.a].inverseMass+4*work[l.b].inverseMass+
                   work[l.c].inverseMass+invDt2/l.k);
    for(int k=0;k<substeps;++k){
        for(size_t i=0;i<nodes.size();++i){
            auto& n=nodes[i]; auto& w=work[i];
            if(n.pinned) continue;
            w.before=n.pos;
            n.vel.y-=gravity*step;
            n.vel+=flowDrag(wind-n.vel,n.normal,0.5*1.225*step*w.area*w.inverseMass,material);
            n.pos+=step*n.vel;
        }
        solve();
        for(size_t i=0;i<nodes.size();++i) if(!nodes[i].pinned)
            nodes[i].vel=(nodes[i].pos-work[i].before)/step;
    }
    for(size_t i=0;i<nodes.size();++i){
        auto& n=nodes[i];
        if(n.pinned) continue;
        // Kinematic upright capsule, followed by the rock mesh and terrain.
        // The displacements themselves are not converted to launch velocities.
        if(scene.walkerHeight>0){
            const double r=std::min(0.28,0.45*scene.walkerHeight);
            Vec3 c=scene.walkerFeet;
            c.y=std::clamp(n.pos.y,c.y+r,c.y+scene.walkerHeight-r);
            Vec3 d=n.pos-c;
            const double depth=r+radius-length(d);
            // A point on the capsule axis must escape sideways. A vertical
            // correction could leave it inside the cylindrical section.
            if(depth>0) resolve(n,safeNormalized(d,{1,0,0}),depth,scene.walkerVelocity,material.friction);
        }
        slide(n,work[i].start,scene,radius,material.friction);
        const auto s=scene.sample(n.pos.x,n.pos.z);
        Vec3 normal=normalized(s.normal);
        resolve(n,normal,radius-(n.pos.y-s.bed)*std::max(0.01,normal.y),{},material.friction);
        if(s.depth>0 && s.elevation()>n.pos.y && bounded(s.current,1e4)){
            const double absorbed=material.capacity-n.water;
            n.water=material.capacity;
            const double massPerArea=material.arealMass+n.water;
            n.vel+=(s.current-n.vel)*(absorbed/massPerArea);
            n.vel+=flowDrag(s.current-n.vel,n.normal,0.5*1000*interval*work[i].area/
                            (n.area*massPerArea),material);
        }
    }
    if(damage()) rebuild(true);
    else normals();
    ++ticks;
}

void Fabric::advance(double elapsed,const SceneQuery& scene,Vec3 wind,double rain,int substeps){
    if(nodes.empty() || !bounded(wind,1e4) || !std::isfinite(rain)) return;
    int count=consumeTicks(phase,elapsed,interval,30,&dropped);
    for(int i=0;i<count;++i) tick(scene,wind,std::max(0.,rain),std::clamp(substeps,4,32));
}

void Fabric::translate(Vec3 offset){
    if(!bounded(origin+offset)) return;
    origin+=offset;
    for(auto& n:nodes) n.pos+=offset;
    normals();
}

void Fabric::follow(const Mount& before,const Mount& after){
    // Transport the sagged sheet without stretching it or picking up
    // detached shreds. A stationary support adds no integration error.
    if(lengthSq(after.corner-before.corner)+lengthSq(after.u-before.u)+lengthSq(after.v-before.v)==0) return;
    const Vec3 u=normalized(before.u),v=normalized(before.v),w=cross(u,v);
    const Vec3 a=normalized(after.u),b=normalized(after.v),c=cross(a,b);
    auto rotate=[&](Vec3 d){return a*dot(u,d)+b*dot(v,d)+c*dot(w,d);};
    for(auto& n:nodes) if(n.attached){
        if(n.pinned) n.pos=after.point(n.u,n.v);
        else {
            n.pos=after.corner+rotate(n.pos-before.corner);
            n.vel=rotate(n.vel);
        }
    }
    normals();
}

Fabric::Supported Fabric::supported() const{
    Supported load;
    double area=0,connected=0;
    for(const auto& n:nodes){
        area+=n.area;
        if(!n.attached) continue;
        connected+=n.area;
        load.massKg+=n.area*(n.water+material.arealMass);
    }
    if(area>0) load.fraction=std::clamp(connected/area,0.,1.);
    return load;
}

bool Fabric::covered(double x,double y,double z) const{
    // Intersect the same triangles submitted to the renderer with a vertical
    // half-ray. Folded and torn sheets can expose the nominal footprint.
    for(size_t i=0;i<indices.size();i+=3){
        const Vec3 a=nodes[indices[i]].pos;
        const Vec3 b=nodes[indices[i+1]].pos-a;
        const Vec3 c=nodes[indices[i+2]].pos-a;
        const double det=b.x*c.z-b.z*c.x;
        if(std::abs(det)<1e-14) continue;
        const double u=((x-a.x)*c.z-(z-a.z)*c.x)/det;
        const double v=((z-a.z)*b.x-(x-a.x)*b.z)/det;
        if(u>=-1e-10 && v>=-1e-10 && u+v<=1+1e-10 && y<a.y+u*b.y+v*c.y) return true;
    }
    return false;
}

size_t Fabric::ruptures() const{
    return std::count_if(seams.begin(),seams.end(),[](const Seam& s){return s.damage>=1;});
}
double Fabric::wetness() const{
    double capacity=0,water=0;
    for(const auto& n:nodes){ capacity+=n.area*material.capacity; water+=n.area*n.water; }
    return capacity>0 ? std::clamp(water/capacity,0.,1.) : 0;
}
double Fabric::massKg() const{
    double m=0;
    for(const auto& n:nodes) m+=n.area*(n.water+material.arealMass);
    return m;
}
double Fabric::maxStrain() const{
    double result=0;
    for(const auto& l:links)
        result=std::max(result,length(nodes[l.b].pos-nodes[l.a].pos)/l.rest-1);
    return result;
}
double Fabric::energyJ(double gravity) const{
    double e=0;
    for(const auto& n:nodes)
        e+=n.area*(material.arealMass+n.water)*(0.5*lengthSq(n.vel)+gravity*n.pos.y);
    for(const auto& l:links){
        const double dl=length(nodes[l.b].pos-nodes[l.a].pos)-l.rest;
        e+=0.5*l.k*dl*dl;
    }
    for(const auto& b:bends)
        e+=0.5*b.k*lengthSq(nodes[b.a].pos-2*nodes[b.b].pos+nodes[b.c].pos);
    return e;
}

std::vector<double> Fabric::header() const{
    const auto& m=material;
    return {1.,double(nx),double(ny),double(pins),
        origin.x,origin.y,origin.z,axisU.x,axisU.y,axisU.z,axisV.x,axisV.y,axisV.z,
        m.arealMass,m.capacity,m.dryingTime,m.warp,m.weft,m.shear,m.bending,
        m.normalDrag,m.skinDrag,m.tearStrain,m.tearTime,m.contactRadius,m.friction};
}
std::vector<double> Fabric::snapshot() const{
    if(nodes.empty()) return {};
    auto state=header();
    state.reserve(state.size()+3+seams.size()+7*nodes.size());
    state.insert(state.end(),{phase,double(ticks),double(dropped)});
    for(auto& s:seams) state.push_back(s.damage);
    for(auto& n:nodes)
        state.insert(state.end(),{n.pos.x,n.pos.y,n.pos.z,n.vel.x,n.vel.y,n.vel.z,n.water});
    return state;
}
bool Fabric::restore(std::span<const double> state,const Mount* mount){
    if(nodes.empty()) return false;
    const auto tag=header();
    if(state.size()<tag.size()+3+seams.size()+7*size_t((nx+1)*(ny+1)) ||
       state.size()>tag.size()+3+seams.size()+7*maxNodes()) return false;
    for(double v:state) if(!std::isfinite(v)) return false;
    // Adding a sector offset before or after the local rafter offset can
    // differ by a few ulps. Only the three translated coordinates allow it.
    for(size_t k=0;k<tag.size();++k){
        const double tolerance=(k>=4 && k<7) ? 1e-8 : 0;
        if(std::abs(tag[k]-state[k])>tolerance) return false;
    }
    size_t i=tag.size();
    if(state[i]<0 || state[i]>=interval) return false;
    for(size_t k=i+1;k<=i+2;++k)
        if(state[k]<0 || state[k]>9007199254740991. || std::trunc(state[k])!=state[k]) return false;
    Fabric next=*this;
    next.origin={state[4],state[5],state[6]};
    next.phase=state[i++];
    next.ticks=uint64_t(state[i++]); next.dropped=uint64_t(state[i++]);
    for(auto& s:next.seams){
        s.damage=state[i++];
        if(s.damage<0 || s.damage>1) return false;
    }
    next.rebuild(false);
    if(i+7*next.nodes.size()!=state.size()) return false;
    for(auto& n:next.nodes){
        Vec3 p{state[i],state[i+1],state[i+2]};
        n.vel={state[i+3],state[i+4],state[i+5]};
        n.water=state[i+6];
        if(!bounded(p) || !bounded(n.vel,1e5) || n.water<0 || n.water>material.capacity) return false;
        if(n.pinned){
            const auto pin=mount ? mount->point(n.u,n.v) : n.pos;
            if(!(lengthSq(p-pin)<=1e-16) || lengthSq(n.vel)>0) return false;
        }
        n.pos=p;
        i+=7;
    }
    // Detached panels can travel far from the frame. Reject a corrupt
    // kilometre-long *connected* thread before it injects a huge impulse.
    for(const auto& l:next.links)
        if(length(next.nodes[l.a].pos-next.nodes[l.b].pos)>l.rest*100+10) return false;
    next.normals();
    *this=std::move(next);
    return true;
}

} // namespace tl::phys
