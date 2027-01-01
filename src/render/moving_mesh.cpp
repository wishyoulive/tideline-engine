#include "audio/moving_mesh.h"
#include <algorithm>
#include <cmath>

namespace tl {
namespace {
V3 position(const MovingMesh::Node& n){
    return {n.pos[0],n.pos[1],n.pos[2]};
}
V4 orientation(const MovingMesh::Node& n){
    const float* q=n.quat;
    float s=1/std::sqrt(std::max(1e-20f,q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]));
    return {s*q[0],s*q[1],s*q[2],s*q[3]};
}
V3 rotate(V4 q,V3 p){
    V3 axis{q.x,q.y,q.z};
    auto t=2*cross(axis,p);
    return p+t*q.w+cross(axis,t);
}
bool blade(float tissue){
    return tissue>0.5f && tissue<4.5f && tissue!=2.25f;
}
} // namespace

void MovingMesh::clearCanopy(){
    organOrder.clear();
    parts.clear();
    pages.clear();
    inspected=false;
}

void MovingMesh::trimCanopy(uint32_t retained){
    if(!retained){ clearCanopy(); return; }
    parts.resize(retained);
    const auto& last=parts.back();
    pages[last.page].local.resize(last.end);
    pages[last.page].faces.resize(last.start+last.count);
    // Reuse the allocated tail for the new instances and inspection.
    for(size_t i=last.page+1;i<pages.size();++i){
        pages[i].local.clear();
        pages[i].faces.clear();
    }
    organOrder.clear();
    inspected=false;
}

void MovingMesh::orderOrgan(uint32_t first,uint32_t end,float kgM2){
    for(auto i=first;i<end;++i){
        // Water loading changes even when local geometry stays identical.
        parts[i].kgM2=kgM2;
        organOrder.push_back(i);
    }
}

void MovingMesh::addOrgan(std::span<const float> v,std::span<const uint32_t> idx,float kgM2){
    // A palm frond spans metres and contains hundreds of triangles. Keep
    // adjacent leaflet strips together so one glancing ray need not pose
    // the entire palm (including every other frond at the same joint).
    if(idx.size()>60 && idx.front()<v.size()/12){
        float tissue=v[12*idx.front()+10];
        if(tissue>=3.25f && tissue<=3.375f){
            for(size_t i=0;i<idx.size();){
                if(idx[i]>=v.size()/12) return;
                // Three rachis segments or four adjacent pinnae.
                size_t count=std::min<size_t>(v[12*idx[i]+10]>=3.25f ? 18 : 60,idx.size()-i);
                append(v,idx.subspan(i,count),kgM2,nullptr);
                i+=count;
            }
            return;
        }
    }
    append(v,idx,kgM2,nullptr);
}

void MovingMesh::addTubes(std::span<const float> v,std::span<const uint32_t> idx,
                          std::span<const float> instances){
    for(size_t i=0;i+5<=instances.size();i+=5) append(v,idx,0,instances.data()+i);
}

void MovingMesh::inspection(std::span<const float> v,std::span<const uint32_t> idx){
    // The renderer replaces one carried fruit with a detailed close-up.
    if(inspected){
        auto& page=pages[parts.back().page];
        page.local.resize(parts.back().first);
        page.faces.resize(parts.back().start);
        parts.pop_back();
    }
    size_t before=parts.size();
    addOrgan(v,idx);
    inspected=parts.size()!=before;
}

void MovingMesh::append(std::span<const float> v,std::span<const uint32_t> idx,
                        float kgM2,const float* tube){
    if(idx.empty() || idx.size()%3) return;
    auto [lo,hi]=std::minmax_element(idx.begin(),idx.end());
    if(*hi>=v.size()/12) return;
    Part p{};
    p.node=uint32_t(tube ? tube[3] : v[*lo*12+8]);
    if(!parts.empty()){
        p.page=parts.back().page;
        if(pages[p.page].local.size()+(*hi-*lo+1)>Page::vertices) ++p.page;
    }
    if(p.page==pages.size()) pages.emplace_back();
    auto& local=pages[p.page].local;
    auto& faces=pages[p.page].faces;
    p.first=uint32_t(local.size());
    p.start=uint32_t(faces.size());
    p.kgM2=kgM2;
    if(tube){
        p.link=uint32_t(fractf(tube[4])*256);
        if(tube[0]<0) p.collar=std::max(0.11f,-0.8f*tube[0]);
    }
    float radius2=0;
    Box localBox;
    for(uint32_t i=*lo;i<=*hi;++i){
        const float* x=v.data()+12*i;
        V3 r{x[0],x[1],x[2]};
        if(tube){
            float radius=mixf(std::abs(tube[0]),tube[1],r.y);
            r={r.x*radius,r.y*tube[2],r.z*radius};
        }
        local.push_back({r,x[10],x[6],x[7]});
        localBox.point(r);
        if(blade(x[10])){
            p.sweep=std::max(p.sweep,(x[10]<2.1f ? 0.26f : 0.105f)*length(r));
            if(x[10]>=3 && x[10]<3.25f)
                p.twist=std::max(p.twist,0.037f*x[7]*x[7]*length(r));
        }else p.allBlades=false;
        p.clampHeight|=x[10]>0.5f;
        radius2=std::max(radius2,dot(r,r));
    }
    // Bound the second-order rotation and the rooted collar extension.
    p.radius=(p.collar ? 1.35f : 1.04f)*std::sqrt(radius2)+p.collar;
    p.end=uint32_t(local.size());
    p.centre=(localBox.hi+localBox.lo)*0.5f;
    p.extent=(localBox.hi-localBox.lo)*0.5f;
    if(tube){
        float b=std::abs(tube[0])*(p.collar ? 1.35f : 1);
        p.extent.x=p.extent.z=std::max(b,tube[1]);
        p.centre.x=p.centre.z=0;
        p.extent.y+=p.collar*0.5f;
        p.centre.y-=p.collar*0.5f;
    }
    for(auto i:idx) faces.push_back(p.first+(i-*lo));
    p.count=uint32_t(faces.size())-p.start;
    parts.push_back(p);
}

void MovingMesh::begin(std::span<const Node> nodes,Wind w,const void* user,
                       Ground ground,uint32_t held){
    pose=nodes;
    wind=w;
    groundUser=user;
    height=ground;
    actors.clear();
    actorGroups.clear();
    actorCells.clear();
    if(pose.empty()){ groups.clear(); cells.clear(); solidGroups.clear(); return; }
    for(auto& page:pages) page.posed.resize(page.local.size());
    groups.assign((parts.size()+groupSize-1)/groupSize,Box{});
    cells.assign((groups.size()+groupSize-1)/groupSize,Box{});
    solidGroups.assign(cells.size(),0);
    if(!inspected) held=UINT32_MAX;
    for(size_t i=0;i<parts.size();++i){
        auto& p=parts[partAt(i)];
        p.ready=false;
        p.box={};
        if(inspected && i+1==parts.size()) p.node=held;
        else if(p.node==held) continue;
        if(p.node>=pose.size()) continue;
        const auto& n=pose[p.node];
        if(!n.scale) continue; // removed or stowed
        p.refined=false;
        float r=p.radius*std::abs(n.scale)+0.0001f;
        V3 c=position(n);
        p.box={c-V3{r,r,r},c+V3{r,r,r}};
        size_t group=i/groupSize;
        groups[group].include(p.box);
        if(!p.sheetOnly()) solidGroups[group/groupSize]|=uint16_t(1u<<(group%groupSize));
        // First bound the clamp for a whole group. Only rays which
        // reach that group need the tighter per-organ height query.
        if(height && p.clampHeight && n.scale>0.5f) p.box.hi.y=1e30f;
    }
    for(size_t i=0;i<groups.size();++i){
        auto& box=groups[i];
        if(height && box.lo.x<=box.hi.x){
            float r=0.5f*std::max(box.hi.x-box.lo.x,box.hi.z-box.lo.z)+0.0001f;
            V3 c=0.5f*(box.lo+box.hi);
            box.hi.y=std::max(box.hi.y,height(groundUser,c.x,c.z,r)+0.003f);
        }
        cells[i/groupSize].include(box);
    }
}

// Rotate the local box only when the ray could reach this part. The
// deformation pad bounds gust, drop and leaflet twist. With |turn| below
// 0.6 the second-order rotation moves a point by at most 1.1 |turn| |p|.
void MovingMesh::narrow(const Part& p) const {
    p.refined=true;
    const auto& n=pose[p.node];
    auto q=orientation(n);
    V3 xAxis=rotate(q,{1,0,0}), yAxis=rotate(q,{0,1,0}), zAxis=cross(xAxis,yAxis);
    float scale=std::abs(n.scale);
    auto ab=[](V3 a){ return V3{std::abs(a.x),std::abs(a.y),std::abs(a.z)}; };
    V3 c=position(n)+(xAxis*p.centre.x + yAxis*p.centre.y + zAxis*p.centre.z)*scale;
    V3 e=(ab(xAxis)*p.extent.x+ab(yAxis)*p.extent.y+ab(zAxis)*p.extent.z)*scale;
    float pad=0.0001f;
    if(n.scale>0.5f && p.sweep>0){
        float load=clampf(wind.speed*wind.response*0.084f,0,1);
        float drop=float(n.optics[1]>>24)/255;
        V3 air{wind.direction.x,0,wind.direction.y};
        float phase0=dot(position(n),air)*0.82f-wind.time*(0.96f+0.24f*wind.speed);
        V3 force=air*(load*(0.64f+0.54f*std::sin(phase0)))-V3{0,drop*1.45f,0};
        pad+=1.1f*scale*(p.sweep*(length(cross(yAxis,force))+0.27f*load)+p.twist*load);
    }
    if(p.link) pad+=scale*p.extent.x; // the shared base can have any orientation
    e+=V3{pad,pad,pad};
    p.box={c-e,c+e};
    if(height && p.clampHeight && n.scale>0.5f)
        p.box.hi.y=std::max(p.box.hi.y,height(groundUser,c.x,c.z,std::max(e.x,e.z))+0.003f);
}

// Keep this vertex deformation in step with shaders/foliage.slang. In
// particular, inverse-transforming the ray by one rigid pose would miss
// welded joint rings, wind-bent blades, drooping leaves and ground contact.
void MovingMesh::transform(const Part& p) const {
    const auto& local=pages[p.page].local;
    auto& posed=pages[p.page].posed;
    const auto& n=pose[p.node];
    V3 centre=position(n);
    V4 q=orientation(n), base=q;
    if(p.link && p.link<=p.node && pose[p.node-p.link].sizeM[0]==n.sizeM[0])
        base=orientation(pose[p.node-p.link]);
    const V3 stem=rotate(q,{0,1,0});
    const V3 air{wind.direction.x,0,wind.direction.y};
    float phase0=dot(centre,air)*0.82f-wind.time*(0.96f+0.24f*wind.speed);
    float drift=std::sin(phase0), w=clampf(wind.speed*wind.response*0.084f,0,1);
    float drop=float(n.optics[1]>>24)/255;
    p.box={};
    for(uint32_t i=p.first;i<p.end;++i){
        const Vertex& v=local[i];
        V3 r=v.p;
        if(p.collar && n.scale>0 && r.y==0) r={1.35f*r.x,-p.collar,1.35f*r.z};
        V3 d=rotate(r.y==0 ? base : q,r*std::abs(n.scale));
        if(n.scale>0.5f && blade(v.tissue)){
            float t=clampf(length(r)/std::max(n.sizeM[0],0.001f),0,1);
            float phase=p.node*2.4f+phase0*1.91f+t*1.34f;
            float bend=t*(v.tissue<2.1f ? 0.26f : 0.105f);
            V3 gust=air*(w*(0.64f+0.54f*drift+0.27f*std::sin(phase)));
            V3 turn=cross(stem,gust-V3{0,drop*1.45f,0})*bend;
            if(v.tissue>=3 && v.tissue<3.25f)
                turn+=stem*(0.037f*w*v.v*v.v*std::sin(phase+0.95f*std::floor(v.u*0.5f)));
            V3 dp=cross(turn,d);
            d+=dp+0.5f*cross(turn,dp);
        }
        V3 pt=centre+d;
        if(height && v.tissue>0.5f && n.scale>0.5f)
            pt.y=std::max(pt.y,height(groundUser,pt.x,pt.z,0)+0.003f);
        posed[i]=pt;
        p.box.point(pt);
    }
    p.ready=true;
}

void MovingMesh::addTriangle(V3 a,V3 b,V3 c,float kgM2){
    if(actors.size()%(groupSize*groupSize)==0) actorCells.emplace_back();
    if(actors.size()%groupSize==0) actorGroups.emplace_back();
    Box& box=actorGroups.back();
    box.point(a); box.point(b); box.point(c);
    actorCells.back().include(box);
    actors.push_back({a,b,c,kgM2});
}

void MovingMesh::addClasts(std::span<const phys::RoundBody> bodies,std::span<const float> rest,
                           std::span<const uint32_t> first){
    for(size_t i=0;i<bodies.size() && i+1<first.size();++i){
        const auto& b=bodies[i];
        if(b.stowed || first[i+1]>rest.size()/12) continue;
        phys::rd::Quat q(b.quat[3],b.quat[0],b.quat[1],b.quat[2]);
        auto vertex=[&](size_t j){
            const float* v=rest.data()+12*j;
            auto r=q.rotate({v[0],v[1],v[2]});
            return V3{float(r.x+b.pos[0]),float(r.y+b.pos[1]),float(r.z+b.pos[2])};
        };
        for(size_t j=first[i];j+2<first[i+1];j+=3)
            addTriangle(vertex(j),vertex(j+1),vertex(j+2));
    }
}

bool MovingMesh::intersect(V3 origin,V3 dir,float limit,Hit& hit,bool solidsOnly) const {
    auto inv=[](float d){ return std::abs(d)<1e-20f ? std::copysign(1e20f,d) : 1/d; };
    V3 reciprocal{inv(dir.x),inv(dir.y),inv(dir.z)};
    auto crosses=[&](const Box& box){
        if(box.hi.x<box.lo.x) return false;
        constexpr V3 eps{0.00001f,0.00001f,0.00001f};
        V3 a=vmul(box.lo-eps-origin,reciprocal), b=vmul(box.hi+eps-origin,reciprocal);
        V3 lo=vmin(a,b), hi=vmax(a,b);
        return std::max({lo.x,lo.y,lo.z,0.f})<=std::min({hi.x,hi.y,hi.z,limit});
    };
    bool found=false;
    auto test=[&](V3 a,V3 b,V3 c,float mass){
        if(solidsOnly && mass>0) return;
        V3 e=b-a, f=c-a, p=cross(dir,f);
        float det=dot(e,p);
        if(std::abs(det)<1e-12f) return;
        V3 s=origin-a;
        float u=dot(s,p)/det;
        if(u<0 || u>1) return;
        V3 q=cross(s,e);
        float v=dot(dir,q)/det;
        if(v<0 || u+v>1) return;
        float d=dot(f,q)/det;
        if(!(d>0.001f && d<limit)) return;
        limit=d;
        hit={d,normalize(det>0 ? cross(e,f) : cross(f,e)),mass};
        found=true;
    };
    for(size_t c=0;c<actorCells.size();++c){
        if(!crosses(actorCells[c])) continue;
        for(size_t g=c*groupSize;g<std::min(actorGroups.size(),(c+1)*groupSize);++g){
            if(!crosses(actorGroups[g])) continue;
            for(size_t i=g*groupSize;i<std::min(actors.size(),(g+1)*groupSize);++i){
                const auto& t=actors[i];
                test(t.a,t.b,t.c,t.kgM2);
            }
        }
    }
    for(size_t c=0;c<cells.size();++c){
        if(solidsOnly && !solidGroups[c]) continue;
        if(!crosses(cells[c])) continue;
        for(size_t g=c*groupSize;g<std::min(groups.size(),(c+1)*groupSize);++g){
            if(solidsOnly && !(solidGroups[c] & (1u<<(g%groupSize)))) continue;
            if(!crosses(groups[g])) continue;
            for(size_t i=g*groupSize;i<std::min(parts.size(),(g+1)*groupSize);++i){
                const auto& p=parts[partAt(i)];
                if(solidsOnly && p.sheetOnly()) continue;
                if(!crosses(p.box)) continue;
                if(!p.ready){
                    if(!p.refined){
                        narrow(p);
                        if(!crosses(p.box)) continue;
                    }
                    transform(p);
                    if(!crosses(p.box)) continue;
                }
                const auto& [local,faces,posed]=pages[p.page];
                for(size_t j=p.start;j<p.start+p.count;j+=3){
                    auto a=faces[j], b=faces[j+1], d=faces[j+2];
                    test(posed[a],posed[b],posed[d],blade(local[a].tissue) ? p.kgM2 : 0);
                }
            }
        }
    }
    return found;
}

} // namespace tl
