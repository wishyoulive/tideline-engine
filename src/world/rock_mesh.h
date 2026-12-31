#pragma once
#include "world/rock_aggregate.h"
#include <array>
#include <bit>

namespace tl {

// Preorder BVH with escape indices lets a ray skip
// rejected subtrees without a stack. Triangles keep positions and material/target IDs.
class RockMesh {
public:
    struct Hit {
        float t = 0;
        V3 normal;
        int material = 0;
        float porosity = 0, resistivity = 0;
        int rock = -1; // negative for detached clasts and beach gravel
    };

    void build(const std::vector<float>& vertices, const std::vector<uint32_t>& indices,
               const std::vector<RockRec>& rocks, const std::vector<MaterialRec>& materials,
               const GravelGeometry* gravel=nullptr) {
        triangles.clear();
        nodes.clear();
        restY.clear();
        media = materials;
        aggregate = rocks;
        bounds.assign(std::min<size_t>(64,rocks.size()),Bounds{});
        columns.fill(0);
        triangles.reserve(indices.size() / 3);
        // generateRockMeshData layout: position, normal, localQ, AO, rock ID, flags.
        auto point = [&](uint32_t i) {
            const float* v = vertices.data() + 12 * i;
            return V3{v[0], v[1], v[2]};
        };
        size_t pebble=0;
        for (size_t i = 0; i + 2 < indices.size(); i += 3) {
            uint32_t a = indices[i], b = indices[i+1], c = indices[i+2];
            if (std::max({a,b,c}) >= vertices.size() / 12) continue;
            size_t rock = size_t(vertices[12*a+10]);
            if (rock >= rocks.size()) continue;
            int material = int(rocks[rock].ident.y);
            if (material < 0 || size_t(material) >= media.size()) continue;
            int target = vertices[12*a+11] < 0 ? -1 : int(rock);
            if(target<0 && gravel && a>=gravel->base) {
                const auto& pieces=gravel->pieces;
                while(pebble<pieces.size() && pieces[pebble].first+pieces[pebble].count<=a-gravel->base)
                    ++pebble;
                if(pebble<pieces.size()) target=-2-int(pebble);
            }
            triangles.push_back({point(a), point(b), point(c), material, target});
            if (target>=0 && rock<bounds.size()) {
                const auto& t=triangles.back();
                auto& box=bounds[rock];
                box.lo=vmin(box.lo,vmin(t.a,vmin(t.b,t.c)));
                box.hi=vmax(box.hi,vmax(t.a,vmax(t.b,t.c)));
            }
        }
        // At most 64 boulders. A bit mask per shore column avoids a
        // full scan of the rock records on the common empty-space path.
        for (size_t i=0; i<bounds.size(); ++i) {
            if (rocks[i].mass.x<=0 || rocks[i].clast.x<=0 || bounds[i].lo.x>bounds[i].hi.x) continue;
            for (int x=column(bounds[i].lo.x); x<=column(bounds[i].hi.x); ++x)
                columns[x]|=uint64_t(1)<<i;
        }
        nodes.reserve(triangles.size()/2);
        if (!triangles.empty()) buildNode(0, uint32_t(triangles.size()));
    }

    bool intersect(V3 origin, V3 dir, float limit, Hit& hit) const {
        return trace(origin,dir,limit,hit,-1);
    }

    // Match a vertical translation in the vertex shader. Reference
    // coordinates are captured only when the first rock moves. Keeping
    // them avoids drift over thousands of small translations.
    void refitVertical(const std::vector<RockRec>& rocks,uint64_t mask,
                       const GravelGeometry* gravel=nullptr) {
        if((!mask && !gravel) || rocks.size()!=aggregate.size() || nodes.empty()) return;
        if(restY.empty()) {
            for(size_t i=0;i<bounds.size();++i) restCenter[i]=aggregate[i].centerRad.y;
            restY.reserve(triangles.size());
            for(const auto& t:triangles) restY.push_back({t.a.y,t.b.y,t.c.y});
        }
        float shift[64]{};
        for(size_t i=0;i<bounds.size();++i) if(mask&(uint64_t(1)<<i)) {
            shift[i]=rocks[i].centerRad.y-restCenter[i];
            aggregate[i]=rocks[i];
            bounds[i].lo.y=1e30f;
            bounds[i].hi.y=-1e30f;
        }
        // A node's right child starts at its left child's escape index.
        // Refit bottom up without sorting triangles or changing XZ bins.
        for(size_t i=nodes.size();i--;) {
            auto& n=nodes[i];
            if(n.first==n.end){
                const auto& left=nodes[i+1];
                const auto& right=nodes[left.escape];
                n.lo.y=std::min(left.lo.y,right.lo.y);
                n.hi.y=std::max(left.hi.y,right.hi.y);
                continue;
            }
            float lo=1e30f,hi=-1e30f;
            for(uint32_t j=n.first;j<n.end;++j) {
                auto& t=triangles[j];
                bool moved=unsigned(t.rock)<bounds.size() && (mask&(uint64_t(1)<<t.rock));
                bool pebble=gravel && t.rock<=-2 && size_t(-t.rock-2)<gravel->pieces.size();
                if(moved || pebble) {
                    float d;
                    if(pebble){
                        const auto& p=gravel->pieces[-t.rock-2];
                        d=p.offset-p.baked;
                    } else d=shift[t.rock];
                    t.a.y=restY[j].x+d; t.b.y=restY[j].y+d; t.c.y=restY[j].z+d;
                }
                float y0=std::min({t.a.y,t.b.y,t.c.y}), y1=std::max({t.a.y,t.b.y,t.c.y});
                if(moved) {
                    auto& box=bounds[t.rock];
                    box.lo.y=std::min(box.lo.y,y0);
                    box.hi.y=std::max(box.hi.y,y1);
                }
                lo=std::min(lo,y0); hi=std::max(hi,y1);
            }
            n.lo.y=lo-1e-5f; n.hi.y=hi+1e-5f;
        }
    }

private:
    // With a target ID, search only for an exit from that one closed rock.
    bool trace(V3 origin, V3 dir, float limit, Hit& hit, int target) const {
        // Parallel axes use a finite reciprocal to keep on-face 0 * inv finite.
        auto inv = [](float d) { return std::fabs(d) < 1e-20f ? std::copysign(1e20f,d) : 1.0f/d; };
        V3 reciprocal{inv(dir.x), inv(dir.y), inv(dir.z)};
        bool found = false;
        for (uint32_t i = 0; i < nodes.size();) {
            const Node& n = nodes[i];
            V3 a = vmul(n.lo - origin, reciprocal), b = vmul(n.hi - origin, reciprocal);
            V3 lo = vmin(a,b), hi = vmax(a,b);
            if (std::max({lo.x,lo.y,lo.z,0.0f}) > std::min({hi.x,hi.y,hi.z,limit})) {
                i = n.escape;
                continue;
            }
            ++i;
            for (uint32_t j = n.first; j < n.end; ++j) {
                const Triangle& t = triangles[j];
                if (target>=0 && t.rock!=target) continue;
                V3 e = t.b-t.a, f = t.c-t.a, p = cross(dir,f);
                float det = dot(e,p);
                if (std::fabs(det)<1e-10f || (target>=0 && det>0)) continue;
                V3 s = origin-t.a;
                float u = dot(s,p)/det;
                if (u < 0 || u > 1) continue;
                V3 q = cross(s,e);
                float v = dot(dir,q)/det;
                if (v < 0 || u+v > 1) continue;
                float d = dot(f,q)/det;
                if (d <= (target>=0 ? 0.f : 0.001f) || d >= limit) continue;
                limit = d;
                const MaterialRec& m = media[t.material];
                hit = {d, normalize(det > 0 ? cross(e,f) : cross(f,e)), t.material, m.p[0].w, m.p[5].w, std::max(-1,t.rock)};
                found = true;
            }
        }
        // Only the nearest ray hit needs the local pore structure. Simple
        // test or imported meshes can supply a uniform material instead.
        if (found && hit.rock>=0) {
            const auto& r=aggregate[size_t(hit.rock)];
            auto a=r.radiiRot;
            if (r.clast.x>0 && a.x>0 && a.y>0 && a.z>0) {
                if (target>=0) return !rock::emptyAt(r,rock::localPoint(r,origin));
                auto local=rock::sample(r,rock::localPoint(r,origin+dir*hit.t));
                hit.porosity=local.porosity;
                // More connected pore area offers less resistance to flow.
                float ratio=r.mass.w/std::max(0.001f,hit.porosity);
                hit.resistivity*=clampf(ratio*ratio,0.25f,2.f);
            }
        }
        return found;
    }

public:
    // Closest point on the actual triangle surface, including open edges and
    // cavities. The same BVH serves collision and acoustic rays.
    bool overlap(V3 center, float radius, Hit& hit) const {
        if (!(radius>0) || nodes.empty() || !std::isfinite(dot(center,center))) return false;
        float best = radius*radius;
        bool found = false, backFace = false;
        for (uint32_t i=0; i<nodes.size();) {
            const Node& node = nodes[i];
            V3 d = center-vmin(node.hi,vmax(center,node.lo));
            if (dot(d,d) >= best) { i=node.escape; continue; }
            ++i;
            for (uint32_t j=node.first; j<node.end; ++j) {
                const auto& t = triangles[j];
                V3 n = cross(t.b-t.a,t.c-t.a);
                if (dot(n,n) < 1e-20f) continue;
                V3 p = center - n*(dot(n,center-t.a)/dot(n,n));
                if (dot(cross(t.b-t.a,p-t.a),n)<0 ||
                    dot(cross(t.c-t.b,p-t.b),n)<0 ||
                    dot(cross(t.a-t.c,p-t.c),n)<0) {
                    auto edge = [&](V3 a,V3 b) {
                        V3 v = b-a;
                        return a+v*clampf(dot(center-a,v)/dot(v,v),0,1);
                    };
                    p = edge(t.a,t.b);
                    for (auto q : {edge(t.b,t.c),edge(t.c,t.a)})
                        if (dot(center-q,center-q)<dot(center-p,center-p)) p=q;
                }
                d = center-p;
                float distance2 = dot(d,d);
                if (distance2>=best) continue;
                best = distance2;
                hit = {radius-std::sqrt(best),normalize(best>1e-16f ? d : n),t.material,0,0,std::max(-1,t.rock)};
                backFace = t.rock>=0 && best>1e-16f && dot(d,n)<0;
                found = true;
            }
        }
        if (found && !backFace) return true;

        // A sphere wholly inside a boulder touches no triangle. Its radial
        // escape ray intersects the outer mesh exactly once if the centre
        // lies inside. The targeted trace rejects actual air pockets and
        // ignores adjacent rocks, loose gravel and open uniform meshes.
        uint64_t candidates=columns[column(center.x)];
        while (candidates) {
            int i=std::countr_zero(candidates);
            candidates&=candidates-1;
            if (found && hit.rock!=i) continue;
            const auto& box=bounds[i];
            if (center.x<box.lo.x || center.y<box.lo.y || center.z<box.lo.z ||
                center.x>box.hi.x || center.y>box.hi.y || center.z>box.hi.z) continue;
            const auto& r=aggregate[i];
            V3 dir=normalize(center-V3{r.centerRad.x,r.centerRad.y,r.centerRad.z});
            float reach=1.4f*std::max({r.radiiRot.x,r.radiiRot.y,r.radiiRot.z});
            Hit exit;
            if (!trace(center,dir,reach,exit,int(i))) continue;
            if (found) {
                // Use the nearest surface when already touching the shell.
                hit.normal=-hit.normal;
                hit.t=radius+std::sqrt(best);
            } else {
                hit=exit;
                hit.normal=dir;
                hit.t+=radius;
            }
            return true;
        }
        return found;
    }

    float top() const { return nodes.empty() ? 0.0f : nodes.front().hi.y; }
    size_t triangleCount() const { return triangles.size(); }

    // Read the same refitted world positions as the collision and audio rays.
    // Conservative box test keeps crossing faces even when all three vertices
    // lie outside the box. A visitor may stop the walk by returning false.
    template<class Visitor>
    bool visitTriangles(V3 lo,V3 hi,Visitor&& visit) const {
        if(!(lo.x<=hi.x && lo.y<=hi.y && lo.z<=hi.z)) return false;
        auto outside=[&](V3 a,V3 b){
            return b.x<lo.x || a.x>hi.x || b.y<lo.y || a.y>hi.y || b.z<lo.z || a.z>hi.z;
        };
        for(uint32_t i=0;i<nodes.size();){
            const auto& n=nodes[i++];
            if(outside(n.lo,n.hi)){ i=n.escape; continue; }
            for(uint32_t j=n.first;j<n.end;++j){
                const auto& t=triangles[j];
                if(outside(vmin(t.a,vmin(t.b,t.c)),vmax(t.a,vmax(t.b,t.c)))) continue;
                if(!visit(t.a,t.b,t.c,t.material,std::max(-1,t.rock))) return false;
            }
        }
        return true;
    }

private:
    struct Triangle { V3 a, b, c; int material, rock; };
    struct Node { V3 lo, hi; uint32_t first, end, escape; };
    std::vector<Triangle> triangles;
    std::vector<V3> restY;
    std::array<float,64> restCenter{};
    std::vector<Node> nodes;
    std::vector<MaterialRec> media;
    std::vector<RockRec> aggregate;
    struct Bounds { V3 lo{1e30f,1e30f,1e30f}, hi{-1e30f,-1e30f,-1e30f}; };
    std::vector<Bounds> bounds;
    std::array<uint64_t,64> columns{};
    static int column(float x) {
        return int(clampf((x-SHORE_X0)*(64.f/(SHORE_NX*SHORE_CELL)),0.f,63.f));
    }

    void buildNode(uint32_t first, uint32_t end) {
        V3 lo = triangles[first].a, hi = lo;
        for (uint32_t i = first; i < end; ++i) {
            const Triangle& t = triangles[i];
            lo = vmin(lo,vmin(t.a,vmin(t.b,t.c)));
            hi = vmax(hi,vmax(t.a,vmax(t.b,t.c)));
        }
        size_t id = nodes.size();
        const V3 epsilon{1e-5f,1e-5f,1e-5f};
        nodes.push_back({lo-epsilon,hi+epsilon,first,end,0});
        if (end-first > 8) {
            nodes[id].end = first;
            V3 span = hi-lo;
            V3 axis = span.x > span.z ? V3{1,0,0} : V3{0,0,1};
            if (span.y > std::max(span.x,span.z)) axis = {0,1,0};
            // A spatial midpoint splits regular faces in one scan. Fall
            // back to the median for skewed or coincident centroids to
            // bound recursion depth even on mixed gravel and cliff scales.
            auto key=[axis](const Triangle& t) { return dot(t.a+t.b+t.c,axis); };
            float pivot=1.5f*dot(lo+hi,axis);
            auto pos=std::partition(triangles.begin()+first,triangles.begin()+end,
                [&](const Triangle& t) { return key(t)<pivot; });
            uint32_t mid=uint32_t(pos-triangles.begin());
            if (std::min(mid-first,end-mid)<(end-first)/8) {
                mid=first+(end-first)/2;
                std::nth_element(triangles.begin()+first,triangles.begin()+mid,triangles.begin()+end,
                    [&](const Triangle& a,const Triangle& b) { return key(a)<key(b); });
            }
            buildNode(first, mid);
            buildNode(mid, end);
        }
        nodes[id].escape = uint32_t(nodes.size());
    }
};

} // namespace tl
