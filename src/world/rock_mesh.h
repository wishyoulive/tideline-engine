#pragma once
#include "world/shore_state.h"

namespace tl {

// Immutable after mesh upload. Preorder BVH with escape indices lets a ray skip
// rejected subtrees without a stack. Only positions and material/target IDs survive.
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
               const std::vector<RockRec>& rocks, const std::vector<MaterialRec>& materials) {
        triangles.clear();
        nodes.clear();
        media = materials;
        triangles.reserve(indices.size() / 3);
        // generateRockMeshData layout: position, normal, localQ, AO, rock ID, flags.
        auto point = [&](uint32_t i) {
            const float* v = vertices.data() + 12 * i;
            return V3{v[0], v[1], v[2]};
        };
        for (size_t i = 0; i + 2 < indices.size(); i += 3) {
            uint32_t a = indices[i], b = indices[i+1], c = indices[i+2];
            if (std::max({a,b,c}) >= vertices.size() / 12) continue;
            size_t rock = size_t(vertices[12*a+10]);
            if (rock >= rocks.size()) continue;
            int material = int(rocks[rock].ident.y);
            if (material < 0 || size_t(material) >= media.size()) continue;
            const int target = vertices[12*a+11] < 0 ? -1 : int(rock);
            triangles.push_back({point(a), point(b), point(c), material, target});
        }
        if (!triangles.empty()) buildNode(0, uint32_t(triangles.size()));
    }

    bool intersect(V3 origin, V3 dir, float limit, Hit& hit) const {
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
                V3 e = t.b-t.a, f = t.c-t.a, p = cross(dir,f);
                float det = dot(e,p);
                if (std::fabs(det) < 1e-10f) continue;
                V3 s = origin-t.a;
                float u = dot(s,p)/det;
                if (u < 0 || u > 1) continue;
                V3 q = cross(s,e);
                float v = dot(dir,q)/det;
                if (v < 0 || u+v > 1) continue;
                float d = dot(f,q)/det;
                if (d <= 0.001f || d >= limit) continue;
                limit = d;
                const MaterialRec& m = media[t.material];
                hit = {d, normalize(det > 0 ? cross(e,f) : cross(f,e)), t.material, m.p[0].w, m.p[5].w, t.rock};
                found = true;
            }
        }
        return found;
    }

    // Closest point on the actual triangle surface, including open edges and
    // cavities. The same immutable BVH serves collision and acoustic rays.
    bool overlap(V3 center, float radius, Hit& hit) const {
        float best = radius*radius;
        bool found = false;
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
                hit = {radius-std::sqrt(best),normalize(best>1e-16f ? d : n),t.material,0,0,t.rock};
                found = true;
            }
        }
        return found;
    }

    float top() const { return nodes.empty() ? 0.0f : nodes.front().hi.y; }

private:
    struct Triangle { V3 a, b, c; int material, rock; };
    struct Node { V3 lo, hi; uint32_t first, end, escape; };
    std::vector<Triangle> triangles;
    std::vector<Node> nodes;
    std::vector<MaterialRec> media;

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
            uint32_t mid = first + (end-first)/2;
            std::nth_element(triangles.begin()+first, triangles.begin()+mid, triangles.begin()+end,
                [axis](const Triangle& a, const Triangle& b) {
                    return dot(a.a+a.b+a.c,axis) < dot(b.a+b.b+b.c,axis);
                });
            buildNode(first, mid);
            buildNode(mid, end);
        }
        nodes[id].escape = uint32_t(nodes.size());
    }
};

} // namespace tl
