#include "physics/engine/woody_contact.h"
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::fol {
namespace {
using rd::Vec3;

bool finite(Vec3 p) {
    return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}

// Follow the shared ring used by foliage_mesh.cpp at end-to-end joints.
double baseRadius(const Plant& plant, std::size_t i) {
    const auto& node = plant.nodes[i];
    if (node.parent >= 0 && std::size_t(node.parent) < i && i - node.parent < 256) {
        const auto& parent = plant.nodes[node.parent];
        if (node.kind == parent.kind &&
            (node.kind != NodeKind::Stem || (node.radiusBase > .042) == (parent.radiusBase > .042)) &&
            node.attach[0] == 0 && node.attach[2] == 0 && std::abs(node.attach[1] - parent.length) < 1e-7)
            return parent.radiusTip;
    }
    return node.radiusBase;
}

Vec3 perpendicular(Vec3 axis) {
    const Vec3 ref = std::abs(axis.x) < .8 ? Vec3{1,0,0} : Vec3{0,0,1};
    return rd::normalized(ref - axis * rd::dot(ref, axis));
}
} // namespace

void WoodyContact::clear() {
    segments.clear();
    plants.clear();
    tree.clear();
}

void WoodyContact::rebuild(const FoliageSystem& foliage,bool structures) {
    clear();
    for (const auto& p : foliage.plants) {
        if (p.construction!=structures || p.looseOrgan || p.animal) continue;
        if (!structures && p.species!=Species::CoconutPalm && p.species!=Species::CoastalPine) continue;
        Bounds b{{}, {}, segments.size(), 0, 0};
        for (std::size_t i = 0; i < p.nodes.size(); ++i) {
            const auto& n = p.nodes[i];
            if ((n.kind != NodeKind::Stem && n.kind != NodeKind::Branch) || n.separated()) continue;
            const double r0 = baseRadius(p, i), r1 = n.radiusTip;
            if (!(n.length > 0 && r0 >= 0 && r1 >= 0 && std::max(r0, r1) >= (structures?.002:.02)) ||
                !std::isfinite(n.length + r0 + r1)) continue;
            const Vec3 a{n.worldPos[0], n.worldPos[1], n.worldPos[2]};
            const auto* q = n.worldQuat;
            const rd::Quat pose(q[3],q[0],q[1],q[2]);
            const double norm = pose.norm();
            if (!finite(a) || !(norm > 1e-12) || !std::isfinite(norm)) continue;
            const Vec3 axis = (pose * (1 / norm)).rotate({0,1,0});
            const Vec3 tip = a + axis * n.length;
            const Vec3 lo = rd::componentMin(a - Vec3{r0,r0,r0}, tip - Vec3{r1,r1,r1});
            const Vec3 hi = rd::componentMax(a + Vec3{r0,r0,r0}, tip + Vec3{r1,r1,r1});
            if (!finite(lo) || !finite(hi)) continue;
            if (segments.size() == b.first) {
                b.lo = lo;
                b.hi = hi;
            } else {
                b.lo = rd::componentMin(b.lo, lo);
                b.hi = rd::componentMax(b.hi, hi);
            }
            // If one endpoint ball contains the other, the entire hull is a ball.
            if (std::abs(r1 - r0) >= n.length) {
                const double r = std::max(r0, r1);
                segments.push_back({r0 >= r1 ? a : tip, axis, 0, r, r, 0, 1});
            } else {
                const double k = (r1 - r0) / n.length;
                segments.push_back({a, axis, n.length, r0, r1, k, std::sqrt(1 - k*k)});
            }
        }
        b.last = segments.size();
        if (b.last != b.first) plants.push_back(b);
    }
    if (!plants.empty()) {
        tree.reserve(2 * plants.size() - 1);
        split(0, plants.size());
    }
}

// A leaf encloses all the posed wood on one tree. Split on the wider
// horizontal extent, keeping each subtree contiguous for stackless queries.
void WoodyContact::split(std::size_t begin, std::size_t end) {
    const std::size_t index = tree.size();
    tree.push_back(plants[begin]);
    auto& b = tree[index];
    if (end - begin > 1) {
        b.first = b.last = 0;
        for (std::size_t i = begin + 1; i < end; ++i) {
            b.lo = rd::componentMin(b.lo, plants[i].lo);
            b.hi = rd::componentMax(b.hi, plants[i].hi);
        }
        const int d = b.hi.x - b.lo.x >= b.hi.z - b.lo.z ? 0 : 2;
        const std::size_t mid = begin + (end - begin) / 2;
        std::nth_element(plants.begin() + begin, plants.begin() + mid, plants.begin() + end,
            [d](const Bounds& a, const Bounds& other) {
                return a.lo[d] + a.hi[d] < other.lo[d] + other.hi[d];
            });
        split(begin, mid);
        split(mid, end);
    }
    tree[index].skip = tree.size();
}

rd::Vec3 WoodyContact::reach(Vec3 from, Vec3 to, double radius) const {
    if(tree.empty() || !(radius>0)) return to;
    const double distance=rd::length(to-from);
    if(!(distance>1e-7) || !std::isfinite(distance)) return to;
    const Vec3 dir=(to-from)/distance;
    // Inflating the query by the remaining reach returns the nearest
    // clearance even when neither endpoint touches. The entire ball of
    // this clearance is free, so advancing by that distance is safe.
    double left=distance;
    for(int i=0;i<32 && left>1e-6;++i){
        Obstacle hit;
        if(!overlap(from,radius+left,hit)) return to;
        const double clearance=left-hit.penetration;
        if(clearance<=1e-6) return from;
        from+=dir*clearance;
        left-=clearance;
    }
    return from;
}

bool WoodyContact::overlap(Vec3 center, double radius, Obstacle& out) const {
    if (tree.empty() || !finite(center) || !(radius > 0) || !std::isfinite(radius)) return false;
    const Vec3 r{radius,radius,radius}, lo = center - r, hi = center + r;
    std::size_t best = segments.size();
    double depth = 0;
    for (std::size_t index = 0; index < tree.size();) {
        const auto& b = tree[index++];
        if (hi.x < b.lo.x || lo.x > b.hi.x || hi.z < b.lo.z || lo.z > b.hi.z ||
            hi.y < b.lo.y || lo.y > b.hi.y) {
            index = b.skip;
            continue;
        }
        for (std::size_t i = b.first; i < b.last; ++i) {
            const auto& s = segments[i];
            const Vec3 q = center - s.base;
            const double z = rd::dot(q, s.axis);
            if (z < -s.r0 - radius || z > s.length + s.r1 + radius) continue;
            // A double cross avoids amplifying residual axial components
            // when a sphere centre is nearly on a long, tilted stem's axis.
            const Vec3 lateral = rd::cross(s.axis, rd::cross(q, s.axis));
            const double w2 = rd::lengthSq(lateral), reach = radius + std::max(s.r0, s.r1);
            if (w2 >= reach * reach) continue;

            // Minimise |q - t*axis| - (r0 + slope*t) over the segment.
            // h is the unconstrained minimizing t times side. Clamping it
            // picks a spherical cap or the common tangent of the two balls.
            const double w = std::sqrt(w2);
            const double h = s.side * z + s.slope * w;
            const double epsilon = 1e-12 * (1 + s.length);
            double penetration;
            Vec3 normal;
            if (h < 0 || h > s.length * s.side || s.length == 0) {
                const Vec3 delta = h > 0 ? q - s.axis * s.length : q;
                const double dist = rd::length(delta);
                penetration = radius + (h > 0 ? s.r1 : s.r0) - dist;
                normal = dist > epsilon ? delta / dist :
                    perpendicular(s.axis) * s.side - s.axis * s.slope;
            } else {
                penetration = radius + s.r0 + s.slope * z - s.side * w;
                const Vec3 radial = w > epsilon ? lateral / w : perpendicular(s.axis);
                normal = radial * s.side - s.axis * s.slope;
            }
            if (penetration > depth || (penetration > 0 && penetration == depth && i < best)) {
                best = i;
                depth = penetration;
                out = {normal, depth, material};
            }
        }
    }
    return best != segments.size();
}

} // namespace tl::phys::fol
