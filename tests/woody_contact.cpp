#include "physics/engine/woody_contact.h"
#include "physics/engine/foliage.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>

using namespace tl::phys;
using namespace tl::phys::fol;
using rd::Vec3;

namespace {
Vec3 point(const SkeletonNode& n, double t, double x = 0) {
    const auto* q = n.worldQuat;
    return Vec3{n.worldPos[0],n.worldPos[1],n.worldPos[2]} +
        rd::Quat(q[3],q[0],q[1],q[2]).rotate({x,t * n.length,0});
}

Plant stem(double x, double z, double r0 = .2, double r1 = .2, double length = 3) {
    Plant p;
    p.species = Species::CoconutPalm;
    p.x = x;
    p.z = z;
    auto& n = p.nodes.emplace_back();
    n.length = length;
    n.radiusBase = r0;
    n.radiusTip = r1;
    computeTransforms(p);
    return p;
}

void contacts() {
    FoliageSystem f;
    f.plants = {stem(.25,0), stem(-.25,0), stem(8,0,.35,.05,1), stem(12,0,.03,.2,.05)};
    WoodyContact w;
    w.rebuild(f);
    Obstacle hit;
    auto check = [&](Vec3 center, double radius, double depth, Vec3 normal) {
        assert(w.overlap(center,radius,hit) && hit.material == WoodyContact::material);
        assert(std::abs(hit.penetration - depth) < 1e-11 && rd::length(hit.normal - normal) < 1e-11);
    };
    check({0,1,0}, .1, .05, {-1,0,0}); // source order beats BVH order for equal depths
    check({.02,1,0}, .1, .07, {-1,0,0});
    check({-.25,3.25,0}, .1, .05, {0,1,0});
    check({-.25,-.25,0}, .1, .05, {0,-1,0});
    check({-.25,1,0}, .1, .30, {1,0,0}); // axis
    check({8.25,.5,0}, .1, .3 - .25 * std::sqrt(.91), {std::sqrt(.91),.3,0});
    check({12,.33,0}, .1, .02, {0,1,0}); // contained endpoint ball
    const double nan = std::numeric_limits<double>::quiet_NaN();
    assert(!w.overlap({7,0,0},.1,hit) && !w.overlap({-.25,1,0},0,hit));
    assert(!w.overlap({nan,1,0},.1,hit) && !w.overlap({-.25,1,0},nan,hit));
    assert(hit.normal.y == 1 && std::abs(hit.penetration - .02) < 1e-11);
    f.plants = {stem(0,0)};
    auto& wood = f.plants.front();
    auto& extension = wood.nodes.emplace_back();
    extension.parent = 0;
    extension.attach[1] = 3;
    extension.length = 1;
    extension.radiusBase = .08;
    extension.radiusTip = .2;
    computeTransforms(wood);
    w.rebuild(f);
    check({.25,3.5,0}, .1, .05, {1,0,0}); // shares the parent's .2 m tip ring
    wood.nodes[0].bendZ = rd::kPi/2;
    computeTransforms(wood);
    w.rebuild(f);
    assert(!w.overlap({.25,3.5,0},.1,hit) && w.overlap({-3.5,.25,0},.1,hit));
    f.plants.assign(10,stem(0,0));
    f.plants[0].looseOrgan = f.plants[1].animal = f.plants[2].construction = true;
    f.plants[3].species = Species::DuneGrass;
    f.plants[4].nodes[0].kind = NodeKind::Root;
    f.plants[5].nodes[0].kind = NodeKind::Leaf;
    f.plants[6].nodes[0].worldPos[0] = nan;
    f.plants[7].nodes[0].worldQuat[3] = 0;
    f.plants[8].nodes[0].length = 0;
    f.plants[9] = stem(0,0,.01,.005);
    w.rebuild(f);
    assert(w.size() == 0 && !w.overlap({0,1,0},.3,hit));
}

// Independent reference. Search a continuous family of balls without
// using the analytic taper formula, its cap classification or the BVH.
double distance(const SkeletonNode& n, Vec3 center) {
    const Vec3 a = point(n,0), d = point(n,1) - a;
    auto gap = [&](double t) {
        return rd::length(center - (a + d*t)) - std::lerp(n.radiusBase,n.radiusTip,t);
    };
    double lo = 0, hi = 1;
    for (int it = 0; it < 65; ++it) {
        const double l = (2*lo+hi)/3, r = (lo+2*hi)/3;
        if (gap(l) < gap(r)) hi = r;
        else lo = l;
    }
    return gap((lo+hi)/2);
}

void coverage() {
    FoliageSystem f;
    std::minstd_rand rng(1337);
    auto u = [&] { return double(rng()) / rng.max(); };
    for (int i = 0; i < 37; ++i) {
        auto& p = f.plants.emplace_back(stem(10*u()-5,10*u()-5,.04+.3*u(),.04+.3*u(),.2+4*u()));
        p.fallAngle = 1.57*u();
        p.fallYaw = 6.28*u();
        computeTransforms(p);
    }
    WoodyContact w;
    w.rebuild(f);
    assert(w.size() == f.plants.size());
    int hits = 0;
    for (const auto& p : f.plants) for (int it = 0; it < 20; ++it) {
        Vec3 center = point(p.nodes[0],1.5*u()-.25,it == 0 ? 1e-10 : 1.4*u()-.7);
        const double r = .02 + u()*.32;
        const SkeletonNode* nearest = nullptr;
        double depth = 0;
        for (const auto& other : f.plants) {
            auto& n = other.nodes[0];
            double d = r - distance(n,center);
            if (d > depth) { depth = d; nearest = &n; }
        }
        Obstacle hit;
        assert(w.overlap(center,r,hit) == (nearest != nullptr));
        if (!nearest) continue;
        ++hits;
        assert(std::abs(hit.penetration - depth) < 1e-9 && std::abs(rd::length(hit.normal)-1) < 1e-9);
        assert(std::abs(distance(*nearest,center + hit.normal * depth) - r) < 1e-9);
    }
    assert(hits > 100 && hits < 700);
}

void live() {
    FoliageSystem f;
    f.initialize({{Species::CoastalPine,-2,0,4,0,1337}}, {});
    auto& p = f.plants.front();
    WoodyContact w;
    w.rebuild(f);
    Obstacle hit;
    const auto count = w.size();
    bool broken = false;
    for (unsigned i = 0; i < p.nodes.size(); ++i) {
        const auto& n = p.nodes[i];
        if (n.kind != NodeKind::Branch) continue;
        const Vec3 at = point(n,.9);
        assert(w.overlap(at,.01,hit));
        const double dt = .0005;
        const auto impulse = (point(n,.9,1)-at) * (1.2*n.maxStress*dt/(.9*n.length));
        if (!f.strikeBranch(0,i,at,impulse,dt)) continue;
        w.rebuild(f);
        assert(n.separated() && !f.branches.empty() && count > w.size());
        assert(!w.overlap(at,.01,hit));
        broken = true;
        break;
    }
    assert(broken);
    f.plants = {stem(0,0)};
    w.rebuild(f);
    assert(w.overlap({0,2,0},.1,hit));
    f.plants.front().dead = true;
    f.plants.front().fallAngle = rd::kPi / 2;
    computeTransforms(f.plants.front());
    w.rebuild(f);
    assert(!w.overlap({0,2,0},.1,hit) && w.overlap({0,0,2},.1,hit));
    w.clear();
    assert(w.size() == 0 && !w.overlap({0,0,2},.1,hit));
}

void scene() {
    FoliageSystem f;
    f.plants = {stem(0,0)};
    WoodyContact w;
    w.rebuild(f);
    // A grip whose two endpoints are clear cannot pull a fruit through
    // the intervening trunk, including a grazing path between samples.
    assert(std::abs(w.reach({-1,1,0},{1,1,0},.08).x+.28)<1e-6);
    const auto skim=w.reach({-1,1,.26},{1,1,.26},.08);
    assert(skim.x<0 && std::abs(std::hypot(skim.x,skim.z)-.28)<1e-5);
    assert(w.reach({-1,1,.4},{1,1,.4},.08).x==1);
    FoliageWeather env;
    env.windSpeed = 0;
    env.seaLevel = -10;
    env.user = &w;
    env.overlap = [](void* user, Vec3 p, double r, Obstacle& hit) {
        return static_cast<WoodyContact*>(user)->overlap(p,r,hit);
    };
    Walker walker;
    walker.feet = {-2,0,0};
    for (int i = 0; i < 120; ++i) walker.advance(SceneMotion::interval,env,{4,0,0},false,1.8);
    assert(walker.grounded && std::abs(walker.feet.x + .48) < 1e-4);
    auto& fruit = f.detached.emplace_back();
    RoundBody stone;
    stone.contactMaterial = rd::RIGID_GRANITE;
    stone.pos[0] = -.8; fruit.pos[0] = .8;
    stone.pos[1] = fruit.pos[1] = 1.5;
    stone.vel[0] = 4; fruit.vel[0] = -4;
    bool sound=false;
    for (int i = 0; i < 30; ++i){
        f.stepDetached(SceneMotion::interval,env,{&stone,1});
        const auto& hit=f.motion.strongest;
        if(hit.energy()>0 && hit.material==Obstacle::timber && !hit.water) sound=true;
    }
    assert(sound);
    assert(stone.pos[0] < -.25 && fruit.pos[0] > .25 && stone.vel[0] <= 0 && fruit.vel[0] >= 0);
}
} // namespace

int main() {
    contacts();
    coverage();
    live();
    scene();
    std::puts("Woody contact: rounded tapers, tree bounds, felling, branch release, walker and loose bodies passed.");
}
