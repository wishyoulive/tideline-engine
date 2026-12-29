#include "physics/engine/scene_motion.h"
#include "physics/engine/timestep.h"
#include "world/rock_mesh.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace tl;
using namespace tl::phys;
using rd::Vec3;

static RoundBody body(double x, double y, double vx=0) {
    RoundBody p;
    p.radius = 0.1;
    p.massKg = 1;
    p.pos[0] = x;
    p.pos[1] = y;
    p.vel[0] = vx;
    p.dragArea = 0;
    return p;
}

static void simulate(SceneMotion& world, RoundBody& p, SceneQuery& scene, int frames, double dt) {
    RoundBody* objects[]{&p};
    for(int f=0;f<frames;++f) world.advance(dt,objects,scene,{});
}

int main() {
    SceneQuery flat;
    flat.seaLevel = -5;
    {
        rd::RigidWorld rigid;
        rd::DEMSystem grains;
        const double h = rigid.solver.dt = grains.config.dt = 0.01;
        assert(rigid.advance(0)==0 && grains.advance(-1)==0);
        assert(!rigid.advance(h/2) && !grains.advance(h/2));
        assert(rigid.advance(h/2)==1 && grains.advance(h/2)==1);
        assert(!rigid.advance(std::numeric_limits<double>::quiet_NaN()));
        double rem = 0;
        uint64_t dropped = 0;
        assert(consumeTicks(rem,0.205,h,4,&dropped)==4 && dropped==16);
        assert(std::abs(rem-0.005)<1e-12);
    }
    {
        SceneMotion a,b,c;
        auto p = body(0,4,1.7), q=p, r=p;
        simulate(a,p,flat,30,1.0/30);
        simulate(b,q,flat,144,1.0/144);
        for (int i=0;i<20;++i) {
            simulate(c,r,flat,1,0.013);
            simulate(c,r,flat,1,0.037);
        }
        assert(a.ticks==120 && a.ticks==b.ticks && a.ticks==c.ticks);
        for (int i=0;i<3;++i) {
            assert(p.pos[i]==q.pos[i] && q.pos[i]==r.pos[i]);
            assert(p.vel[i]==q.vel[i] && q.vel[i]==r.vel[i]);
        }
        simulate(a,p,flat,300,1.0/60);
        assert(p.resting && std::abs(p.pos[1]-p.radius)<0.0002);
        SceneQuery tide;
        tide.seaLevel = 1;
        simulate(a,p,tide,300,1.0/60);
        const double expected = p.massKg/(1025*4*rd::kPi*std::pow(p.radius,3)/3);
        const double submerged = submergedFraction(1,p.pos[1],p.radius);
        std::printf("buoyancy displaced=%.6f expected=%.6f\n",submerged,expected);
        assert(!p.resting && std::abs(submerged-expected)<0.02);
        p.pos[1]=1.11;
        p.vel[1]=-3;
        simulate(a,p,tide,1,1.0/30);
        assert(p.entryImpulse>0 && a.strongest.water);
        simulate(a,p,tide,1,1.0/30);
        assert(p.entryImpulse==0);
        p.massKg = 8;
        simulate(a,p,tide,240,1.0/60);
        assert(std::abs(p.pos[1]-p.radius)<0.001 && p.resting);
        tide.surface = [](void*,double,double){ Surface s; s.depth=2; s.current.x=1.8; return s; };
        p = body(0,1);
        tide.gravity=0;
        simulate(a,p,tide,1,1.0/60);
        assert(p.vel[0]>0 && p.vel[0]<1.8);
        assert(std::abs(p.massKg*p.vel[0]+p.waterReaction.x)<1e-12);
        p.held=true;
        auto x=p.pos[0];
        simulate(a,p,tide,8,1.0/60);
        assert(p.pos[0]==x && rd::length(p.waterReaction)==0);
    }
    {
        SceneMotion motion;
        auto a=body(-0.35,1,12), b=body(0.35,1,-3);
        b.massKg=3;
        RoundBody* objects[]{&a,&b};
        SceneQuery s=flat; s.gravity=0;
        motion.advance(0.06,objects,s,{});
        assert(a.vel[0]<0 && b.vel[0]>0 && a.pos[0]<b.pos[0]);
        assert(std::abs(a.vel[0]+3*b.vel[0]-3)<1e-10);
        assert(motion.strongest.energy()>1);
    }
    {
        SceneMotion motion;
        auto p=body(0,0.1);
        auto scene=flat;
        scene.walkerFeet = {-0.27,0,0};
        scene.walkerHeight = 1.7;
        scene.walkerVelocity = {3,0,0};
        simulate(motion,p,scene,1,0.1);
        assert(p.vel[0]>1.0);
    }
    {
        // A high-refresh viewer can submit several frames before the first
        // fixed tick. Walking down a gentle slope must retain traction until
        // a true ledge, where the walker should start falling freely.
        auto slope=flat;
        slope.surface=[](void*,double x,double){
            Surface s;
            s.bed=x<3 ? 2-0.25*x : 0;
            s.normal=rd::normalized({0.25,1,0});
            return s;
        };
        Walker walker;
        walker.advance(1.0/240,slope,{3,0,0},false,1.7);
        assert(walker.initialized && walker.feet.y==2 && walker.grounded);
        for(int i=0;i<360 && walker.feet.x<3;++i){
            walker.advance(1.0/240,slope,{3,0,0},false,1.7);
            if(walker.feet.x<3){
                assert(walker.grounded && !walker.landingSpeed);
                assert(std::abs(walker.feet.y-(2-0.25*walker.feet.x))<1e-9);
            }
        }
        assert(walker.feet.x>=3 && !walker.grounded && walker.feet.y>1);
    }
    {
        // Real BVH face, edge, vertex, outside and high-speed crossing.
        RockMesh wall;
        std::vector<float> vertices(4*12);
        for (int i=0;i<4;++i) {
            vertices[i*12+1] = i&1 ? 3 : 0;
            vertices[i*12+2] = i&2 ? 3 : -3;
        }
        wall.build(vertices,{0,1,2,2,1,3},{RockRec{}},{MaterialRec{}});
        RockMesh::Hit hit;
        assert(wall.overlap({-0.1f,1,0},0.2f,hit) && hit.normal.x< -0.99f);
        assert(wall.overlap({0,3.1f,0},0.2f,hit) && hit.normal.y>0.99f);
        assert(wall.overlap({0,3.1f,3.1f},0.2f,hit));
        assert(!wall.overlap({1,1,1},0.2f,hit));
        auto s=flat;
        s.user=&wall;
        s.overlap=[](void* mesh, Vec3 p, double r, Obstacle& h) {
            RockMesh::Hit hit;
            if(!static_cast<RockMesh*>(mesh)->overlap({float(p.x),float(p.y),float(p.z)},float(r),hit)) return false;
            h={{hit.normal.x,hit.normal.y,hit.normal.z},hit.t,hit.material};
            return true;
        };
        SceneMotion world;
        auto p=body(-0.4,1,60);
        simulate(world,p,s,1,1.0/30);
        assert(p.vel[0]<0 && p.pos[0]<-0.09);
        Walker walker;
        walker.feet.x=-2;
        for(int i=0;i<60;++i) walker.advance(1.0/60,s,{7,0,1},false,1.7);
        assert(walker.feet.x<=-0.279 && walker.feet.z>0.8 && walker.grounded);
        double peak=0, impact=0;
        for(int i=0;i<120;++i) {
            walker.advance(1.0/120,s,{},i==0,1.7);
            peak=std::max(peak,walker.feet.y);
            impact=std::max(impact,walker.landingSpeed);
        }
        assert(peak>0.41 && peak<0.45 && impact>2.5 && walker.grounded);
        s.seaLevel=2;
        for(int i=0;i<120;++i) walker.advance(1.0/60,s,{},false,1.7);
        assert(walker.swimming && walker.feet.y>0.6 && walker.feet.y<0.8);
    }
    std::puts("PASS clocks, replay, rest and wake, displacement, drag reaction, body and rock impacts, walk, slide, jump and swim");
}
