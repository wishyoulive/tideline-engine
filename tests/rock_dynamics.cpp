#include "world/rock_dynamics.h"
#include "world/rock_mesh.h"
#include "world/world.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;

static void near(double a,double b,double rel=2e-10) {
    if(std::abs(a-b)<=rel*std::max({1.,std::abs(a),std::abs(b)})) return;
    std::fprintf(stderr,"expected %.15g, got %.15g\n",b,a);
    std::abort();
}
static World stone() {
    World w;
    w.heights.resize(World::HM*World::HM);
    w.boulders={{.5f,.5f,.73f,.54f,.64f,.63f,65519u,2}};
    buildRockSpecs(w);
    return w;
}
static void dig(World& w,RockDynamics& solver) {
    int c=int(0.5f-World::HM_MIN);
    for(int i=-3;i<=3;++i) for(int j=-3;j<=3;++j) w.heights[(c+j)*World::HM+c+i]=-3.f;
    solver.wake(w,.5,.5,3.5);
}
static double ke(const World& w,const RockDynamics& solver) {
    double kinetic=0;
    for(auto& [id,m]:solver.state().rocks) kinetic+=0.5*w.rocks[id].mass.y*m.speed*m.speed;
    return kinetic;
}
static void integrate(bool wet) {
    World w=stone(), copy=w;
    auto original=w.rocks.front();
    double mass=original.mass.y;
    RockDynamics solver;
    solver.reset(w);
    solver.wake(w,0,0,1);
    assert(!solver.advance(w,.1,9.81).moved);
    assert(!solver.state().awake && solver.state().rocks.empty());
    solver.wake(w,26,0,1);
    assert(!solver.state().awake);
    dig(w,solver);
    assert(solver.state().awake && solver.state().valid(1));
    const double gap=RockSupportSolver{}.evaluate(w,0).dropM;
    assert(gap>2.);
    assert(!solver.advance(w,0.,9.81).moved);
    assert(!solver.advance(w,.1,0).moved);
    assert(!solver.advance(w,NAN,9.81).moved);
    std::array<FallWater,64> sea{};
    if(wet) sea[0]={-1.,1027};
    double work=0,braking=0,loss=0,buoyancy=0,peak=0;
    auto step=[&](double dt) {
        double start=ke(w,solver);
        auto r=solver.advance(w,dt,9.81,sea);
        work+=r.workJ;
        braking+=r.dragJ;
        buoyancy+=r.buoyancyJ;
        loss+=r.impactJ;
        peak=std::max(peak,r.impacts[0].relativeSpeed);
        near(ke(w,solver)-start,r.workJ-r.buoyancyJ-r.dragJ-r.impactJ);
        assert(solver.state().valid(1));
        assert(!r.dragNs[0] || (wet && r.dragJ>0));
    };
    for(int i=0;i<12;++i) step(1./60.);
    assert(solver.state().depth(0)>0 && solver.state().depth(0)<gap);
    assert(solver.state().rocks.at(0).speed>0);
    near(solver.state().depth(0),.5*9.81*.2*.2);
    near(solver.state().rocks.at(0).speed,9.81*.2);
    step(.004);
    auto saved=solver.state();
    auto bad=saved; bad.awake=0;
    assert(!solver.restore(w,bad) && solver.state().elapsed==saved.elapsed);
    bad=saved; bad.rocks[0].speed=NAN;
    assert(!solver.restore(w,bad));
    bad=saved; bad.awake=2;
    assert(!solver.restore(w,bad));
    RockDynamics replay;
    replay.reset(copy);
    copy.heights=w.heights;
    assert(replay.restore(copy,saved));
    for(int i=0;i<240 && solver.state().awake;++i) {
        step(1./60.);
        replay.advance(copy,1./120.,9.81,sea);
        replay.advance(copy,1./120.,9.81,sea);
        assert(copy.rocks.front().centerRad.y==w.rocks.front().centerRad.y);
        assert(replay.state().depth(0)==solver.state().depth(0));
        assert(replay.state().rocks.at(0).speed==solver.state().rocks.at(0).speed);
    }
    assert(!solver.state().awake && solver.state().rocks.at(0).speed==0);
    assert(!RockSupportSolver{}.evaluate(w,0).dropM);
    near(solver.state().depth(0),gap,1e-6);
    near(w.rocks.front().pad[0].x,original.pad[0].x-gap,1e-6);
    near(w.rocks.front().pad[0].y,original.pad[0].y-gap,1e-6);
    near(work,mass*9.81*gap,1e-6);
    near(work,loss+buoyancy+braking);
    near(peak,std::sqrt(2*loss/mass));
    if(!wet) {
        near(braking+buoyancy,0.);
        near(peak,std::sqrt(2*9.81*gap),1e-6);
    } else assert(braking>0 && buoyancy>0 && peak<std::sqrt(2*9.81*gap));
    assert(!solver.advance(w,1.,9.81,sea).moved);
    solver.rewind(w);
    assert(w.rocks.front().centerRad.y==original.centerRad.y && solver.state().rocks.empty());
    assert(solver.poseAtStrike(w,0,saved.depth(0)));
    assert(w.rocks.front().centerRad.y==float(original.centerRad.y-saved.depth(0)));
    std::printf("%s %.3f m, %.3f m/s, work %.3f J, buoyancy %.3f, drag %.3f, loss %.3f\n",
        wet?"wet":"dry",gap,peak,work,buoyancy,braking,loss);
}
static void stack() {
    auto w=stone();
    w.rocks.push_back(w.rocks[0]);
    w.boulders.push_back(w.boulders[0]);
    auto& above=w.rocks[1];
    above.centerRad.y+=1.75f;
    above.pad[0].x+=1.75f; above.pad[0].y+=1.75f;
    RockDynamics solver;
    solver.reset(w);
    solver.wake(w,.5,.5,.1);
    auto first=solver.advance(w,1,9.81);
    assert(first.impacts[1].support==0 && first.moved==2 && !solver.state().awake);
    auto initial=solver.state().depth(1);
    dig(w,solver);
    double prev=ke(w,solver);
    for(int i=0;i<150 && solver.state().awake;++i) {
        auto step=solver.advance(w,1./60.,9.81);
        auto next=ke(w,solver);
        near(next-prev,step.workJ-step.impactJ,1e-6);
        prev=next;
    }
    assert(!solver.state().awake);
    assert(solver.state().depth(0)>2.);
    near(solver.state().depth(1)-initial,solver.state().depth(0),1e-6);
    assert(!RockSupportSolver{}.evaluate(w,1).dropM);
}

static void refit() {
    auto w=stone();
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    generateRockMeshData(w,vertices,indices,false);
    RockMesh mesh;
    mesh.build(vertices,indices,w.rocks,w.materials);
    RockMesh::Hit h,fromStart;
    V3 eye{.5f,4,.5f},down{0,-1,0};
    assert(mesh.intersect(eye,down,10,fromStart) && fromStart.rock==0);
    const auto initial=w.rocks[0];
    for(int i=0;i<=80;++i) {
        float d=i==80?0:float(i)*0.0321f;
        w.rocks[0].centerRad.y=initial.centerRad.y-d;
        mesh.refitVertical(w.rocks,1);
        assert(mesh.intersect(eye,down,10,h) && h.rock==0);
        near(h.t,fromStart.t+d,2e-6);
        V3 contact=eye+down*(h.t-.01f);
        assert(mesh.overlap(contact,.02f,h) && h.rock==0);
    }
    assert(mesh.intersect(eye,down,10,h));
    assert(h.t==fromStart.t && h.porosity==fromStart.porosity);
}
int main() {
    integrate(false); integrate(true); stack(); refit();
    std::puts("PASS support loss, stack wake, water drag and work, contact, replay and sleep");
}
