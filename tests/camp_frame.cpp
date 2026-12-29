#include "physics/engine/camp_frame.h"
#include "physics/engine/fabric.h"
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl::phys;
using Vec=rd::Vec3;
using Loads=CampFrame::Loads;
using Report=CampFrame::Report;
constexpr double h=CampFrame::interval;

namespace {
void check(bool ok,int line) {
    if(ok) return;
    std::fprintf(stderr,"camp_frame.cpp line %d failed\n",line);
    std::abort();
}
#define CHECK(condition) check((condition),__LINE__)

void near(double x,double y,double eps=2e-10){
    if(std::abs(x-y)<=eps*std::max({1.,std::abs(x),std::abs(y)})) return;
    std::fprintf(stderr,"expected %.16g, got %.16g\n",y,x);
    std::abort();
}
double verifyPose(const CampFrame& f) {
    double total=0;
    auto beams=f.pose();
    for(const auto& b:beams) {
        CHECK(b.radius>0 && rd::length(b.b-b.a)>1.);
        total+=b.massKg();
    }
    near(total,f.timberKg());
    auto p00=f.anchor(0,0),p11=f.anchor(1,1);
    near(rd::length(p11-p00),std::hypot(2.08,1.84*std::sqrt(1+0.51*0.51)));
    near(rd::length(f.anchor(0,1)-p11),2.08);
    Vec test{-.81,1.432,.73};
    near(rd::length(f.undeform(f.deform(test))-test),0.);
    for(unsigned k:{0u,3u}) {
        near(rd::length(beams[k].b-beams[k+2].a),0.);
        near(rd::length(beams[k+1].b-beams[k+2].b),0.);
    }
    return beams[0].radius;
}
void equilibrium(const Report& report) {
    // Signed reactions include the forces on the tension side of an
    // overturning frame. Check both world moments and the vertical sum.
    double load=0,mx=0,mz=0;
    for(unsigned i=0;i<4;++i) {
        auto p=CampFrame::foot(i);
        load+=report.reaction[i];
        mx+=p.z*report.reaction[i];
        mz-=p.x*report.reaction[i];
    }
    near(load,report.downN);
    near(mx,report.aboutXNm);
    near(mz,report.aboutZNm);
}

void resting() {
    for(double kg:{3.,12.,25.}) {
        CampFrame f(kg);
        Loads q;
        q.humidity=0;
        double r=verifyPose(f);
        auto report=f.advance(h,q);
        CHECK(report.accepted && report.ticks==1 && report.supportMask==15);
        CHECK(!f.failed() && !f.brokenMask() && !f.lostFeet());
        CHECK(!f.repair() && f.repairKg()==0);
        near(report.downN,(kg+q.sheetKg)*q.gravity);
        near(report.reaction[0],report.reaction[2]);
        near(report.reaction[1],report.reaction[3]);
        equilibrium(report);
        auto geometry=f.pose();
        double ei=12.e9*rd::kPi*std::pow(r*0.95,4)/4;
        for(unsigned i:{0u,1u}) {
            double l=geometry[i].b.y;
            near(report.euler[i],rd::kPi*rd::kPi*ei/(l*l));
            CHECK(report.bearing[i]>report.reaction[i] && report.reaction[i]>0);
        }
        near(report.momentNm[6],q.gravity*(q.sheetKg/4+geometry[6].massKg())*2.08/8);
        near(report.momentNm[7],report.momentNm[6]);
        CHECK(report.euler[1]<report.euler[0]);
        auto wet=q;
        wet.soilWet.fill(1);
        auto soaked=f.advance(h,wet);
        near(soaked.pullout[0],0.44*report.pullout[0]);
        near(soaked.bearing[0],0.44*report.bearing[0]);
        near(soaked.lateral[0],0.44*report.lateral[0]);
        std::printf("%.0f kg, %.3f mm post radius, %.3f N down, %.3f N long-post Euler load\n",
                    kg,r*1000,report.downN,report.euler[1]);
    }
}

void gusts() {
    Loads q;
    q.wind={0,0,4};
    q.humidity=0;
    auto base=CampFrame{}.advance(h,q);
    q.wind.z=-8;
    auto reverse=CampFrame{}.advance(h,q);
    near(rd::length(reverse.windForce+4*base.windForce),0.);
    q.wind.z=4.5;
    CampFrame f;
    double previous=0,peak=0;
    for(int i=0;i<1200;++i) {
        if(i==600) q.wind={};
        auto report=f.advance(h,q);
        equilibrium(report);
        CHECK(!f.failed() && f.damageFraction()==0);
        peak=std::max(peak,rd::length(f.offset(0,0)));
        const double stored=report.elasticJ+report.kineticJ;
        near(stored-previous,report.workJ-report.dampingJ,1e-12);
        previous=stored;
        if(i==599) near(report.stiffness*f.offset(.5,.5).z,report.swayLoad.z,1e-6);
    }
    CHECK(peak>0.001 && peak<0.005 && previous<1e-10);
    q.wind={0,0,15};
    auto first=f.advance(h,q);
    CHECK(first.reaction[1]<-first.pullout[1] && first.foundationRatio[1]>1);
    equilibrium(first);
    for(int i=0;!f.failed() && i<240;++i) f.advance(h,q);
    CHECK(f.failed() && f.lostFeet() && f.repairKg()>0);
    q.wind={};
    for(int i=0;i<500 && !f.settled();++i) f.advance(h,q);
    CHECK(f.settled());
    verifyPose(f);
    CHECK(f.repair() && !f.failed() && !f.brokenMask() && !f.lostFeet());
    near(rd::length(f.offset(0,0)),0.);
    std::printf("4.5 m/s peak sway %.3f mm, strong gust lifted supports\n",1000*peak);
}

void scour() {
    CampFrame f;
    Loads q;
    q.base={33.7,4.13,-21};
    q.bedY.fill(q.base.y);
    q.bedY[0]-=0.28;
    auto one=f.advance(h,q);
    CHECK(one.supportMask==14 && !f.failed());
    near(one.reaction[0],0.);
    equilibrium(one);
    q.bedY[1]-=0.30;
    auto two=f.advance(h,q);
    CHECK(two.failedNow && f.failed() && f.lostFeet()==3);
    const double start=f.anchor(.5,.5).y;
    double kinetic=two.foldingJ,work=0,loss=0;
    auto initial=f.pose();
    double top=0;
    for(unsigned i:{2u,5u,6u,7u}) top+=initial[i].massKg();
    for(unsigned i=0;!f.settled() && i<900;++i){
        auto report=f.advance(h,q);
        verifyPose(f);
        CHECK(!report.failedNow && report.foldWindJ<=0);
        CHECK(report.hingeLossJ>=0 && report.gravityJ>=0);
        near(kinetic+report.gravityJ+report.foldWindJ,
             report.foldingJ+report.hingeLossJ+report.impactJ);
        kinetic=report.foldingJ;
        work+=report.gravityJ; loss+=report.hingeLossJ+report.impactJ-report.foldWindJ;
        if(report.impactJ>0) CHECK(f.settled());
    }
    CHECK(f.settled() && work>100);
    near(f.anchor(0,0).y,f.anchor(1,1).y);
    near(work,loss,1e-10);
    double effectiveMass=q.sheetKg+top+0.5*(f.timberKg()-top);
    near(work,(start-f.anchor(.5,.5).y)*q.gravity*effectiveMass);
    CHECK(f.anchor(.5,.5).y<0.1 && f.anchor(.5,.5).y>0);
    CHECK(f.advance(h,q).impactJ==0);
    std::printf("Two excavated supports, %.3f J folding work and %.3f J dissipated\n",work,loss);
}

void precipitation() {
    // Warm snow melts in the same step. Reordering the three terms in
    // the mass update can produce a tiny negative value that breaks saves.
    for(int i=1;i<=40;++i){
        CampFrame film;
        Loads cold;
        cold.airTempC=-2; cold.snowKgM2s=1e-6;
        film.advance(h,cold);
        cold.airTempC=12; cold.snowKgM2s=i*1e-6;
        film.advance(h,cold);
        CHECK(film.snowKg()==0 && film.restore(film.snapshot()));
    }
    CampFrame f;
    Loads q;
    q.wind={0,0,2.};
    q.rainKgM2s=.006;
    q.snowKgM2s=.002;
    q.airTempC=-3;
    double in=0,melted=0,shed=0;
    auto step=[&]() {
        auto report=f.advance(.25,q);
        in+=report.snowInKg;
        melted+=report.meltKg;
        shed+=report.shedKg;
        near(in,melted+shed+f.snowKg(),1e-9);
        return report;
    };
    auto dry=step();
    for(int i=1;i<240;++i) step();
    near(f.snowKg(),.002*60*2.08*1.84);
    CHECK(f.wetness()>0 && f.wetness()<1 && !f.failed());
    auto damp=step();
    CHECK(damp.stiffness<dry.stiffness && damp.downN>dry.downN);
    q.airTempC=15; q.rainKgM2s=q.snowKgM2s=0;
    for(int i=0;f.snowKg()>0 && i<3000;++i) step();
    CHECK(f.snowKg()==0 && !f.failed());
    near(in,melted);
    q.airTempC=-5; q.snowKgM2s=0.008;
    for(int i=0;!f.failed() && i<12000;++i) step();
    CHECK(f.failed() && f.snowKg()==0 && shed>1);
    // Increase gravity without increasing the material limits.
    q={}; q.gravity=5000;
    CampFrame slim(3);
    auto pressure=slim.advance(.1,q);
    CHECK(pressure.timberRatio[1]>1 && pressure.failedNow && slim.brokenMask());
    CHECK(slim.repairKg()>0 && slim.repairKg()<=slim.timberKg());
}

void replay(){
    CampFrame baseline(3);
    Loads q;
    q.wind={1.1,0,-3.8};
    q.snowKgM2s=.002;
    q.airTempC=-2.;
    q.rainKgM2s=.003;
    for(int i=0;i<60;++i) baseline.advance(1./30,q);
    for(int rate:{24,60,120,144,240}){
        CampFrame alternate(3);
        for(int i=0;i<rate*2;++i) alternate.advance(1./rate,q);
        auto a=baseline.snapshot(),b=alternate.snapshot();
        near(a[2],b[2]); a[2]=b[2];
        CHECK(a==b);
    }
    baseline.advance(.003,q);
    auto good=baseline.snapshot();
    for(size_t i=0;i<good.size();++i) {
        auto bad=good;
        bad[i]=std::numeric_limits<double>::quiet_NaN();
        CHECK(!baseline.restore(bad) && baseline.snapshot()==good);
        bad[i]=2e20;
        CHECK(!baseline.restore(bad) && baseline.snapshot()==good);
    }
    CHECK(!baseline.restore(std::span(good).first(good.size()-1)));
    CHECK(!baseline.advance(-1.,q).accepted);
    CHECK(!baseline.advance(NAN,q).accepted);
    q.bedY[0]=NAN;
    CHECK(!baseline.advance(h,q).accepted && baseline.snapshot()==good);
    q.bedY[0]=q.bedY[1]=-1;
    CampFrame other;
    CHECK(other.restore(good) && other.timberKg()==3);
    for(int i=0;i<360;++i) {
        if(i==31 || i==152) {
            CampFrame fromDisk;
            CHECK(fromDisk.restore(baseline.snapshot()));
            other=fromDisk;
        }
        baseline.advance(1./60,q);
        other.advance(h,q); other.advance(h,q);
        auto a=baseline.snapshot(), b=other.snapshot();
        near(a[2],b[2]); a[2]=b[2];
        CHECK(a==b);
    }
    CHECK(baseline.settled());
    CHECK(other.advance(1e28,q).ticks==30);
    CHECK(other.restore(other.snapshot()));
}

void sheet(){
    double maxStrain=0;
    for(double kg:{3.,12.}) for(double speed:{-8.,4.5}){
        CampFrame f(kg);
        Fabric cloth;
        Loads q;
        q.wind={0,0,speed};
        CHECK(cloth.shelter({}));
        for(const auto& n:cloth.nodes) if(n.pinned) near(rd::length(n.pos-f.anchor(n.u,n.v)),0.);
        near(cloth.massKg(),q.sheetKg);
        for(int i=0;i<120;++i){
            auto before=f;
            q.sheetKg=cloth.massKg();
            auto report=f.advance(1./60,q);
            CHECK(report.ticks==2 && !f.failed());
            for(auto& n:cloth.nodes) n.pos=n.pinned ? f.anchor(n.u,n.v):f.deform(before.undeform(n.pos));
            cloth.advance(1./60,{},q.wind,0.,8);
            maxStrain=std::max(maxStrain,cloth.maxStrain());
        }
        CHECK(cloth.ruptures()==0);
    }
    CHECK(maxStrain<0.045);
    std::printf("Real fabric at 4.5 and 8 m/s, %.4f maximum strain, zero tears\n",maxStrain);
}
} // namespace

int main(){
    resting(); gusts(); scour(); precipitation(); replay(); sheet();
    std::puts("PASS timber sections, reactions, wind work, pullout, snow, collapse, repair, replay and cloth");
}
