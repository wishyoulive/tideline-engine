#include "physics/engine/grip.h"
#include "physics/engine/player.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl::phys;

namespace {
using Vec=rd::Vec3;
using Part=fol::DetachedPart;
using Shape=fol::LeafShape;
double norm(Vec v){return rd::length(v);}
Vec vector(const double* v){return {v[0],v[1],v[2]};}
bool near(double a,double b,double eps=1e-10){return std::abs(a-b)<eps;}
bool near(Vec a,Vec b,double eps=1e-10){return norm(a-b)<eps;}

Part fruit(Shape shape,double scale=1){
    Part p;
    p.shape=uint8_t(shape);
    p.plant=3;
    p.node=11;
    p.leaf=5;
    switch(shape){
        case Shape::CoconutCluster: p.width=0.30;p.length=0.48;p.radius=0.16;p.massKg=3.2;break;
        case Shape::SeedHead: p.width=0.030;p.length=0.55;p.radius=0.08;p.massKg=0.045;break;
        case Shape::PineCone: p.width=0.095;p.length=0.17;p.radius=0.07;p.massKg=0.12;break;
        default: p.width=0.08;p.length=0.10;p.radius=0.07;p.massKg=0.03;break;
    }
    p.originalMassKg=p.massKg;
    p.massKg*=scale*scale*scale;
    p.radius*=scale;
    p.pos[0]=0.25; p.pos[1]=0.25; p.pos[2]=-0.53;
    p.quat[0]=0.6; p.quat[3]=-0.8;
    return p;
}

GripInput view(){
    GripInput in;
    in.eye={0,1.6,0};
    in.target=in.eye+Vec{0.09,-0.21,-0.72};
    return in;
}

// The finger models use the largest local pad radius on each link.
// Check all three bones against the carried capsule during closure.
void geometry(Shape shape,double scale){
    auto p=fruit(shape,scale);
    auto in=view();
    Grip rig;
    double previous=0;
    auto start=vector(p.pos);
    double lengths[2][5][3]{},lastAngles[2][5][3]{};
    for(int frame=0;frame<1200;++frame){
        assert(rig.advance(1./1200,p,in));
        auto& pose=rig.pose;
        assert(p.held && !p.resting && !p.stowed && near(vector(p.pos),pose.center));
        assert(pose.closure>=previous && pose.closure<=1);
        assert(pose.count==(shape==Shape::CoconutCluster?2u:1u));
        previous=pose.closure;
        if(frame<200) assert(near(pose.center,start));
        for(unsigned i=0;i<pose.count;++i){
            auto& hand=pose.hands[i];
            assert(hand.left==bool(i));
            assert(near(norm(hand.wrist-hand.cuff),0.045));
            assert(near(norm(hand.elbow-hand.wrist),0.26));
            assert(hand.elbowRadius>hand.cuffRadius && hand.cuffRadius>hand.wristRadius);
            assert(near(norm(hand.normal),1) && near(norm(hand.across),1));
            assert(near(rd::dot(hand.normal,hand.forward),0));
            assert(rd::dot(hand.normal,pose.anchor-hand.palm)>0);
            int contacts=0;
            for(int k=0;k<5;++k){
                auto& finger=hand.fingers[k];
                if(finger.touching){
                    ++contacts;
                    Vec offset=finger.contact-pose.anchor;
                    offset-=pose.axis*std::clamp(rd::dot(offset,pose.axis),-pose.halfLength,pose.halfLength);
                    assert(near(offset,finger.contactNormal*pose.radius));
                    assert(near(norm(finger.contactNormal),1));
                } else assert(finger.normalN==0);
                for(int j=0;j<3;++j){
                    Vec a=finger.joint[j],b=finger.joint[j+1];
                    double L=norm(b-a);
                    if(frame==0) lengths[i][k][j]=L;
                    assert(near(L,lengths[i][k][j]) && L>0.015 && L<0.05);
                    assert(finger.radius[j]>=finger.radius[j+1] && finger.radius[j+1]>=0.005);
                    double angle=finger.flexion[j];
                    assert(angle>=-0.23 && angle<(k==0?2.6:1.9));
                    if(frame) assert(std::abs(angle-lastAngles[i][k][j])<0.025);
                    lastAngles[i][k][j]=angle;
                    Vec segment=b-a;
                    double t=std::clamp(rd::dot(pose.anchor-a,segment)/(L*L),0.,1.);
                    Vec v=a+segment*t-pose.anchor;
                    v-=pose.axis*std::clamp(rd::dot(v,pose.axis),-pose.halfLength,pose.halfLength);
                    assert(norm(v)+1e-8>=pose.radius+finger.radius[j]);
                }
            }
            if(frame==0) assert(!contacts);
            if(frame>280) assert(contacts==5 && hand.fingers[0].touching);
        }
    }
    assert(near(rig.pose.center,in.target) && near(previous,1));
    assert(rig.pose.demandN>0 && rig.pose.capacityN>rig.pose.demandN);
    if(shape==Shape::SeedHead) assert(rig.pose.radius<0.004 && rig.pose.anchor.y<in.target.y-0.1);
    if(shape==Shape::CoconutCluster) assert(near(rig.pose.radius,p.radius));
    if(shape==Shape::PineCone) assert(rig.pose.radius<p.radius);
}

double stationary(double wet,double cold,double fatigue){
    auto p=fruit(Shape::CoconutCluster);
    p.held=true;
    auto in=view();
    in.wetness=wet; in.chill=cold; in.fatigue=fatigue;
    Grip rig;
    assert(rig.advance(0,p,in));
    assert(near(rig.pose.demandN,p.massKg*9.81) && rig.pose.closure==1);
    assert(near(rig.pose.center,in.target));
    return rig.pose.capacityN;
}

void motion(int rate,double wet){
    auto p=fruit(Shape::CoconutCluster);
    p.held=true;
    auto in=view();
    in.wetness=wet;
    Grip rig;
    double peakLag=0;
    for(int i=0;i<8*rate;++i){
        double t=double(i)/rate;
        in.velocity={i?5.3*std::cos(t*2):0.,
                     i<=rate*2?0.24*std::sin(t*16):(i<rate*3?4.:-4.),3.3*std::sin(t*3)};
        in.eye+=in.velocity/rate;
        in.target=in.eye+Vec{0,-0.15,-0.72};
        assert(rig.advance(1./rate,p,in));
        peakLag=std::max(peakLag,norm(rig.pose.center-in.target));
    }
    assert(peakLag>0.005 && peakLag<0.1);
    in.velocity={};
    for(int i=0;i<3*rate;++i) assert(rig.advance(1./rate,p,in));
    assert(near(rig.pose.center,in.target,1e-5));
}

double overload(int rate){
    auto p=fruit(Shape::CoconutCluster);
    p.massKg=p.originalMassKg=24;
    p.held=true;
    auto in=view();
    in.wetness=1;
    Grip rig;
    assert(rig.advance(0,p,in));
    double acceleration=(rig.pose.demandN-rig.pose.capacityN)/p.massKg;
    assert(acceleration>0);
    for(int i=0;i<rate && p.held;++i) rig.advance(1./rate,p,in);
    assert(!p.held && !p.stowed && !p.resting && rig.pose.count==0 && p.vel[1]<0);
    assert(near(0.5*p.vel[1]*p.vel[1],acceleration*rig.pose.slipM));
    assert(near(in.target.y-p.pos[1],rig.pose.slipM));
    return p.vel[1];
}

void controls(){
    Grip rig;
    auto in=view();
    std::vector<Part> parts={fruit(Shape::CoconutCluster)};
    parts[0].dryFoodKg=0.25;
    parts[0].waterKg=0.65;
    assert(rig.advance(1./120,parts[0],in));
    assert(Player::held(parts)==&parts[0]);
    parts.reserve(500);
    auto& p=parts[0];
    for(int i=0;i<120;++i) assert(rig.advance(1./120,p,in));
    auto before=rig.pose;
    Vec correction{0.02,0.03,0};
    rig.correct(p,before.center+correction);
    assert(near(vector(p.pos),before.center+correction));
    auto& finger=rig.pose.hands[1].fingers[0];
    assert(near(finger.joint[2],before.hands[1].fingers[0].joint[2]+correction));
    assert(near(finger.contact,before.hands[1].fingers[0].contact+correction));
    Player player;
    assert(player.eat(p)==Player::Bite::Ate);
    assert(rig.advance(1./120,p,in) && rig.pose.radius<before.radius);
    // Neither mouse look nor a region change is a body acceleration.
    in.wetness=1;
    for(int i=0;i<30;++i){
        in.forward=-in.forward;
        in.right=-in.right;
        in.target=in.eye+in.forward*0.72;
        assert(rig.advance(1./120,p,in));
        assert(rig.pose.slipM==0 && near(rig.pose.center,in.target));
    }
    auto still=rig.pose.center;
    in.eye={30,100,80};
    in.target=in.eye+in.forward*0.72;
    assert(rig.advance(0,p,in) && near(rig.pose.center,still));
    assert(rig.advance(1./120,p,in) && near(rig.pose.center,in.target));
    p.plant=21;
    assert(rig.advance(1./120,p,in) && rig.pose.closure==1);
    assert(rig.advance(1.2,p,in) && rig.pose.slipM==0);
    p.held=false;p.stowed=true;
    assert(!rig.advance(1./120,p,in) && !rig.pose.count && p.stowed && !p.held);
    p.stowed=false;
    assert(rig.advance(1./120,p,in));
    Player::release(p,3,-2);
    rig.clear();
    assert(!Player::held(parts) && p.vel[0]==3 && p.vel[2]==-2 && !rig.pose.count);
    assert(p.plant==21 && p.node==11 && p.leaf==5 && parts.size()==1);
}
} // namespace

int main(){
    for(auto s:{Shape::FlowerCluster,Shape::SeedHead,Shape::CoconutCluster,Shape::PineCone})
        for(double scale:{0.8,1.0}) geometry(s,scale);
    auto wet=stationary(1,0,0);
    assert(stationary(0,0,0)>wet && wet>stationary(1,0.8,0.6));
    auto release=overload(120);
    for(int rate:{20,60,120,240}){
        motion(rate,0);
        motion(rate,1);
        assert(near(overload(rate),release));
    }
    controls();
    std::printf("PASS 4 organ shapes, joint lengths and closure, %.1f N wet support, walk, stow, aim, %.3f m/s slip and release\n",wet,-release);
}
