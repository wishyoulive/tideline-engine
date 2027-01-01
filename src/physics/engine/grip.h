#pragma once
// World-space grasp for the existing detached organ and player inventory.
// SI units throughout. No rendering, input or checkpoint dependencies.
#include "physics/engine/foliage.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace tl::phys {

struct GripInput {
    rd::Vec3 target{}, eye{}; // collision-tested target for the item's centre
    rd::Vec3 forward{0,0,-1}, right{1,0,0}, up{0,1,0};
    rd::Vec3 velocity{}; // player translation, excluding camera rotation
    double gravity=9.81, wetness=0, fatigue=0, chill=0;
};

struct GripFinger {
    // Knuckle, middle joint, end joint, fingertip. For the thumb the
    // three links include the metacarpal, then both thumb phalanges.
    std::array<rd::Vec3,4> joint{};
    std::array<double,4> radius{};
    std::array<double,3> flexion{}; // radians
    rd::Vec3 contact{}, contactNormal{};
    bool touching=false;
    double normalN=0;
};
struct GripHand {
    bool left=false;
    rd::Vec3 elbow{}, cuff{}, wrist{}, palm{};
    rd::Vec3 normal{}, across{}, forward{}; // into object, toward index, along fingers
    double elbowRadius=0.046, cuffRadius=0.036, wristRadius=0.027;
    std::array<GripFinger,5> fingers{}; // thumb, index, middle, ring, little
};
struct GripPose {
    std::array<GripHand,2> hands{}; // right hand first
    unsigned count=0;
    rd::Vec3 center{}, anchor{}, axis{}; // body COM, grasp centre, grasp axis
    double radius=0, halfLength=0; // contacted capsule, sphere if halfLength is zero
    double closure=0, demandN=0, capacityN=0, slipM=0;
};

class Grip {
    using Vec=rd::Vec3;
    using Quat=rd::Quat;
    using Part=fol::DetachedPart;
    using Shape=fol::LeafShape;
public:
    GripPose pose;
    static bool twoHands(const Part& p){
        return p.shape==uint8_t(Shape::CoconutCluster) || p.radius>0.105 || p.massKg>1.6;
    }
    void clear(){ *this={}; }
    // Rebind a saved item without replaying pickup. Returns false on a
    // physical slip or when the item is already stowed. No pointer is kept.
    bool advance(double dt,Part& p,const GripInput& in);
    // Optional postprojection after collision testing the moving centre.
    void correct(Part& p,Vec center);
private:
    bool active=false;
    uint32_t plant=0,node=0;
    double age=0,slipSpeed=0,reachTime=0.36;
    Vec pickup{}, lastEye{}, filtered{}, lag{}, lagRate{};
    Quat initial{};
    static Quat basis(const GripInput& in);
    static double unit(double t){ return std::clamp(t,0.,1.); }
    static double ease(double t){t=unit(t); return t*t*t*(10+t*(-15+6*t));}
    void geometry(const Part& p,Quat q);
    double articulate(GripHand& hand,bool left,Vec eye,Quat q);
};

inline rd::Quat Grip::basis(const GripInput& in){
    auto y=rd::safeNormalized(in.up,{0,1,0});
    auto x=rd::safeNormalized(in.right-rd::dot(in.right,y)*y,
                              rd::safeNormalized(rd::cross(in.forward,y),{1,0,0}));
    Quat align=y.y < -0.999999999 ? Quat{0,1,0,0} : Quat{1+y.y,y.z,0,-y.x}.normalized();
    auto previous=align.rotate({1,0,0});
    double twist=std::atan2(rd::dot(rd::cross(previous,x),y),rd::dot(previous,x));
    return (Quat::fromAxisAngle(y,twist)*align).normalized();
}

inline void Grip::geometry(const Part& p,Quat q){
    double scale=p.originalMassKg>p.massKg?std::cbrt(p.massKg/p.originalMassKg):1.;
    double L=p.length*scale,W=p.width*scale;
    Vec offset{};
    pose.halfLength=0;
    // Match the attachment axes and dimensions of the rendered organs.
    // A seed head's collision sphere encloses grains and air. The fingers
    // close on the thin stem just below the grains.
    switch(Shape(p.shape)){
        case Shape::SedgeSpike:
            pose.radius=std::clamp(0.052*W,0.001,0.004);
            pose.halfLength=0.054;
            offset={0,-0.24*L,0};
            break;
        case Shape::SeedHead:
            pose.radius=std::clamp(0.061*W,0.001,0.005);
            pose.halfLength=0.060;
            offset={0,-0.24*L,-0.16*0.44*0.44*L};
            break;
        case Shape::FlowerCluster:
            pose.radius=std::clamp(0.022*W,0.001,0.004);
            pose.halfLength=0.047;
            offset={0,-0.25*L,0};
            break;
        case Shape::PineCone:
            pose.radius=std::clamp(0.43*W,0.008,0.065);
            pose.halfLength=0.12*L;
            offset={0,0.02*L,0};
            break;
        case Shape::CoconutCluster:
            pose.radius=p.radius;
            offset={0,0.02*L,0};
            break;
        default:
            pose.radius=p.radius;
            break;
    }
    pose.anchor=pose.center+q.rotate(offset);
    pose.axis=q.rotate({0,1,0});
    pose.count=twoHands(p)?2u:1u;
}

inline double Grip::articulate(GripHand& hand,bool left,Vec eye,Quat q){
    // Approximate adult link lengths in metres. The first thumb segment
    // is its opposed metacarpal. The other fingers start at the MCP joints.
    static constexpr double bone[5][3]={
        {0.043,0.031,0.023},{0.043,0.026,0.020},{0.047,0.029,0.021},
        {0.044,0.027,0.020},{0.035,0.021,0.017}};
    static constexpr std::array<double,4> radii[]={
        {0.012,0.011,0.010,0.009},{0.010,0.009,0.008,0.007},
        {0.010,0.009,0.008,0.007},{0.009,0.0085,0.0075,0.0065},
        {0.008,0.0075,0.0065,0.0055}};
    static constexpr double row[]={0.038,0.028,0.008,-0.012,-0.031};
    static constexpr double back[]={0,0.003,0,0.003,0.010};
    static constexpr double peakN[]={34,25,26,21,14};
    static constexpr double momentNm[]={1.15,0.86,0.95,0.80,0.51};

    hand.left=left;
    auto side=q.rotate({left?-1.:1.,0,0});
    auto along=q.rotate({0,0,-1});
    // Paired hands cup opposite sides of the husk from slightly below.
    double roll=pose.count==2?0.39:0;
    Vec out=side*std::cos(roll)-pose.axis*std::sin(roll);
    Vec across=pose.axis*std::cos(roll)+side*std::sin(roll);
    hand.normal=-out;
    hand.across=across;
    hand.forward=along;
    double c=pose.closure;
    double thin=1-unit((pose.radius-0.003)/0.036);
    double open=0.035*(1-c);
    Vec root=pose.anchor+out*open;
    hand.palm=root+out*(pose.radius+0.018+0.007*thin)-along*(0.043-0.006*thin);
    hand.wrist=hand.palm+out*0.008-along*0.046-across*0.006;
    auto proximal=rd::safeNormalized(eye+side*0.25-pose.axis*0.47+along*0.17-hand.wrist,-along);
    // Limit wrist extension when picking up directly below the player
    // or pulling the hand back from an obstacle next to the camera.
    double alignment=rd::dot(proximal,-along);
    if(alignment<0.60)
        proximal=rd::safeNormalized(proximal+along*alignment,-pose.axis)*0.8-along*0.6;
    hand.cuff=hand.wrist+proximal*0.045;
    hand.elbow=hand.wrist+proximal*0.260;

    double capacity=0;
    for(int k=0;k<5;++k){
        auto& finger=hand.fingers[k];
        finger.radius=radii[k];
        finger.touching=false;
        finger.normalN=0;
        finger.contact=finger.contactNormal={};
        bool thumb=k==0;
        Vec tangent=thumb?-along:along;
        double z=row[k]+(thumb?0.005*thin:0);
        // Bring the knuckles past a thin stalk so the phalanges wrap
        // around it and the thumb opposes the curled index finger.
        double x=thumb?0.049+0.020*thin:-0.008+0.014*thin-back[k]*(1-0.7*thin);
        double y=pose.radius+(thumb?0.016:0.012)+0.010*thin;
        double actualX=x,actualY=y+open;
        auto point=[&](){return pose.anchor+out*actualY+tangent*actualX+across*z;};
        // Start the thumb at its saddle joint within the palm, then
        // abduct the metacarpal toward the index. Keep its full 3D length.
        double opposition=thumb?z-0.015:0;
        finger.joint[0]=point()-across*opposition;
        double theta=0,actual=0;
        // Solve the closed pose in the plane of flexion. A link sweeps
        // toward the expanded contact circle until it meets a tangent.
        // Interpolate the angles along an opening arc, keeping the
        // lengths constant and the pads clear throughout the reach.
        double axial=std::max(0.,std::abs(z)-pose.halfLength);
        for(int j=0;j<3;++j){
            double L=bone[k][j],radius=pose.radius+radii[k][j];
            if(thumb && j==0) L=std::sqrt(L*L-opposition*opposition);
            double h=std::sqrt(std::max(0.,radius*radius-axial*axial));
            double distance=std::hypot(x,y);
            double phi=std::atan2(x,y);
            double limit=phi+std::acos(unit(h/std::max(1e-9,distance)));
            // A curled finger can cross atan2's branch cut before the
            // last joint. Keep the tangent on the same turn as the link.
            if(limit<theta-rd::kPi) limit+=2*rd::kPi;
            if(h==0) limit=2*rd::kPi;
            double start=thumb?(j==0?0.65:j==1?0.10:0.08):(j==0?-0.22:j==1?0.14:0.10);
            double target=thumb?(j==0?2.23+0.26*thin:j==1?1.06:1.23):(j==0?1.48:j==1?1.81:1.18);
            double bend=std::min(target,limit-theta);
            if(thumb && j==0) bend-=0.065*(1-thin); // leave room for opposition
            theta+=bend;
            finger.flexion[j]=start+(bend-start)*c;
            actual+=finger.flexion[j];
            double tx=std::cos(actual),ty=-std::sin(actual);
            double s=std::clamp(-actualX*tx-actualY*ty,0.,L);
            double dx=actualX+s*tx,dy=actualY+s*ty;
            double gap=std::sqrt(dx*dx+dy*dy+axial*axial)-radius;
            if(gap<0.0002 && !finger.touching && !(thumb && j==0)){
                auto normal=rd::safeNormalized(tangent*dx+out*dy+across*std::copysign(axial,z),out);
                finger.touching=true;
                finger.contactNormal=normal;
                finger.contact=pose.anchor+across*std::clamp(z,-pose.halfLength,pose.halfLength)
                               +normal*pose.radius;
                auto lever=rd::length(rd::cross(finger.contact-finger.joint[0],normal));
                finger.normalN=std::min(peakN[k],momentNm[k]/std::max(0.01,lever));
                capacity+=finger.normalN;
            }
            actualX+=L*tx;
            actualY+=L*ty;
            x+=L*std::cos(theta);
            y-=L*std::sin(theta);
            finger.joint[j+1]=point();
        }
    }
    return capacity;
}


inline bool Grip::advance(double dt,Part& p,const GripInput& in){
    if(p.stowed){ clear(); return false; }
    if(!(p.massKg>0 && p.radius>0 && std::isfinite(p.massKg+p.radius+dt))) return p.held;
    bool acquire=!p.held;
    bool resume=!active || p.plant!=plant || p.node!=node;
    bool jump=dt>0.25 || rd::lengthSq(in.eye-lastEye)>1.;
    if(active && !resume && !acquire && dt<=0) return true;
    if(acquire || resume || jump){
        clear();
        active=true;
        plant=p.plant; node=p.node;
        pickup={p.pos[0],p.pos[1],p.pos[2]};
        initial=Quat{p.quat[3],p.quat[0],p.quat[1],p.quat[2]}.normalized();
        if(!acquire) age=1; // restore or sector crossing at equilibrium
        if(rd::lengthSq(in.target-pickup)>6.25) pickup=in.target;
        // Peak acceleration of a minimum-jerk reach is 10/sqrt(3) times
        // displacement divided by duration squared. Slow the longer lifts.
        reachTime=std::clamp(std::sqrt(5.774*rd::length(in.target-pickup)/16.),0.36,0.76);
        filtered=in.velocity;
    }
    dt=std::clamp(dt,0.,0.25);
    lastEye=in.eye;
    age=std::min(1.,age+dt);
    pose.closure=ease(age/0.22);
    double u=unit((age-0.22)/reachTime),lift=ease(u);
    double liftRate=30*u*u*(1-u)*(1-u)/reachTime;
    double liftAcceleration=60*u*(1-u)*(1-2*u)/(reachTime*reachTime);
    // A fallen organ may lie upside down. Approach in the intended
    // grasp frame while the object turns into the closing fingers.
    // Copying that initial tumble to the arm can fold the wrist in half.
    const auto grasp=basis(in);
    auto q=grasp;
    if(pose.closure<1){
        double sign=initial.w*q.w+initial.x*q.x+initial.y*q.y+initial.z*q.z<0?-1.:1.;
        q=(initial*(1-pose.closure)+q*(pose.closure*sign)).normalized();
    }

    // Low-pass the player's physical velocity, never differentiated mouse
    // aim. Critically damped compliance relative to the weight-bearing arm
    // follows the exact constant-load solution over this frame.
    Vec dv=(in.velocity-filtered)*-std::expm1(-dt/0.21);
    filtered+=dv;
    Vec acceleration=dt>0?dv/dt:Vec{};
    double stiffness=twoHands(p)?3600.:1800.;
    double omega=std::sqrt(stiffness/p.massKg);
    Vec equilibrium=acceleration*(-p.massKg/stiffness);
    if(rd::lengthSq(equilibrium)>0.05*0.05) equilibrium=rd::normalized(equilibrium)*0.05;
    Vec delta=lag-equilibrium, slope=lagRate+delta*omega;
    double decay=std::exp(-omega*dt);
    lag=equilibrium+(delta+slope*dt)*decay;
    lagRate=(lagRate-slope*(omega*dt))*decay;
    Vec path=in.target+lag-pickup;
    pose.center=lift==1?in.target+lag:pickup+path*lift;
    geometry(p,grasp);

    Vec required=(acceleration+path*liftAcceleration+Vec{0,std::max(0.,in.gravity),0})*p.massKg;
    Vec direction=rd::safeNormalized(required,{0,1,0});
    // The handle lever also consumes available wrist torque.
    double torque=rd::length(rd::cross(pose.center-pose.anchor,required));
    pose.demandN=std::hypot(rd::length(required),torque/(0.085*pose.count))*ease((age-0.19)/0.03);
    double friction=0.72-0.34*unit(in.wetness);
    double strength=(1-0.48*unit(in.fatigue))*(1-0.24*unit(in.chill))*pose.closure;
    pose.capacityN=0;
    for(unsigned j=0;j<pose.count;++j){
        auto& hand=pose.hands[j];
        double normal=articulate(hand,j==1,in.eye,grasp);
        double axial=std::clamp(rd::dot(hand.normal,direction),-1.,1.);
        // Two cupped hands support the load from below. In a one-handed
        // pinch the opposed thumb can support either sign of normal load.
        double bearing=pose.count==2?std::max(0.,axial):std::abs(axial);
        pose.capacityN+=normal*strength*(bearing+friction*std::sqrt(1-axial*axial));
    }
    double effort=pose.capacityN>0?unit(pose.demandN/pose.capacityN):0.;
    for(unsigned j=0;j<pose.count;++j)
        for(auto& finger:pose.hands[j].fingers) finger.normalN*=strength*effort;

    // An overload first slides against the pads. Brief force spikes can
    // be arrested by friction before the object clears the fingers.
    double clearance=0.035+0.25*pose.radius;
    bool lost=false;
    if(dt>0 && !resume && !jump && lift==1){
        double excess=(pose.demandN-pose.capacityN)/p.massKg;
        double next=std::max(0.,slipSpeed+excess*dt);
        double moving=next>0 || excess>=0 ? dt : std::min(dt,slipSpeed/-excess);
        double travel=0.5*(slipSpeed+next)*moving;
        lost=pose.slipM+travel>=clearance;
        if(lost){
            // Resolve the instant of release within this frame. The free
            // body must not receive the remaining frame's grip force.
            double remaining=std::max(0.,clearance-pose.slipM);
            slipSpeed=std::sqrt(std::max(0.,slipSpeed*slipSpeed+2*excess*remaining));
            pose.slipM=clearance;
        } else {
            pose.slipM+=travel;
            slipSpeed=next;
            if(slipSpeed==0) pose.slipM=std::max(0.,pose.slipM-0.06*(dt-moving));
        }
    }
    Vec velocity=(in.velocity+lagRate)*lift+path*liftRate-direction*slipSpeed;
    for(int j=0;j<3;++j){
        p.pos[j]=pose.center[j]; p.vel[j]=velocity[j]; p.angVel[j]=0;
    }
    p.quat[0]=q.x;p.quat[1]=q.y;p.quat[2]=q.z;p.quat[3]=q.w;
    p.held=true;
    p.resting=false;
    p.stillTime=0;
    if(pose.slipM>0) correct(p,pose.center-direction*pose.slipM);
    if(lost){
        p.held=false;
        active=false;
        pose.count=0;
    }
    return p.held;
}

inline void Grip::correct(Part& p,Vec center){
    if(!active || !p.held || plant!=p.plant || node!=p.node) return;
    auto shift=center-pose.center;
    for(int i=0;i<3;++i) p.pos[i]=center[i];
    pose.center=center;
    pose.anchor+=shift;
    for(unsigned j=0;j<pose.count;++j){
        auto& hand=pose.hands[j];
        hand.elbow+=shift; hand.cuff+=shift; hand.wrist+=shift; hand.palm+=shift;
        for(auto& finger:hand.fingers){
            for(auto& point:finger.joint) point+=shift;
            if(finger.touching) finger.contact+=shift;
        }
    }
}

} // namespace tl::phys
