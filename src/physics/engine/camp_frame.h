#pragma once
#include "physics/engine/rigid_dem.h"
#include "physics/engine/timestep.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace tl::phys {

// A four-post lean-to, with the same lacing plane as Fabric::shelter.
// SI units. Positions in the pose and lacing methods are local to the camp.
class CampFrame {
public:
    using Vec=rd::Vec3;
    static constexpr double standardKg=12, legacyKg=3, density=520, taper=0.95;
    static constexpr double halfX=1.04, halfZ=0.92, pitch=0.51, height=1.812;
    static constexpr double buried=0.25, interval=1./120;
    static constexpr double planArea=4*halfX*halfZ;
    static double area() { return planArea*std::sqrt(1+pitch*pitch); }

    struct Beam {
        Vec a,b;
        double radius; // at a. The radius at b is taper * radius.
        double massKg() const {
            return density*rd::kPi*radius*radius*(1+taper+taper*taper)*rd::length(b-a)/3;
        }
    };
    using Pose=std::array<Beam,8>;
    struct Loads {
        Vec base{}, wind{};
        double gravity=9.81, airTempC=20, humidity=0.6, airDensity=1.225;
        double rainKgM2s=0, snowKgM2s=0;
        double sheetKg=0.36*area(); // connected fabric including retained liquid
        double coverage=1;          // fraction still connected to the lacing
        std::array<double,4> bedY{}, soilWet{}; // world elevation, saturation
    };
    struct Report {
        bool accepted=false, failedNow=false;
        unsigned ticks=0, supportMask=0;
        double snowInKg=0, meltKg=0, shedKg=0;
        Vec windForce{}, swayLoad{};
        double downN=0, aboutZNm=0, aboutXNm=0;
        std::array<double,4> reaction{}, bearing{}, pullout{}, lateral{}, euler{}, foundationRatio{};
        std::array<double,8> momentNm{}, timberRatio{};
        double stiffness=0, effectiveKg=0, elasticJ=0, kineticJ=0;
        double workJ=0, dampingJ=0;
        double gravityJ=0, foldWindJ=0, hingeLossJ=0, foldingJ=0, impactJ=0;
    };

    CampFrame() : CampFrame(standardKg) {}
    explicit CampFrame(double kg) {
        timber=validMass(kg)?kg:standardKg;
        layout();
    }
    static Vec foot(unsigned i) {
        return {i&2?halfX:-halfX,-buried,i&1?-halfZ:halfZ};
    }
    static Vec restAnchor(double u,double v) {
        const double z=halfZ*(2*v-1);
        return {halfX*(2*u-1),height-pitch*z,z};
    }
    double timberKg() const {return timber;}
    double snowKg() const {return snow;}
    double wetness() const {return moisture;}
    bool failed() const {return reach>0;}
    bool settled() const {return theta==0.5*rd::kPi;}
    uint8_t brokenMask() const {return mask(damage);}
    uint8_t lostFeet() const {return mask(slip);}
    double damageFraction() const {
        return std::max(*std::max_element(damage.begin(),damage.end()),
                        *std::max_element(slip.begin(),slip.end()));
    }
    double repairKg() const;
    bool repair();

    // Rigid motion of the whole laced rim. The inverse lets the cloth
    // retain its local sag, wrinkles and tears through a frame update.
    Vec deform(Vec local) const;
    Vec undeform(Vec local) const;
    Vec anchor(double u,double v) const { return deform(restAnchor(u,v)); }
    Vec offset(double u,double v) const { return anchor(u,v)-restAnchor(u,v); }
    Pose pose() const;
    Report advance(double dt,const Loads& loads);
    std::vector<double> snapshot() const;
    bool restore(std::span<const double> state);

private:
    static constexpr double maxAngle=0.5*rd::kPi;
    static constexpr unsigned posts[4]{0,1,3,4};
    static constexpr unsigned roof[4]{2,5,6,7};
    static constexpr double railRatio=48./52;
    double timber=standardKg;
    Pose members{};
    std::array<double,8> mass{};
    double r=0, capKg=0;
    // Fixed-rate dynamic state. The two horizontal degrees of freedom
    // describe the shared post-head displacement. The ground is stationary.
    double phase=0, snow=0, moisture=0;
    Vec sway{}, speed{};
    std::array<double,8> damage{};
    std::array<double,4> slip{};
    // After loss of support the anchors slip and posts fold. A single
    // hinge coordinate carries the roof down to a common contact plane.
    Vec direction{};
    double reach=0, theta=0, omega=0;
    static bool validMass(double kg){ return kg>=legacyKg && kg<=25; }
    static bool valid(const Loads& q);
    static uint8_t mask(const auto& a){
        unsigned bits=0;
        for(size_t i=0;i<a.size();++i) if(a[i]>=1) bits|=1u<<i;
        return uint8_t(bits);
    }
    static void overload(double& d,double ratio,double lifetime) {
        double excess=std::max(0.,ratio-1);
        d=std::min(1.,d+interval*excess*excess/lifetime);
    }
    double fraction() const;
    Vec translation() const;
    void layout();
    void weather(const Loads&,Report&);
    void startFall(const Loads&,Vec drive,Report&);
    void fall(const Loads&,Report&);
    void tick(const Loads&,Report&);
};

inline void CampFrame::layout(){
    // Solve for the common post radius from the actual timber inventory.
    // The four rafter ends sit one mean radius under the lacing plane.
    const double rafters=4*halfZ*std::sqrt(1+pitch*pitch)+4*1.14;
    const double scale=density*rd::kPi*(1+taper+taper*taper)/3;
    r=0.02;
    for(int n=0;n<8;++n) {
        double h=height-0.5*(1+taper)*r*railRatio;
        r=std::sqrt(timber/(scale*(4*(h+buried)+railRatio*railRatio*rafters)));
    }
    auto at=[&](double x,double z) {
        return Vec{x,height-pitch*z-0.5*(1+taper)*r*railRatio,z};
    };
    for(unsigned i=0;i<4;++i){
        Vec p=foot(i);
        members[posts[i]]={p,at(p.x,p.z),r};
    }
    for(unsigned i=0;i<2;++i) {
        double x=i?halfX:-halfX, z=i?halfZ:-halfZ;
        members[2+3*i]={at(x,halfZ),at(x,-halfZ),r*railRatio};
        members[6+i]={at(-1.14,z),at(1.14,z),r*railRatio};
    }
    for(unsigned j=0;j<8;++j) mass[j]=members[j].massKg();
    for(unsigned j:roof) capKg+=mass[j];
}

inline double CampFrame::fraction() const {
    if(!failed()) return 0;
    return std::clamp(1-std::hypot(reach,r)*std::cos(theta)/reach,0.,1.);
}
inline CampFrame::Vec CampFrame::translation() const {
    if(!failed()) return sway;
    return sway+direction*(std::hypot(reach,r)*std::sin(theta)-r)-Vec{0,reach*fraction(),0};
}
inline CampFrame::Vec CampFrame::deform(Vec p) const {
    if(!failed()) return p+sway;
    const double a=std::atan(pitch)*fraction();
    // Rotate about X so the pitched sheet ends level on the collapsed frame.
    double c=std::cos(a), s=std::sin(a), y=p.y-height;
    return Vec{p.x,height+c*y+s*p.z,c*p.z-s*y}+translation();
}
inline CampFrame::Vec CampFrame::undeform(Vec p) const {
    if(!failed()) return p-sway;
    p-=translation();
    double a=std::atan(pitch)*fraction(),c=std::cos(a),s=std::sin(a),y=p.y-height;
    return {p.x,height+c*y-s*p.z,c*p.z+s*y};
}
inline CampFrame::Pose CampFrame::pose() const {
    Pose out=members;
    for(unsigned j:roof) {
        out[j].a=deform(out[j].a);
        out[j].b=deform(out[j].b);
    }
    // Preserve every post's cut length. As the rim descends the toes
    // kick out of the sand and can slide along the failed frame's axis.
    const double t=fraction();
    for(unsigned j:posts) {
        auto& p=out[j];
        double length=rd::length(p.b-p.a);
        double dy=std::sqrt(std::max(0.,length*length-rd::lengthSq(sway)));
        p.b=deform(p.b);
        double toe=std::lerp(members[j].b.y-dy,height-reach-2*r,t);
        double h=std::clamp(p.b.y-toe,0.,length);
        // Start along the actual lean. Blend toward the direction of
        // slip so a reversing gust cannot flip a toe across the frame.
        auto axis=rd::safeNormalized(sway,direction);
        if(failed()){
            double turn=std::atan2(axis.x*direction.z-axis.z*direction.x,rd::dot(axis,direction));
            const double a=turn*std::min(1.,4*t);
            axis={std::cos(a)*axis.x-std::sin(a)*axis.z,0,
                  std::sin(a)*axis.x+std::cos(a)*axis.z};
        }
        p.a=p.b-axis*std::sqrt(std::max(0.,length*length-h*h))-Vec{0,h,0};
    }
    return out;
}

inline bool CampFrame::valid(const Loads& q) {
    auto bounded=[](Vec p,double lim) {return std::abs(p.x)<=lim && std::abs(p.y)<=lim && std::abs(p.z)<=lim;};
    auto unit=[](double v){return v>=0 && v<=1;};
    for(unsigned i=0;i<4;++i)
        if(!(std::abs(q.bedY[i])<=1e8 && unit(q.soilWet[i]))) return false;
    return bounded(q.base,1e8) && bounded(q.wind,1e4) && q.gravity>=0 && q.gravity<=1e6 &&
           q.airTempC>=-273.15 && q.airTempC<=1000 && q.airDensity>=0 && q.airDensity<=1e3 &&
           unit(q.humidity) && q.rainKgM2s>=0 && q.rainKgM2s<=10 &&
           q.snowKgM2s>=0 && q.snowKgM2s<=10 && q.sheetKg>=0 && q.sheetKg<=1e4 && unit(q.coverage);
}

inline void CampFrame::weather(const Loads& q, Report& out) {
    // Water on the sheet already contributes to sheetKg. Here only
    // frozen precipitation adds mass. Positive sensible heat melts snow.
    const double captured=q.snowKgM2s*planArea*q.coverage*interval;
    const double heat=(8+3*rd::length(q.wind)+4180*q.rainKgM2s)*std::max(0.,q.airTempC);
    const double melted=std::min(snow+captured,interval*area()*heat/334000);
    snow=(snow+captured)-melted;
    out.snowInKg+=captured; out.meltKg+=melted;
    const double cap=failed()?0.:planArea*q.coverage*250;
    if(snow>cap){ out.shedKg+=snow-cap; snow=cap; }
    const double wet=q.rainKgM2s*1.8+0.00002*q.humidity;
    const double dry=(1-q.humidity)*(1+0.15*rd::length(q.wind))/3600;
    const double k=wet+dry;
    if(k>0) moisture+=(-std::expm1(-k*interval))*(wet/k-moisture);
}

inline CampFrame::Report CampFrame::advance(double dt,const Loads& q) {
    Report out;
    if(!(dt>=0 && std::isfinite(dt)) || !valid(q)) return out;
    out.accepted=true;
    // Match the fabric backlog limit, even for a time jump. Reduce very
    // large inputs before dividing so the residual is always sub-tick.
    if(dt>1.) dt=0.5+std::fmod(dt,interval);
    out.ticks=unsigned(consumeTicks(phase,dt,interval,30));
    for(unsigned i=0;i<out.ticks;++i) {
        weather(q,out);
        if(failed()) fall(q,out);
        else tick(q,out);
    }
    return out;
}

inline void CampFrame::tick(const Loads& q,Report& out) {
    // Treat angularly lashed rafter joints as a rigid diaphragm. The
    // foot can rotate in the sand. Horizontal displacement of the top
    // has stiffness 3EI/L^3 per post. Pressure is applied at the sheet.
    out.foundationRatio={}; out.timberRatio={}; out.momentNm={};
    out.reaction={}; out.bearing={}; out.pullout={}; out.lateral={}; out.euler={};
    const double E=12.e9*(1-0.28*moisture);
    const double compression=32.e6*(1-0.37*moisture);
    const double bending=64.e6*(1-0.33*moisture);
    const double radius=r*taper,section=rd::kPi*radius*radius;
    const double inertia=section*radius*radius/4;
    const double modulus=inertia/radius;
    const Vec normal=rd::normalized({0,1,pitch});
    const Vec rel=q.wind-speed;
    double vn=rd::dot(rel,normal);
    Vec vt=rel-vn*normal;
    const Vec pressure=0.5*q.airDensity*area()*q.coverage*
            (1.15*vn*std::abs(vn)*normal+0.035*rd::length(vt)*vt);
    const double precipitation=planArea*q.coverage*(5*q.rainKgM2s+q.snowKgM2s);
    const Vec sheet=pressure-Vec{0,(q.sheetKg+snow)*q.gravity+precipitation,0};
    out.windForce=pressure;
    out.downN=-sheet.y;
    out.aboutZNm=sway.x*sheet.y-height*sheet.x;
    out.aboutXNm=height*sheet.z-sway.z*sheet.y;
    out.swayLoad={pressure.x,0,pressure.z};
    std::array<Vec,8> forces{};
    for(unsigned j=0;j<8;++j) {
        const auto& beam=members[j];
        Vec axis=beam.b-beam.a;
        double len=rd::length(axis);
        axis=axis/len;
        bool post=axis.x==0 && axis.z==0;
        double exposed=post?beam.b.y:len;
        Vec centre=post?Vec{beam.b.x,beam.b.y/2,beam.b.z}:0.5*(beam.a+beam.b);
        centre+=sway*(post?0.5:1.);
        Vec across=rel-axis*rd::dot(axis,rel);
        Vec force=0.5*q.airDensity*1.1*(1+taper)*beam.radius*exposed*rd::length(across)*across;
        out.windForce+=force;
        force.y-=mass[j]*q.gravity;
        forces[j]=force;
        out.downN-=force.y;
        out.aboutZNm+=centre.x*force.y-centre.y*force.x;
        out.aboutXNm+=centre.y*force.z-centre.z*force.y;
        // Uniform pressure on a post produces the same head displacement
        // as 3/8 of its total force acting at the end of a cantilever.
        out.swayLoad+=Vec{force.x,0,force.z}*(post?0.375:1.);
    }
    std::array<double,4> length{}, stiffness{}, embed{};
    double K=0;
    out.supportMask=0;
    int missing=-1;
    Vec unsupported{};
    for(unsigned i=0;i<4;++i) {
        const auto& p=members[posts[i]];
        double ground=q.bedY[i]-q.base.y;
        if(ground<=-buried) slip[i]=1;
        embed[i]=std::clamp(ground+buried,0.,0.9)*(1-slip[i]);
        if(embed[i]<=1e-6 || damage[posts[i]]>=1) {
            missing=int(i);
            unsupported+=Vec{p.b.x,0,p.b.z};
            continue;
        }
        out.supportMask|=1u<<i;
        length[i]=std::max(0.15,p.b.y-ground);
        stiffness[i]=3*E*inertia/(length[i]*length[i]*length[i]);
        K+=stiffness[i];
    }
    if(std::popcount(out.supportMask)<3){
        startFall(q,unsupported,out);
        return;
    }
    out.stiffness=K;
    out.effectiveKg=capKg+q.sheetKg+snow+(33./140)*(timber-capKg);
    // Balance vertical force and both horizontal moments. The checkerboard
    // term is the null mode of the four support equations. Choose it so an
    // absent toe carries no load, or zero for four equal bearing springs.
    double torsion=0;
    for(unsigned i=0;i<4;++i) {
        const auto p=foot(i);
        out.reaction[i]=0.25*(out.downN-out.aboutZNm*p.x/(halfX*halfX)+out.aboutXNm*p.z/(halfZ*halfZ));
        if(int(i)==missing) torsion=out.reaction[i]*(p.x*p.z>0?1.:-1.);
    }
    for(unsigned i=0;i<4;++i) {
        const auto p=foot(i);
        out.reaction[i]-=torsion*(p.x*p.z>0?1.:-1.);
        if(!(out.supportMask&(1u<<i))) continue;
        const unsigned j=posts[i];
        const double L=length[i],F=out.reaction[i];
        const Vec postLoad{forces[j].x,0,forces[j].z};
        Vec shear=(stiffness[i]/K)*out.swayLoad+0.625*postLoad;
        out.momentNm[j]=L*rd::length(shear-0.5*postLoad);
        out.euler[i]=rd::kPi*rd::kPi*E*inertia/(L*L);
        out.timberRatio[j]=std::max(0.,F)/std::min(out.euler[i],compression*section)
            +out.momentNm[j]/(bending*modulus);

        // Effective overburden grows linearly from the sand surface.
        // Integrate shaft traction over circumference and passive pressure
        // over width. Only the compressive case has toe bearing resistance.
        const double depth=embed[i];
        const double unitWeight=1650*q.gravity*(1-0.56*q.soilWet[i]);
        double areaPressure=0.5*unitWeight*depth*depth*2*r;
        out.pullout[i]=rd::kPi*0.38*areaPressure;
        out.bearing[i]=out.pullout[i]+22*unitWeight*depth*rd::kPi*r*r;
        out.lateral[i]=3.2*areaPressure;
        out.foundationRatio[i]=std::hypot(rd::length(shear)/std::max(1e-8,out.lateral[i]),
                            F/std::max(1e-8,F<0?out.pullout[i]:out.bearing[i]));
        overload(slip[i],out.foundationRatio[i],0.4);
    }
    // Load paths along warp and weft share the pressure. Each pair of
    // simply supported edge members carries half of the total sheet force.
    for(unsigned j:roof) {
        auto beam=members[j];
        Vec axis=rd::normalized(beam.b-beam.a);
        double span=j<6?rd::length(beam.b-beam.a):2*halfX;
        Vec f=0.25*sheet+forces[j];
        out.momentNm[j]=rd::length(f-axis*rd::dot(f,axis))*span/8;
        out.timberRatio[j]=out.momentNm[j]/(bending*modulus*railRatio*railRatio*railRatio);
    }
    for(unsigned j=0;j<8;++j) overload(damage[j],out.timberRatio[j],0.12);
    int remaining=0;
    for(unsigned i=0;i<4;++i) remaining+=damage[posts[i]]<1 && slip[i]<1;
    const auto broken=brokenMask();
    if(remaining<3 || (broken&0xe4u)) {
        startFall(q,out.swayLoad,out);
        return;
    }

    // Implicit midpoint gives external work = change in kinetic and
    // elastic energy + damping for each fixed-coefficient step.
    const double m=out.effectiveKg, c=0.36*std::sqrt(K*m);
    const Vec a=(out.swayLoad-K*(sway+0.5*interval*speed)-c*speed)
                /(m+0.5*interval*c+0.25*interval*interval*K);
    const Vec v=speed+0.5*interval*a;
    if(rd::lengthSq(sway+interval*v)>0.12*0.12) {
        // Beyond the small-deflection range the lashes disengage.
        startFall(q,out.swayLoad,out);
        return;
    }
    speed+=interval*a;
    sway+=interval*v;
    out.workJ+=interval*rd::dot(out.swayLoad,v);
    out.dampingJ+=interval*c*rd::lengthSq(v);
    out.elasticJ=0.5*K*rd::lengthSq(sway);
    out.kineticJ=0.5*m*rd::lengthSq(speed);
}

inline void CampFrame::startFall(const Loads& q,Vec drive,Report& out) {
    // The folding mode is offset by one shaft radius. Even dead-centred
    // compressive buckling can therefore depart from the upright position.
    Vec wind{q.wind.x,0,q.wind.z};
    // Give the single slipping mode a downwind sense. In still air
    // it folds toward the missing supports or follows its initial lean.
    if(rd::dot(drive,wind)<0) drive=wind;
    direction=rd::safeNormalized(drive,rd::safeNormalized(wind,rd::safeNormalized(sway,{0,0,1})));
    double floor=*std::max_element(q.bedY.begin(),q.bedY.end())-q.base.y;
    reach=std::clamp(height-floor-3*r,0.001,height+buried);
    theta=std::atan2(r,reach);
    omega=std::clamp(rd::dot(speed,direction)/std::hypot(reach,r),0.,50.);
    speed={};
    out.foldingJ=0.5*(capKg+q.sheetKg+(timber-capKg)/3)*
                 (reach*reach+r*r)*omega*omega;
    out.failedNow=true;
    out.shedKg+=snow;
    snow=0;
}

inline void CampFrame::fall(const Loads& q,Report& out) {
    if(settled()) return;
    // The moving ends carry one third of the posts' mass in kinetic
    // energy. The centres of those rods descend half the roof distance.
    const double length=std::hypot(reach,r);
    const double moving=capKg+q.sheetKg+(timber-capKg)/3;
    const double weight=q.gravity*(capKg+q.sheetKg+0.5*(timber-capKg));
    const double c=std::cos(theta), s=std::sin(theta);
    const Vec tangent=direction*c-Vec{0,s,0};
    const double tilt=std::atan(pitch)*(1-fraction());
    const Vec normal{0,std::cos(tilt),std::sin(tilt)};
    const double facing=std::abs(rd::dot(normal,tangent));
    // Resolve drag against the instantaneous motion. The quadratic step
    // cannot overshoot the local air velocity even during an extreme gust.
    double facingArea=(0.035+1.115*facing)*area()*q.coverage+2*r*8.;
    const double drag=0.5*q.airDensity*facingArea/moving;
    double v=length*omega;
    double free=v+interval*(weight/moving)*s;
    double air=rd::dot(q.wind,tangent);
    double factor=interval*drag*std::abs(air-free);
    double blown=std::max(0.,(free+factor*air)/(1+factor));
    double next=blown/(1+0.9*interval);
    double travel=std::min(maxAngle-theta,0.5*interval*(v+next)/length);
    double end=std::min(maxAngle,theta+travel);

    // Update speed from actual work, truncating the last step exactly at
    // the terrain. The one-way hinge can stop but cannot spring upright.
    double linear=length*travel;
    double potential=weight*length*(c-std::cos(end));
    double energy=0.5*moving*v*v+potential;
    double pressure=std::max(-energy,moving*(blown-free)*linear/interval);
    double dissipation=std::min(energy+pressure,moving*(blown-next)*linear/interval);
    energy=std::max(0.,energy+pressure-dissipation);
    theta=end;
    out.gravityJ+=potential;
    out.foldWindJ+=pressure;
    out.hingeLossJ+=dissipation;
    out.foldingJ=settled()?0.:energy;
    if(settled()) out.impactJ+=energy;
    omega=std::sqrt(std::max(0.,2*out.foldingJ/moving))/length;
}

inline double CampFrame::repairKg() const {
    // Replace damaged sections and use short stakes to reset loose feet.
    // The remainder of the original timber is salvaged.
    double cost=0;
    for(unsigned j=0;j<8;++j) cost+=damage[j]*mass[j];
    for(unsigned i=0;i<4;++i) cost+=0.25*slip[i]*mass[posts[i]];
    return std::min(timber,std::max(failed()?0.05*timber:0.,cost));
}
inline bool CampFrame::repair() {
    if(!(repairKg()>0)) return false;
    damage={}; slip={};
    sway=speed=direction={};
    reach=theta=omega=0;
    return true;
}

inline std::vector<double> CampFrame::snapshot() const {
    std::vector<double> data{1.,timber,phase,snow,moisture,sway.x,sway.z,speed.x,speed.z,
                             direction.x,direction.z,reach,theta,omega};
    data.insert(data.end(),damage.begin(),damage.end());
    data.insert(data.end(),slip.begin(),slip.end());
    return data;
}
inline bool CampFrame::restore(std::span<const double> d) {
    if(d.size()!=26 || d[0]!=1 || !validMass(d[1])) return false;
    for(double v:d) if(!std::isfinite(v)) return false;
    CampFrame next(d[1]);
    next.phase=d[2]; next.snow=d[3]; next.moisture=d[4];
    next.sway={d[5],0,d[6]}; next.speed={d[7],0,d[8]};
    next.direction={d[9],0,d[10]};
    next.reach=d[11]; next.theta=d[12]; next.omega=d[13];
    if(next.phase<0 || next.phase>=interval || next.snow<0 || next.snow>planArea*250 ||
       next.moisture<0 || next.moisture>1 || rd::lengthSq(next.sway)>0.12*0.12 ||
       rd::lengthSq(next.speed)>1e4 || next.reach<0 || next.reach>height+buried ||
       next.theta>maxAngle || next.omega<0 || next.omega>1e5) return false;
    for(unsigned i=14;i<26;++i) if(d[i]<0 || d[i]>1) return false;
    std::copy_n(d.begin()+14,8,next.damage.begin());
    std::copy_n(d.begin()+22,4,next.slip.begin());
    if(next.failed()) {
        if(next.reach<0.001 || std::abs(rd::lengthSq(next.direction)-1)>1e-10 ||
           next.theta<std::atan2(next.r,next.reach) || (next.settled() && next.omega!=0) ||
           next.snow!=0 || rd::lengthSq(next.speed)>0) return false;
    } else {
        if(next.theta!=0 || next.omega!=0 || rd::lengthSq(next.direction)>0 ||
           (next.brokenMask()&0xe4u)) return false;
        int feet=0;
        for(unsigned i=0;i<4;++i) feet+=next.damage[posts[i]]<1 && next.slip[i]<1;
        if(feet<3) return false;
    }
    *this=next;
    return true;
}
} // namespace tl::phys
