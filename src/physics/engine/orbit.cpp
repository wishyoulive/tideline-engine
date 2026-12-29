#include "physics/engine/orbit.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::orbit {
namespace {
using C = Constants;
constexpr double sphereArea=4*C::pi;

// Finite inside the reference radius, equivalent to a uniform-density interior.
Vec3 field(const Body& source, Vec3 displacement) {
    const double r=std::max({1.0,source.radius,length(displacement)});
    return displacement*(C::G*source.kg/(r*r*r));
}

Vec3 radial(double angle) { return {std::cos(angle),std::sin(angle),0}; }
Vec3 east(Vec3 v) { return {-v.y,v.x,0}; }

void kick(System& system,double dt) {
    auto& bodies=system.bodies;
    for(size_t i=0;i<bodies.size();++i) for(size_t j=i+1;j<bodies.size();++j) {
        auto& a=bodies[i];
        auto& b=bodies[j];
        Vec3 d=b.position-a.position;
        const double r=std::max(1.0,length(d));
        Vec3 scale=d*(dt*C::G/(r*r*r));
        a.velocity=a.velocity+scale*b.kg;
        b.velocity=b.velocity-scale*a.kg;
    }
}
} // namespace

System System::generate(uint32_t seed) {
    System s;
    auto sample=[seed](uint64_t channel){ return hashToUnit(splitmix64((uint64_t(seed)<<32)|channel)); };
    // Dimensionless main-sequence approximations for a narrow mass interval.
    double solarMasses=0.8+0.4*sample(1);
    double ageFraction=0.05+0.8*sample(2);
    s.ageYr=1e10*ageFraction*std::pow(solarMasses,-2.5);
    const double solarPower=sphereArea*C::au*C::au*1361.0;
    s.luminosityW=solarPower*std::pow(solarMasses,3.5)*(0.78+0.44*ageFraction);
    const double starR=6.96e8*std::pow(solarMasses,0.8);
    s.starTemperatureK=std::pow(s.luminosityW/(sphereArea*C::sigmaSB*starR*starR),0.25);
    s.bodies[Star]={solarMasses*C::sunMass,starR,{},{}};
    const double distance=C::au*std::sqrt(s.luminosityW/solarPower)*(0.95+0.1*sample(3));
    auto place=[&](Index i,double mass,double radius,double a,double angle,double eccentricity){
        // Start at periapsis using vis-viva. Other bodies perturb the orbits thereafter.
        const double r=a*(1-eccentricity);
        const double speed=std::sqrt(C::G*(s.bodies[Star].kg+mass)*(1+eccentricity)/r);
        s.bodies[i]={mass,radius,radial(angle)*r,east(radial(angle))*speed};
    };
    double satelliteKg=(0.6+0.8*sample(4))*C::moonMass;
    place(Home,C::earthMass+satelliteKg,wgs84::a,distance,2*C::pi*sample(5),0.02*sample(6));
    auto& primary=s.bodies[Home];
    const double separation=3.4e8+8e7*sample(7);
    const Vec3 axis=radial(2*C::pi*sample(8));
    const Vec3 dr=axis*separation;
    const Vec3 dv=east(axis)*std::sqrt(C::G*primary.kg/separation);
    // Resolve the planet-moon barycentre before centring the whole system.
    primary.position=primary.position-dr*(satelliteKg/primary.kg);
    primary.velocity=primary.velocity-dv*(satelliteKg/primary.kg);
    primary.kg=C::earthMass;
    s.bodies[Moon]={satelliteKg,1.74e6*std::cbrt(satelliteKg/C::moonMass),
                    primary.position+dr,primary.velocity+dv};
    place(Inner,C::earthMass*(0.1+0.7*sample(9)),4e6,distance*0.62,2*C::pi*sample(10),0.06);
    place(Outer,C::earthMass*(10+120*sample(11)),4e7,distance*3.6,2*C::pi*sample(12),0.02);
    place(Minor,1e17,22000,distance*1.9,2*C::pi*sample(13),0.21);
    double mass=0;
    Vec3 centre{};
    for(const auto& b:s.bodies){ mass+=b.kg; centre=centre+b.position*b.kg; }
    const auto v=s.momentum()*(1.0/mass);
    for(auto& b:s.bodies){ b.position=b.position-centre*(1.0/mass); b.velocity=b.velocity-v; }
    return s;
}

void System::advance(double dt) {
    if(!(dt>0) || !std::isfinite(dt)) return;
    kick(*this,dt*0.5);
    for(auto& b:bodies) b.position=b.position+b.velocity*dt;
    kick(*this,dt*0.5);
}

double System::energyJ() const {
    double e=0;
    for(size_t i=0;i<bodies.size();++i){
        const auto& b=bodies[i];
        e+=0.5*b.kg*dot(b.velocity,b.velocity);
        for(size_t j=0;j<i;++j)
            e-=C::G*b.kg*bodies[j].kg/length(b.position-bodies[j].position);
    }
    return e;
}

Vec3 System::momentum() const {
    Vec3 p{};
    for(auto& b:bodies) p=p+b.velocity*b.kg;
    return p;
}

Vec3 System::angularMomentum() const {
    Vec3 l{};
    for(auto& b:bodies) l=l+cross(b.position,b.velocity)*b.kg;
    return l;
}

Vec3 System::relativeGravity(Vec3 local) const {
    const auto& home=bodies[Home];
    Vec3 a=field(home,-local);
    for(unsigned i=0;i<Count;++i) if(i!=Home) {
        Vec3 d=bodies[i].position-home.position;
        a=a+field(bodies[i],d-local)-field(bodies[i],d);
    }
    return a;
}

double System::irradiance(Vec3 local) const {
    Vec3 origin=bodies[Home].position+local;
    Vec3 toStar=bodies[Star].position-origin;
    double r=length(toStar);
    Vec3 ray=toStar*(1/r);
    for(unsigned i=1;i<Count;++i){
        Vec3 d=bodies[i].position-origin;
        double along=dot(ray,d);
        if(along>0 && along<r && length(d-ray*along)<bodies[i].radius) return 0;
    }
    return luminosityW/(sphereArea*r*r);
}

void Surveyor::deploy(const System& s,double altitudeM) {
    const Body& b=s.bodies[System::Home];
    const double r=b.radius+altitudeM;
    Vec3 out=normalized(s.bodies[System::Star].position-b.position);
    position=out*r;
    velocity=east(out)*std::sqrt(C::G*b.kg/r);
}

double Surveyor::mass() const {
    double kg=payloadKg;
    for(unsigned i=active;i<stages.size();++i) kg+=stages[i].structureKg+stages[i].propellantKg;
    return kg;
}

double Surveyor::altitude(const System& s) const {
    return length(position)-s.bodies[System::Home].radius;
}

void Surveyor::step(System& s,double dt,bool thrust) {
    const double kg=mass();
    velocity=velocity+s.relativeGravity(position)*(0.5*dt);
    position=position+velocity*(0.5*dt);
    if(thrust){
        auto& stage=stages[active];
        const double spent=std::min(stage.propellantKg,dt*stage.thrustN/stage.exhaustSpeed);
        const double dv=stage.exhaustSpeed*std::log(kg/(kg-spent));
        const Vec3 up=normalized(position);
        const Vec3 along=normalized(velocity-up*dot(velocity,up));
        velocity=velocity+(along*std::cos(pitch)+up*std::sin(pitch))*dv;
        stage.propellantKg-=spent;
        deltaV+=dv;
        fuelUsedKg+=spent;
    }

    // Co-rotating, exponential demonstration atmosphere with a tenuous upper layer.
    const double h=std::max(0.0,altitude(s));
    const double rho=1.225*std::exp(-h/7300)+2e-9*std::exp((120000-h)/50000);
    const Vec3 air=east(position)*wgs84::omega;
    const Vec3 incoming=velocity-air;
    const double v=length(incoming);
    const double k=0.5*rho*2.1*(0.8+arrayM2)*v/mass();
    const Vec3 outgoing=incoming*(1/(1+dt*k));
    const double work=std::max(0.0,0.5*mass()*(dot(incoming,incoming)-dot(outgoing,outgoing)));
    dragWorkJ+=work;
    velocity=air+outgoing;

    const double solar=s.irradiance(position);
    const double watts=solar*arrayM2*0.28-220;
    if(watts<0) blackoutSeconds+=std::max(0.0,dt-batteryJ/(-watts));
    batteryJ=std::clamp(batteryJ+dt*watts,0.0,1.2e6);
    const double radiated=0.82*C::sigmaSB*(arrayM2+2)*std::pow(temperatureK,4);
    const double heatW=solar*(0.52*arrayM2+0.3)+((batteryJ>0)?220:0)-radiated;
    temperatureK+=(heatW*dt+work*0.04)/(mass()*850);

    position=position+velocity*(0.5*dt);
    s.advance(dt);
    velocity=velocity+s.relativeGravity(position)*(0.5*dt);
    elapsed+=dt;
    surfaceContact=altitude(s)<=0;
}

void Surveyor::advance(System& s,double seconds) {
    if(!(seconds>0) || !std::isfinite(seconds)) return;
    const double end=elapsed+seconds;
    while(elapsed<end && !surfaceContact) {
        auto& stage=stages[active];
        const double start=active==0 ? burnStart : secondStart;
        // Return to the absolute tick grid after each fractional burn.
        double dt=std::min(std::floor(elapsed)+1.0,end)-elapsed;
        const bool scheduled=elapsed>=start;
        if(!scheduled) dt=std::min(dt,start-elapsed);
        bool thrust=scheduled && stage.propellantKg>0 && stage.thrustN>0 && stage.exhaustSpeed>0;
        if(thrust) dt=std::min(dt,stage.propellantKg*stage.exhaustSpeed/stage.thrustN);
        if(dt>0 && elapsed+dt>elapsed) step(s,dt,thrust);
        else return;
        if(stage.propellantKg<1e-10 && scheduled) {
            stage.propellantKg=0;
            if(active+1<stages.size()){
                releasedKg+=stage.structureKg;
                ++active;
                secondStart=elapsed+secondDelay;
            }
        }
    }
}
} // namespace tl::phys::orbit
