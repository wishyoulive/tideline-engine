#include "physics/engine/orbit.h"
#include "sim/mission.h"
#include "core/params.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <vector>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::orbit;

static std::vector<std::string> readLines(const char* path) {
    std::ifstream in(path);
    std::string row;
    std::vector<std::string> lines;
    while(std::getline(in,row)) {
        assert(std::count(row.begin(),row.end(),',')==21);
        assert(row.find("nan")==std::string::npos && row.find("inf")==std::string::npos);
        lines.push_back(row);
    }
    return lines;
}
int main() {
    for (uint32_t seed : {0u,1337u,1729u,0xffffffffu}) {
        auto s=System::generate(seed);
        auto original=s;
        const auto initial=s.energyJ();
        const auto m0=s.momentum(), l0=s.angularMomentum();
        const auto normal=normalized(s.bodies[System::Star].position-s.bodies[System::Home].position);
        // The largest seed happens to place the probe in a lunar eclipse.
        auto daylight=s;
        if(seed==0xffffffffu) assert(s.irradiance(normal*7e6)==0);
        daylight.bodies[System::Moon].radius=0;
        assert(daylight.irradiance(normal*7e6)>1000);
        assert(s.irradiance(normal*(-7e6))==0);
        assert(s.luminosityW!=System::generate(seed+1).luminosityW);
        double pScale=0;
        for(auto& b:s.bodies) pScale+=length(b.velocity)*b.kg;
        for(int i=0;i<8640;++i) s.advance(10);
        const double error=std::abs((s.energyJ()-initial)/initial);
        assert(error<1e-10);
        assert(length(s.momentum()-m0)<1e-11*pScale);
        assert(length(s.angularMomentum()-l0)<1e-11*length(l0));
        Surveyor coast;
        coast.deploy(original,360000);
        coast.burnStart=10000;
        const double r=length(coast.position);
        const double period=2*Constants::pi*std::sqrt(r*r*r/(Constants::G*Constants::earthMass));
        const Vec3 start=coast.position;
        coast.advance(original,period);
        assert(length(coast.position-start)/r<0.001);
        assert(coast.dragWorkJ>0 && coast.mass()==416 && !coast.surfaceContact);
        std::printf("seed %u system energy drift %.3g, coast closure %.1f m\n",seed,error,length(coast.position-start));
    }
    auto s=System::generate(1337);
    Surveyor craft;
    craft.deploy(s,360000);
    const double m=craft.mass();
    const double dv=2800*std::log(m/(m-14))+3100*std::log((m-59)/(m-68));
    craft.advance(s,100);
    assert(craft.active==1 && craft.fuelUsedKg==14 && craft.releasedKg==45);
    craft.advance(s,5900);
    assert(std::abs(craft.deltaV-dv)<1e-8);
    assert(std::abs((craft.mass()+craft.fuelUsedKg+craft.releasedKg)-m)<1e-8);
    assert(craft.altitude(s)>300000 && !craft.surfaceContact);
    auto night=System::generate(1);
    Surveyor unpowered;
    unpowered.deploy(night,350000);
    unpowered.arrayM2=0;
    unpowered.advance(night,3600);
    assert(unpowered.batteryJ==0 && std::abs(unpowered.blackoutSeconds-(3600-600000.0/220))<1e-6);
    defineMissionParams();
    constexpr auto path="test_orbit_telemetry.csv";
    assert(runMission(1337,path,-1)==1);
    assert(runMission(1337,path,6000)==0);
    auto a=readLines(path);
    assert(a.size()==602);
    assert(runMission(1337,path,6000)==0 && readLines(path)==a);
    auto& p=Params::I();
    p.set("mission.sample",60);
    assert(runMission(1337,path,6000)==0);
    auto b=readLines(path);
    assert(b.size()==102);
    for(size_t j=1;j<b.size();++j) assert(a[1+(j-1)*6]==b[j]);
    p.set("mission.pitch",8);
    assert(runMission(1337,path,6000)==0 && readLines(path)!=b);
    p.set("mission.stage1.fuel",-1);
    assert(runMission(1337,path,10)==1);
    std::remove(path);
    std::puts("PASS N-body invariants, eclipse, orbit closure, mass, staging, battery, CSV replay and parameter validation");
}
