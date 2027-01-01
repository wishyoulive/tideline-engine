#pragma once
#include "physics/engine/weather3d.h"
#include "sim/marine_aerosol.h"
#include "sim/regional_weather.h"
#include "core/precipitation.h"
#include "world/shore_state.h"
#include <memory>

namespace tl {

// One finite atmospheric column overlaps the 256×160 m active catchment.
// Surface exchanges are integrated kg and J. Domain fallout is kg/m².
class Atmosphere {
public:
    static constexpr int side=MarineAerosol::side, mid=side/2;
    static constexpr double dx=1000,dz=375,area=dx*dx;
    static_assert(dx*RegionalWeather::ratio==RegionalWeather::dx && dz==RegionalWeather::dz &&
                  side==RegionalWeather::side);
    static constexpr size_t maxState=16384+RegionalWeather::stateSize+RegionalWeather::gasSize+
                                     4*RegionalWeather::cells;
    using Model=phys::w3d::WeatherModel3D;
    struct Site {
        uint32_t seed=1337;
        double latitude=25, airC=20, seaC=18, pressure=101325, gravity=9.81;
        double humidity=0.76,cover=0.16,base=1250,top=2900,nuclei=1e8;
        double wind=4.5,heading=0,variability=1;
        bool regional=false;
        double noxPpb=0,ozonePpb=20;
    };
    struct Forcing {
        double cosine=0.45,solar=1361;
        double resolvedM2=0,seaC=18;
        double vapourKg=0,sensibleJ=0;
        double rate=1, relaxation=3600;
        double seaSalinity=35, marineFraction=1; // g/kg, regional marine fraction [0,1]
    };
    struct Reading {
        double airC=20,humidity=0.76,pressure=101325,wind=0,heading=0;
        double cloudX=0,cloudZ=0,extinction=0;
        double solar=0,longwave=0,liquid=0,snow=0;
        phys::w3d::CloudOptics optics, sky;
        double drySalt=0, wetSalt=0; // central delivery, kg salt/m²/s of caller time
        double aerosolExtinction=0, aerosolOpticalDepth=0, saltUgM3=0; // 1/m, 1, µg/m³
    } now;
    struct Inventory {
        double localVapourKg=0, localSensibleJ=0;
        double marineVapourKg=0, marineSensibleJ=0;
        double liquidKgM2=0, snowKgM2=0;
        double suppliedLiquid=0, suppliedSnow=0;
        double externalVapourKg=0, externalSensibleJ=0;
    } sum;
    void init(const Site&,const Forcing&);
    bool advance(double dt,const Forcing&);
    bool ready() const { return bool(grid); }
    const Model& model() const { return *grid; }
    const RegionalWeather* region() const { return surroundings.get(); }
    MarineAerosol::Budget aerosolBudget() const {
        return spray ? spray->budget() : MarineAerosol::Budget{};
    }
    double elapsed() const { return grid ? grid->simTime : 0; }
    double fractionalTime() const { return accumulated; }
    void setWind(double speed,double radians);
    std::array<F4,side*side*side> volume{};
    std::vector<double> snapshot() const;
    bool restore(std::span<const double> data);
private:
    std::unique_ptr<Model> grid;
    std::unique_ptr<MarineAerosol> spray;
    std::unique_ptr<RegionalWeather> surroundings;
    double surfaceK=293.15,pressure=101325,gravity=9.81,nuclei=1e8,coriolis=0;
    double cosine=0.45,solar=1361,resolved=0;
    double targetX=0,targetZ=0,relativeHumidity=0.76;
    double accumulated=0,liquidHold=0,snowHold=0;
    void setup(bool gases);
    void initializeAir(Model& a,const Site& site);
    void describe();
    void advectBoundary(double dt,double relaxation);
    template<class Self,class V> static void fields(Self& s,V&& visit);
};

} // namespace tl
