#pragma once
#include "physics/engine/weather3d.h"
#include "world/shore_state.h"

namespace tl {

// A 32 km grid with the central four columns replaced by the 8 km
// fine grid. Pressure and vertical motion stay on the fine grid. The
// outer columns transport thermodynamic tracers in the resolved winds
// and use the same rain, snow, radiation and air/sea exchange equations.
class RegionalWeather final : private phys::w3d::TracerBoundary {
public:
    using Model=phys::w3d::WeatherModel3D;
    static constexpr int side=8, ratio=4, inner=side/ratio;
    static constexpr int edge=(side-inner)/2, cells=side*side*side;
    static constexpr double dx=4000,dz=375;
    using Volume=std::array<F4,cells>;
    struct Budget {
        double airKg=0,precipKg=0;
        double intoFineKg=0,intoFineJ=0; // signed net water and moist enthalpy
        double fromSurfaceKg=0,fromSurfaceJ=0;
        double nitrogenMol=0,oxidantMol=0;
        double intoFineNitrogenMol=0,intoFineOxidantMol=0;
    };
    const Model& grid() const { return coarse; }
    Budget budget() const;
    phys::w3d::CloudOptics cloudOptics() const;
    Volume optics(const Volume& fine) const;
    // Each exterior column stores its surface and eight cell records.
    static constexpr int stateSize=4+(side*side-inner*inner)*(3+8*side);
    static constexpr int gasSize=2+(side*side-inner*inner)*4*side;
    int records() const { return stateSize+(coarse.config().traceChemistry ? gasSize : 0); }
    static constexpr bool covered(int i,int j){
        return i>=edge && i<edge+inner && j>=edge && j<edge+inner;
    }
private:
    friend class Atmosphere;
    explicit RegionalWeather(const Model& fine);
    void advance(Model& fine,double dt,double seaC);
    void save(std::vector<double>& data) const;
    bool restore(std::span<const double> data);
    struct Wind {
        double positive=0,negative=0;
        Mix toLow{},toHigh{};
    };
    using Lines=std::array<Wind,side*inner>;
    Model coarse;
    Budget total;
    Lines alongX{},alongZ{};
    Mix crossing(bool x,int line,int k,double speed,double weight,const Mix& outgoing) override;
    void transport(double dt);
    template<class S,class V> static void fields(S& s,V visit);
};
} // namespace tl
