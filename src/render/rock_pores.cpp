#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"

namespace tl {

void Renderer::initPores(const Checkpoint* saved){
    pores.assign(world->rocks.size(),{});
    poreTime=saved?saved->poreTime:0;
    const auto& params=Params::I();
    for(size_t i=0;i<pores.size();++i){
        const auto& r=world->rocks[i];
        auto& site=pores[i];
        double temp=r.centerRad.y<params.get("ocean.tide",0)
            ? params.get("ocean.temperatureC",18):foliageWeather.airTempC;
        site.gas.reset(r,world->materialRec(int(r.ident.y)),temp,params.get("weather.pressure",101325));
        if(saved && i<saved->pores.size()){
            if(site.gas.restore(saved->pores[i].cells)) site.flux=saved->pores[i].flux;
            else std::fprintf(stderr,"[pores] incompatible cavity geometry at rock %zu\n",i);
        }
    }
}

phys::GasBoundary Renderer::poreBoundary(size_t index,int& land,
                                        const phys::Hydrology::Forcing& forcing){
    using Grid=phys::Hydrology;
    const auto& r=world->rocks[index];
    auto& site=pores[index];
    phys::GasBoundary b;
    const auto& params=Params::I();
    b.pressurePa=std::clamp(weatherCoupled() ? air.now.pressure : params.get("weather.pressure",101325),1.,1.e7);
    b.salinity=forcing.salinity;
    b.gravity=std::max(0.,params.get("core.gravity",9.81));
    b.windMs=forcing.boundary.windMs;
    b.airC=forcing.tempC;
    b.waterC=forcing.boundary.seaC;
    const auto& albedo=world->materialRec(int(r.ident.y)).p[2];
    double absorbed=1-std::clamp(0.2126*albedo.x+0.7152*albedo.y+0.0722*albedo.z,0.,1.);
    b.heatW=forcing.boundary.solarWm2*absorbed*PI*r.radiiRot.x*r.radiiRot.z;
    // Samples outside the solid avoid the dry obstacle cells at its centre.
    // Sea water is an open boundary. An exposed boulder draws from the
    // actual puddle next to it, with a finite solvent budget.
    site.count=0;
    land=-1;
    double stock=-1;
    double elevation=0;
    for(int k=0;k<8;++k){
        double angle=k*(double(PI)/4);
        double radius=1.24*std::max(r.radiiRot.x,r.radiiRot.z)+0.22;
        double x=r.centerRad.x+std::sin(angle)*radius;
        double z=r.centerRad.z-std::cos(angle)*radius;
        double sx=(x-SWASH_X0)/Grid::dx,sz=(z-SWASH_Z0)/Grid::dx;
        bool mapped=sx>=0 && sz>=0 && sx<Grid::nx && sz<Grid::nz;
        if(!mapped) continue;
        auto wet=surfaceAt(x,z);
        if(wet.depth>0.006){
            elevation+=wet.elevation();
            site.outlets[site.count++]={x,z,wet.depth};
        }
        int cell=int(sz)*Grid::nx+int(sx);
        double water=catchment.cells[cell].water;
        if(water>stock){
            stock=water;
            land=cell;
        }
    }
    if(site.count){
        b.waterLevel=elevation/site.count;
        land=-1;
    } else if(land>=0){
        auto& c=catchment.cells[land];
        const double dissolved=std::min(phys::columnDissolvedGm2(c.water,c.salt),c.water/3*1000);
        b.availableWaterKg=c.water*Grid::dx*Grid::dx;
        b.salinity=c.water>0 ? dissolved/(c.water+dissolved*0.001):0;
        b.waterC=catchment.columns[land].surfaceC;
        b.wetness=std::clamp(c.water/0.35,0.,1.);
    } else b.availableWaterKg=0;
    return b;
}

void Renderer::transferPoreLiquid(int i,const phys::GasFlux& flow,double inletC){
    using namespace phys;
    using namespace column_detail;
    if(i<0 || (flow.waterInKg==0 && flow.saltInKg==0)) return;
    auto& cell=catchment.cells[i];
    auto& col=catchment.columns[i];
    auto mediumType=medium(catchment.substrate[i]);
    const double area=Hydrology::dx*Hydrology::dx;
    const double water=flow.waterInKg/area,salt=flow.saltInKg*1000/area;
    const double before=skinEnergy(mediumType,cell,col.surfaceC);
    double transfer=Groundwater::Parcel::liquid(water,salt,water>0?inletC:flow.temperatureC).heat;
    cell.water=std::max(0.,cell.water-water);
    cell.salt=std::max(0.,cell.salt-salt);
    col.surfaceC=(before-transfer+w3d::Lf0*cell.snow-dissolution*columnDissolvedGm2(cell.water,cell.salt)) /
                 (skinCapacity(mediumType,cell)+w3d::Cl*cell.water+w3d::Ci*cell.snow);
    if(water>=0) catchment.budget.exportedJ+=transfer*area;
    else catchment.budget.externalJ-=transfer*area;
    auto& image=catchment.image[i];
    image.liquid=float(cell.water);
    image.crust=float(std::max(0.,cell.salt-columnSolubility*cell.water));
    catchment.updateProperties(i,{});
    catchmentDirty=true;
}

void Renderer::advancePores(double dt,const phys::Hydrology::Forcing& forcing){
    const auto& params=Params::I();
    if(pores.empty() || !(dt>0) || params.get("rock.pores",1)<0.5) return;
    poreTime+=std::min(1.,dt);
    while(poreTime+1e-9>=phys::Hydrology::interval){
        poreTime=std::max(0.,poreTime-phys::Hydrology::interval);
        for(size_t i=0;i<pores.size();++i){
            auto& site=pores[i];
            int land;
            auto boundary=poreBoundary(i,land,forcing);
            auto flow=site.gas.advance(phys::Hydrology::interval,boundary);
            if(!flow.accepted) continue;
            site.flux.record(flow);
            transferPoreLiquid(land,flow,boundary.waterC);
            if(params.get("swash.enabled",1)>0.5 && params.get("swash.foam.population",1)>0.5)
                site.release(reactions,boundary);
            else {
                site.flux.unresolvedKg+=site.flux.pendingKg;
                site.flux.pendingKg=0;
            }
        }
    }
}

void Renderer::publishPores(){
    std::array<F4,64> records{};
    for(size_t i=0;i<std::min(pores.size(),records.size());++i){
        auto& g=pores[i].gas;
        double pressure=std::max({g.pressurePa(0),g.pressurePa(1),g.pressurePa(2)});
        records[i]={float(g.saturation()),float(g.temperatureC()),float(pressure),float(pores[i].flux.bubbleKg)};
    }
    gpu->writeBuffer(poreUbo,records.data(),sizeof(records));
}

} // namespace tl
