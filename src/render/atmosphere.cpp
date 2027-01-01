#include "render/renderer.h"
#include "core/params.h"
#include "physics/engine/cloud_light.h"
#include "physics/engine/droplet_phase.h"

namespace tl {
namespace {
bool useGrid(bool headless){
    const auto& p=Params::I();
    const double mode=p.get("weather.live",-1);
    return p.get("physics.live",1)>0.5 && (mode<0 ? !headless : mode>0.5);
}
}

bool Renderer::weatherCoupled() const {
    return air.ready() && useGrid(headless) && Params::I().get("physics.live.couple",1)>0.5;
}

Precipitation Renderer::precipitationNow() const {
    const auto& p=Params::I();
    if(!weatherCoupled())
        return precipitation(p,float(foliageWeather.rainRate/Precipitation::maxFlux),float(foliageWeather.airTempC));
    const double rate=air.now.liquid+air.now.snow;
    auto result=precipitation(p,float(rate/Precipitation::maxFlux),float(air.now.airC));
    if(p.get("weather.precipitation",-1)<0 && rate>0)
        result.snowFraction=float(air.now.snow/rate);
    return result;
}

Atmosphere::Forcing Renderer::airForcing() const {
    const auto& p=Params::I();
    Atmosphere::Forcing f;
    f.solar=1361.*p.get("sun.intensity",6)/6.;
    f.cosine=std::max(0.,std::sin(p.get("sun.elevation",12)*3.141592653589793/180));
    f.seaC=p.get("ocean.temperatureC",18);
    f.seaSalinity=p.get("ocean.salinity",35);
    f.rate=p.get("weather.timeScale",1);
    f.relaxation=p.get("weather.frontPeriod",60);
    const double tide=p.get("ocean.tide",0);
    using H=phys::Hydrology;
    for(double h:catchment.terrain)
        if(h>=tide) f.resolvedM2+=H::dx*H::dx;
    if(!catchment.terrain.empty()){
        // The reference weather volume assigns five of eight rows to
        // ocean. Reduce that sea-spray source where local land displaces
        // it, down to zero in a fully inland chart.
        constexpr double marine=double(Atmosphere::mid+1)/Atmosphere::side;
        double land=f.resolvedM2/(H::dx*H::dx*catchment.terrain.size());
        f.marineFraction=std::clamp((1.-land)/marine,0.,1.);
    }
    return f;
}

void Renderer::resetAtmosphere(){
    air=Atmosphere{};
    airClock=airWater=airHeat=0;
    climateDirty=true;
    if(!world || !useGrid(headless)) return;
    const auto& p=Params::I();
    Atmosphere::Site site;
    site.seed=world->seed;
    if(world->isPlanet){
        site.latitude=world->site.coastLat;
        site.airC=world->site.annualTempC;
        site.humidity=std::clamp(0.55+0.20*world->site.annualRainM,0.38,0.9);
    }
    if(p.get("weather.airTempC",-100)>-100) site.airC=p.get("weather.airTempC");
    if(p.get("weather.humidity",-1)>=0) site.humidity=p.get("weather.humidity");
    site.seaC=p.get("ocean.temperatureC",18);
    site.pressure=p.get("weather.pressure",101325);
    site.gravity=p.get("core.gravity",9.81);
    site.cover=p.get("sky.clouds",0.16);
    site.base=p.get("sky.cloud.base",1250);
    site.top=p.get("sky.cloud.top",2900);
    site.wind=p.get("wind.speed",4.5);
    site.heading=p.get("wind.angle",0);
    site.nuclei=1e6*p.get("weather.nuclei",100);
    site.variability=p.get("weather.variability",1);
    site.regional=p.get("weather.regional",0)>.5;
    site.noxPpb=p.get("weather.noxPpb",.2);
    site.ozonePpb=p.get("weather.ozonePpb",20);
    air.init(site,airForcing());
    airWater=catchment.budget.evaporation+catchment.aquifer.state.transpiredKg;
    airHeat=catchment.budget.airSensibleJ;
}

void Renderer::advanceAtmosphere(double dt){
    falloutCount=0;
    if(!useGrid(headless)) return;
    if(!air.ready()) resetAtmosphere();
    if(!air.ready()) return;
    auto& p=Params::I();
    const bool coupled=weatherCoupled();
    if(coupled && dt>0){
        // Align the clocks on coupling, including when loading a formerly
        // dry chart whose passive soil clock had stopped.
        airClock=catchment.elapsed;
    }
    const double vapour=catchment.budget.evaporation+catchment.aquifer.state.transpiredKg;
    const double heat=catchment.budget.airSensibleJ;
    constexpr double interval=phys::Hydrology::interval;
    airClock+=std::clamp(dt,0.,1.);
    while(airClock>=interval-1.e-9){
        auto f=airForcing();
        if(coupled){
            f.vapourKg=vapour-airWater;
            f.sensibleJ=heat-airHeat;
        } else f.resolvedM2=0;
        if(std::abs(p.get("wind.speed",4.5)-air.now.wind)>1.e-5 ||
           std::abs(p.get("wind.angle",0)-air.now.heading)>1.e-5)
            air.setWind(p.get("wind.speed",4.5),p.get("wind.angle",0));
        if(!air.advance(interval,f)){
            std::fprintf(stderr,"[atmosphere] integration rejected at %.3f s\n",air.elapsed());
            break;
        }
        if(coupled){
            const bool automatic=p.get("weather.precipitation",-1)<0;
            const auto precip=precipitationNow();
            const double rate=Precipitation::maxFlux;
            // Manual rain is a freshwater override. It still receives
            // independently settling dry salt. Each delivered rate already
            // includes the accelerated atmospheric time scale.
            if(falloutCount<fallout.size()) fallout[falloutCount++]={
                automatic ? air.now.liquid : precip.liquid()*rate,
                automatic ? air.now.snow : precip.snowFraction*precip.intensity*rate,
                1000.*(air.now.drySalt+(automatic ? air.now.wetSalt : 0.))};
            p.set("wind.speed",air.now.wind);
            p.set("wind.angle",air.now.heading);
        }
        airWater=vapour;
        airHeat=heat;
        airClock=std::max(0.,airClock-interval);
        climateDirty=true;
    }
    if(coupled){
        const auto obs=precipitationNow();
        foliageWeather.airTempC=obs.airTempC;
        foliageWeather.humidity=p.get("weather.humidity",-1);
        if(foliageWeather.humidity<0) foliageWeather.humidity=air.now.humidity;
        foliageWeather.rainRate=obs.intensity*Precipitation::maxFlux;
    }
}

int Renderer::requestedLightSweeps() const {
    auto& p=Params::I();
    if(!weatherCoupled() || air.now.sky.cloudFraction<.002 || p.get("weather.volume",1)<=0 ||
       lightDir.y<=0 || sunDirIntensity.w<=0) return 0;
    return int(std::round(std::clamp(p.get("weather.lightSweeps",phys::CloudLight::defaultSweeps),
                                     0.,double(phys::CloudLight::maxSweeps))));
}

double Renderer::dropletRadiusM() const {
    return weatherCoupled() && Params::I().get("weather.dropletPhase",1)>.5 ?
           air.now.sky.liquidRadiusM : 0.;
}

void Renderer::advanceFrameCatchment(double dt){
    // The 100 ms weather tick has already published its cloud volume and
    // fallout. The soil budget feeds the next tick, so its integration
    // and this frame's light transport can run independently.
    if(!climateDirty || !simWorkers || simWorkers->size()<2 ||
       int(Params::I().get("sim.workers",0))==1 || requestedLightSweeps()==0){
        advanceCatchment(dt);
        return;
    }
    stageAtmosphere(dt);
}

void Renderer::stageAtmosphere(double catchmentDt){
    const int sweeps=requestedLightSweeps();
    const double dropletG=sweeps ? phys::DropletPhase::asymmetry(dropletRadiusM()) : .85;
    const V3 delta=lightDir-lightGridSun;
    if(!climateDirty && lightGridSweeps==sweeps && lightGridG==dropletG && (!sweeps || dot(delta,delta)==0)){
        if(catchmentDt>=0) advanceCatchment(catchmentDt);
        return;
    }
    auto& g=*gpu;
    static_assert(Atmosphere::side==8);
    using Light=phys::CloudLight;
    std::array<RegionalWeather::Volume,4> packed{};
    std::array<Light::Budget,2> budgets{};
    const int grids=air.region() && weatherCoupled() ? 2 : 1;
    const int jobs=grids+int(catchmentDt>=0);
    auto compute=[&](int task){
        if(task==grids){ advanceCatchment(catchmentDt); return; }
        const auto dx=task ? RegionalWeather::dx : Atmosphere::dx;
        const Light::Grid grid{8,8,8,dx,Atmosphere::dz,dx};
        auto& medium=packed[task*2];
        medium=task ? air.region()->optics(air.volume) : air.volume;
        if(!sweeps) return;
        std::array<float,RegionalWeather::cells> beam{};
        budgets[task]=Light::solve(grid,medium,{lightDir.x,lightDir.y,lightDir.z},
                                   packed[task*2+1],sweeps,.0005,dropletG,
                                   task ? std::span<float>(beam) : std::span<float>());
        // The regional model has no vertical momentum solve. Reserve
        // the fourth channel for the angular solver's direct beam.
        if(task) for(size_t c=0;c<beam.size();++c) medium[c].w=beam[c];
    };
    // The atmospheric state is immutable throughout this batch. Each
    // worker writes a separate pair of volumes or the catchment. Join
    // before touching Vulkan staging memory or feeding runoff downstream.
    if(jobs>1 && simWorkers && Params::I().get("sim.workers",0)!=1)
        simWorkers->chunks(jobs,compute);
    else for(int i=0;i<jobs;++i) compute(i);
    if(headless && Params::I().get("perf.breakdown",0)>.5) for(int i=0;i<grids;++i){
        const auto& b=budgets[i];
        if(b.incident>0) std::fprintf(stderr,"[%s] sweeps=%u direct=%.7f diffuse=%.7f absorbed=%.7f pending=%.7f error=%.4g g=%.7f\n",
            i ? "regional-light" : "cloud-light",b.sweeps,b.directEscape/b.incident,b.diffuseEscape/b.incident,
            b.absorbed/b.incident,b.remaining/b.incident,b.imbalance()/b.incident,dropletG);
    }
    lightGridSweeps=sweeps;
    lightGridG=dropletG;
    lightGridSun=lightDir;
    g.writeBuffer(climateStaging,packed.data(),sizeof(packed));
    climateDirty=false;
    climateStaged=true;
}

void Renderer::uploadAtmosphere(VkCommandBuffer cmd){
    // Initialization and frames without a concurrent soil update still
    // refresh here. Record the transfer in the usual command order.
    stageAtmosphere();
    if(!climateStaged) return;
    auto& g=*gpu;
    g.transition(cmd,climateTex,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
        VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,
        VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_TRANSFER_WRITE_BIT);
    VkBufferImageCopy c{};
    c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
    c.imageExtent={8,8,32};
    vkCmdCopyBufferToImage(cmd,climateStaging.handle,climateTex.image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&c);
    g.transition(cmd,climateTex,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
        VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT,
        VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
    climateStaged=false;
}
} // namespace tl
