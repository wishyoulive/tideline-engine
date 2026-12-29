// Deterministic moving coastal charts on a seeded ellipsoid. Terrain tiles are
// defined in global metres along the coast, independent of the current origin.
#include "world/world.h"
#include "world/drainage.h"
#include "world/surface_chart.h"
#include "physics/engine/planet.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>

namespace tl {
namespace {
using namespace phys;
constexpr int span = World::sectorWidth;
constexpr int pitch = 4;
constexpr int cols = 3*span/pitch+1, rows = World::HM/pitch+3;
constexpr double tau = 360*wgs84::deg;
constexpr double bendAmplitude = 0.4, bendPeriod = 12; // in channel widths

struct Strip {
    PlanetSite site;
    float shoreline[cols]{};
    std::vector<double> relief;
};

// Locate the first sea-level crossing on a set of geodesic rays. Select the
// shortest successful ray and refine the crossing to a few centimetres.
bool findCoast(const PlanetTerrain& planet, double lat, double lon, GeoPoint& anchor) {
    const bool ocean = planet.isOcean(lat,lon);
    double best = 20.0e6;
    bool found = false;
    for(int k=0;k<24;++k) {
        double bearing = 15*k, lo = 0;
        while(lo < best) {
            double hi = std::min(best,lo*1.35+5000);
            auto p = geodesicDirect(lat,lon,bearing,hi);
            if(planet.isOcean(p.latDeg,p.lonDeg) != ocean) {
                while(hi-lo > 0.02) {
                    double mid = (lo+hi)*0.5;
                    p = geodesicDirect(lat,lon,bearing,mid);
                    if(planet.isOcean(p.latDeg,p.lonDeg)==ocean) lo = mid;
                    else hi = mid;
                }
                best = hi;
                anchor = geodesicDirect(lat,lon,bearing,best);
                found = true;
                break;
            }
            lo = hi;
        }
    }
    return found;
}

double sample(const std::vector<double>& h, double u, double v) {
    int i = int(u), j = int(v);
    const auto* a = h.data()+j*cols+i;
    return std::lerp(std::lerp(a[0],a[1],u-i),std::lerp(a[cols],a[cols+1],u-i),v-j);
}

Vec3 sphere(double lat,double lon) {
    if(std::abs(lat)==90) return {0,0,lat>0 ? 1. : -1.};
    double beta=authalicLatitudeRad(lat),lambda=(lon==180 ? -180 : lon)*wgs84::deg;
    return {std::cos(beta)*std::cos(lambda),std::cos(beta)*std::sin(lambda),std::sin(beta)};
}

// The nearest interpolated crossing can lie on the wrong side of a bay.
// Refine every competing reach within a conservative chord-distance bound.
PlanetDrainage::Mouth findMouth(const PlanetTerrain& planet,double lat,double lon) {
    auto graph=planetDrainage(planet);
    if(!graph) return {};
    // Resolve at least four 2 m catchment cells across the water surface.
    constexpr double minimumQ=(8./7.2)*(8./7.2);
    auto best=graph->refineMouth(planet,graph->coast(lat,lon,minimumQ).cell);
    if(best.cell<0) return {};
    Vec3 target=sphere(lat,lon);
    auto chord=[&](const GeoPoint& p) {
        return wgs84::R_authalic*length(target-sphere(p.latDeg,p.lonDeg));
    };
    double nearest=chord(best.position);
    for(const auto& m:graph->mouths()) {
        if(m.dischargeM3s<minimumQ || m.cell==best.cell) continue;
        const auto& c=graph->cells()[m.cell];
        // Both endpoints and the interpolated and refined points lie on
        // the same arc. None of their chords can exceed the reach length.
        if(chord(m.position)>nearest+c.lengthM || chord(c.center)>nearest+c.lengthM ||
           chord(graph->cells()[c.receiver].center)>nearest+c.lengthM) continue;
        auto next=graph->refineMouth(planet,m.cell);
        if(next.cell<0) continue;
        double d=chord(next.position);
        if(d<nearest || (d==nearest && next.cell<best.cell)) {
            nearest=d;
            best=next;
        }
    }
    return best;
}

RiverChart makeRiver(const PlanetDrainage::Mouth& m,uint64_t key) {
    RiverChart r;
    r.outlet=m.cell;
    r.order=m.order;
    r.mouthLat=m.position.latDeg;
    r.mouthLon=m.position.lonDeg;
    r.catchmentM2=m.catchmentM2;
    r.dischargeM3s=m.dischargeM3s;
    // Mean-flow hydraulic geometry (SI). A parabolic bed has mean depth
    // 2/3 of its centre depth. Keep the full geometry on very large rivers.
    r.widthM=7.2*std::sqrt(r.dischargeM3s);
    r.depthM=1.5*0.27*std::pow(r.dischargeM3s,0.39);
    r.phaseRad=tau*double(key>>11)*0x1p-53;
    r.sourceZ=SHORE_Z0+SHORE_NZ*SHORE_CELL;
    // Put one bank in the first window even if the river spans many sectors.
    r.mouthX=std::max(0.,0.5*r.widthM-32);
    r.sourceX=r.centerX(r.sourceZ);
    r.sourceDxDz=bendAmplitude*tau/bendPeriod*
        std::cos(r.phaseRad+tau*r.sourceZ/(bendPeriod*r.widthM));
    const double area=(2./3.)*r.widthM*r.depthM;
    r.velocityMps=r.dischargeM3s/area;
    // Invert Manning's equation using the exact parabolic wetted perimeter.
    const double a=4*r.depthM/r.widthM;
    const double perimeter=0.5*r.widthM*(std::hypot(1.,a)+std::asinh(a)/a);
    constexpr double roughness=0.030;
    const double rootSlope=roughness*r.velocityMps/std::pow(area/perimeter,2./3.);
    r.slope=rootSlope*rootSlope;
    return r;
}
} // namespace

double RiverChart::centerX(double z) const {
    if(!(widthM>0)) return 0;
    return mouthX+bendAmplitude*widthM*
        (std::sin(phaseRad+tau*z/(bendPeriod*widthM))-std::sin(phaseRad));
}

double RiverChart::widthAt(double z) const {
    if(!(widthM>0)) return 0;
    // A ten-degree flare on each side opens the estuary into the shelf.
    return std::hypot(widthM,2*std::tan(10*phys::wgs84::deg)*std::max(0.,sourceZ-z));
}

double RiverChart::depthAt(double x) const {
    if(!(widthM>0)) return 0;
    double u=2*(x-sourceX)/widthM;
    return std::abs(u)<1 ? depthM*(1-u*u) : 0;
}

double RiverChart::fluxM2s(double x) const {
    return velocityMps*depthAt(x);
}

double RiverChart::fluxM3s(double x0,double x1) const {
    if(!(widthM>0 && x1>x0)) return 0;
    const double a=std::clamp(2*(x0-sourceX)/widthM,-1.,1.);
    const double b=std::clamp(2*(x1-sourceX)/widthM,-1.,1.);
    // Integral of (3/4) Q (1-u^2) du. Never renormalize a clipped window.
    return 0.25*dischargeM3s*(b-a)*(3-a*a-a*b-b*b);
}

struct PlanetStream {
    phys::PlanetTerrain planet;
    bool surface=false;
    phys::GeoPoint anchor;
    RiverChart river;
    double inlandBearing = 0;
    uint64_t key = 0;
    std::map<int64_t,Strip> cache;

    explicit PlanetStream(uint32_t s)
        : planet(phys::PlanetParams{.seed=phys::splitmix64(s),.detailSeed=phys::splitmix64(s+1ull)}) {}

    bool locate(double lat, double lon,bool atRiver) {
        PlanetDrainage::Mouth mouth;
        if(atRiver) {
            mouth=findMouth(planet,lat,lon);
            if(mouth.cell<0) return false;
            anchor=mouth.position;
        } else if(!findCoast(planet,lat,lon,anchor)) return false;
        auto h = [&](double az) {
            auto p = phys::geodesicDirect(anchor.latDeg,anchor.lonDeg,az,500);
            return planet.elevationM(p.latDeg,p.lonDeg);
        };
        inlandBearing = std::atan2(h(90)-h(270),h(0)-h(180))/phys::wgs84::deg;
        key = phys::hash3i(std::llround(anchor.latDeg*1e6),std::llround(anchor.lonDeg*1e6),0,
                           planet.params().detailSeed);
        if(atRiver) river=makeRiver(mouth,key);
        return true;
    }

    void generateStrip(int64_t index, Strip& result) const {
        using namespace phys;
        const double x0 = index*double(span);
        const auto coast = geodesicDirect(anchor.latDeg,anchor.lonDeg,inlandBearing+90,x0-river.mouthX);
        const auto land = geodesicDirect(coast.latDeg,coast.lonDeg,inlandBearing,800);
        const auto dir = geodeticToUnit(land.latDeg,land.lonDeg);
        const auto tectonic = planet.tectonicState(dir);
        const auto climate = planet.climateSummary(dir);
        const auto soil = planet.soilAt(dir);
        auto& site = result.site;
        if(river.outlet>=0) {
            site.river=river;
            site.river.mouthX-=x0;
            site.river.sourceX-=x0;
        }
        site.coastLat = coast.latDeg;
        site.coastLon = coast.lonDeg;
        site.annualTempC = climate.annualTempK-273.15;
        site.annualRainM = climate.annualPrecipM;
        site.gravity = gravitySomiglianaMps2(coast.latDeg);
        site.convergencePerMyr = tectonic.convergencePerMyr;
        site.sandFraction = soil.sandFrac;
        site.biome = biomeName(climate.biome);
        site.soil = soilTextureName(soil.texture);
        const double uplift = std::clamp(tectonic.convergencePerMyr/0.045,0.,1.);
        const double resistance = std::clamp(1-soil.sandFrac+uplift*0.4,0.,1.);
        const double macroRise = climate.elevationM-planet.elevationM(coast.latDeg,coast.lonDeg);
        const double grade = std::clamp(0.025+macroRise/800+0.045*uplift,0.02,0.1);

        // A metric tangent-plane grid. At this scale a locally equal-area grid
        // is more accurate than treating longitude degrees as constant near a pole.
        const double d = pitch/metersPerDegreeLat(0.0);
        const double e = pitch/metersPerDegreeLon(0.0);
        auto grid = makeLatLonGrid(cols,rows,-0.5*rows*d,0.5*rows*d,-0.5*cols*e,0.5*cols*e);
        for(int i=0;i<cols;i++) {
            const double x = x0+(i-cols/2)*pitch;
            const double bay = fbm3D({x/135,3.2,1.9},key,4);
            const double ledge = std::clamp(2*gradientNoise3D({x/42,0.78,0.33},key+1),0.,1.);
            double shore = std::clamp(6+16*bay-(6+7*resistance)*ledge,-17.,14.);
            if(river.outlet>=0) {
                double bank=std::abs(x-river.mouthX)-0.5*river.widthAt(0);
                shore*=smoothstep(-4,20,float(bank));
            }
            result.shoreline[i] = float(shore);
            for(int j=0;j<rows;j++) {
                const double z = (j-rows/2)*pitch;
                const double s = z-shore;
                const double inland = smoothstep(5,65,float(s));
                const double hills = fbm3D({x/69,z/87,0.78},key+2,4);
                const double cliff = ledge*resistance*(3+10*uplift)*smoothstep(0,13,float(s));
                const double curvature = z*z/(2*phys::wgs84::R_mean);
                const double rise = s>0 ? s*grade+inland*(6+11*hills+uplift*9)+cliff :
                    0.070*s-0.00017*s*s+0.21*std::sin(s/5+bay*3)*smoothstep(0,12,float(-s));
                grid.at(i,j)=rise-curvature;
            }
        }
        // Drainage and incision include a 64 m halo beyond each blend region.
        HydrologyResult hydro;
        computeHydrology(grid,hydro);
        const double runoff = std::max(0.,climate.annualPrecipM-0.5*climate.petAnnualM);
        ErosionParams erosion;
        erosion.streamPowerK *= std::clamp(0.25+runoff,0.25,3.0);
        ErosionStats stats;
        fluvialErosionStep(grid,hydro,erosion,1500,stats);
        thermalErosionStep(grid,erosion,50,stats);
        for(size_t k=0;k<grid.size();k++) {
            double flow = riverDischargeM3PerYr(hydro,int(k),runoff);
            if(grid.z[k] > 0) site.peakRunoffM3Yr = std::max(site.peakRunoffM3Yr,flow);
            grid.z[k] -= std::min(0.85,flow/4e4)*smoothstep(0,2,float(grid.z[k]));
        }
        result.relief = std::move(grid.z);
    }

    // Cut after strip blending so that a narrow channel survives the 4 m
    // erosion lattice and a change of sector cannot move a bank or a bend.
    void incise(World& world) const {
        if(river.outlet<0) return;
        const int n=World::HM;
        const double origin=world.planetSector*double(span)+World::HM_MIN;
        for(int j=0;j<n;++j) {
            double z=World::HM_MIN+j+0.5;
            double x0=river.centerX(z),half=0.5*river.widthAt(z);
            double stage=river.slope*std::max(0.,z);
            // A deeper outside bend and a shallower inside bar. The odd
            // correction integrates to zero and vanishes at the source.
            double phase=river.phaseRad+tau*z/(bendPeriod*river.widthM);
            double skew=0.25*std::sin(phase)*smoothstep(0,20,float(std::abs(z-river.sourceZ)));
            double bankLength=std::max(3.,2*river.depthM);
            double inland=smoothstep(8,40,float(z));
            auto row=world.heights.data()+j*n;
            // Beyond this distance the valley's lower bound
            // 0.5*d²/(d+bankLength) already clears the highest terrain.
            constexpr double blend=0.3;
            double high=std::max(0.,*std::max_element(row,row+n)+blend-stage);
            double reach=half+std::max(8.,high+std::sqrt(high*(high+2*bankLength)));
            int begin=std::max(0,int(std::floor(x0-origin-reach)));
            int end=std::min(n,int(std::ceil(x0-origin+reach)));
            for(int i=begin;i<end;++i) {
                double x=origin+i+0.5-x0;
                double d=std::abs(x)-half;
                double profile;
                if(d<=0) {
                    double u=x/half;
                    profile=stage-river.depthM*(1-u*u)*(1+skew*u);
                } else {
                    // Meet the channel side tangent, then steepen gradually
                    // to a 2:1 valley side before meeting the original relief.
                    double grade=2*river.depthM/half*(1+(x<0 ? -skew : skew));
                    profile=stage+d*(grade+(0.5-grade)*d/(d+bankLength));
                }
                double h=row[i];
                // Keep deeper shelf water. Inland, the specified section
                // controls the bed even across small pre-existing gullies.
                double k=std::max(0.,blend-std::abs(h-profile));
                double cut=std::min(h,profile)-k*k/(4*blend);
                double section=inland*(1-smoothstep(0,8,float(d)));
                row[i]=float(std::lerp(cut,profile,section));
            }
        }
    }
};

namespace {
void riverCameras(World& w) {
    const auto& r=w.site.river;
    if(r.fluxM3s(SHORE_X0,SHORE_X0+SHORE_NX*SHORE_CELL)<=0) return;
    struct View { const char* label; float z,margin,lookZ; };
    constexpr View views[]={{"River mouth",24,6,-14},{"Inside bend",20,3,8},
                            {"Estuary shore",15,5,-7},{"River overlook",52,18,5}};
    for(size_t k=0;k<w.presets.size() && k<std::size(views);++k) {
        auto& c=w.presets[k];
        auto v=views[k];
        double mid=r.centerX(v.z);
        double side=mid>=0 ? -1 : 1;
        double edge=mid+side*r.widthAt(v.z)*0.5;
        c.name=v.label;
        c.z=v.z;
        c.x=float(std::clamp(edge+side*v.margin,-112.,112.));
        for(int i=0;i<=24;++i) {
            float x=c.x+float(side*i);
            if(std::abs(x)>120) break;
            float h=w.heightAt(x,c.z);
            if(h>0.18f && w.rockTopAt(x,c.z)<h+0.05f) { c.x=x; break; }
        }
        // A middle sector of a very wide river can be entirely water.
        float height=w.heightAt(c.x,c.z);
        c.eyeHeight=std::max(c.eyeHeight,1.8f-height);
        double focus=r.centerX(v.lookZ);
        double aim=std::clamp(focus-c.x,-28.,28.);
        c.yawDeg=float(std::atan2(aim,double(c.z-v.lookZ))/phys::wgs84::deg);
        c.pitchDeg=float(-std::atan2(height+c.eyeHeight,std::hypot(aim,c.z-v.lookZ))
                         /phys::wgs84::deg);
    }
}
} // namespace

bool World::generatePlanet(uint32_t s, double lat, double lon, int64_t sector,bool river) {
    if(!(lat>=-90 && lat<=90 && lon>=-180 && lon<=180) ||
       sector < -150000 || sector > 150000) return false;
    auto data = std::make_shared<PlanetStream>(s);
    if (!data->locate(lat,lon,river)) return false;
    seed = s;
    latitude = lat;
    longitude = lon;
    isPlanet = true;
    planetStream = std::move(data);
    return loadSector(sector);
}

const phys::PlanetTerrain* World::planet() const {
    return planetStream ? &planetStream->planet : nullptr;
}

bool World::chartFrame(SurfaceFrame& frame) const {
    return surfaceMode() && surfaceFrame(planetSector,frame);
}

bool World::generateSurface(uint32_t s,double lat,double lon,int64_t region){
    const int64_t start=surfaceRegion({lat,lon});
    if(!start || (region && !surfaceRegionValid(region))) return false;
    World next;
    next.seed=s;
    next.latitude=lat;
    next.longitude=lon;
    next.isPlanet=true;
    next.planetStream=std::make_shared<PlanetStream>(s);
    next.planetStream->surface=true;
    if(!next.loadSector(region?region:start)) return false;
    *this=std::move(next);
    return true;
}

bool World::loadSector(int64_t sector) {
    if(!planetStream || !regionKeyValid(sector,planetStream->surface)) return false;
    if(planetStream->surface) return buildSurfaceChart(*this,planetStream->planet,sector);
    auto& stream = *planetStream;
    constexpr int half = HM/(2*span);
    auto& cache = stream.cache;
    std::erase_if(cache,[&](const auto& kv){ return std::abs(kv.first-sector)>half; });
    for(int64_t k=sector-half;k<=sector+half;k++) {
        auto [it,inserted] = cache.try_emplace(k);
        if(inserted) stream.generateStrip(k,it->second);
    }
    // Only immutable strip data is cached. Reconstruct the local window from
    // those strips so local simulation edits do not leak across coordinate charts.
    planetSector = sector;
    site = cache.at(sector).site;
    heights.resize(HM*HM);
    shoreSamples.resize(HM+1);
    for(int i=0;i<=HM;i++) {
        const int block = std::min(HM/span-1,i/span);
        const int64_t k = sector-half+block;
        auto& left = cache.at(k);
        auto& right = cache.at(k+1);
        const int offset = i-block*span;
        const int base = cols/2;
        auto value = [&](const Strip& strip,double u) {
            int n=int(u);
            return mixf(strip.shoreline[n],strip.shoreline[n+1],float(u-n));
        };
        double u = base+offset/double(pitch);
        shoreSamples[i] = offset==span ? value(right,u-span/pitch) :
            mixf(value(left,u),value(right,u-span/pitch),smoothstep(0,span,float(offset)));
        if(i==HM) break;
        const double x = k*double(span)+offset+0.5;
        u+=0.5/pitch;
        double alpha = smoothstep(0,span,offset+0.5f);
        for(int j=0;j<HM;j++) {
            const double z = j+0.5-HM/2;
            double v = rows/2+z/pitch;
            double h = std::lerp(sample(left.relief,u,v),sample(right.relief,u-span/pitch,v),alpha);
            double ripple = phys::gradientNoise3D({x/7,z/5,0.35},stream.key+3);
            heights[j*HM+i] = float(h+ripple*(0.04+0.38*smoothstep(0.5,7,float(h))));
        }
    }
    stream.incise(*this);
    boulders.clear();
    // A float representing height-map sample coordinates in [512,1024)
    // has 14 fractional bits. Round the random offsets before translation
    // so both sectors sample the exact same rock position and foundation.
    auto offsetX=[](float x){ return std::round(x*16384.f)/16384.f; };
    for(int64_t group = sector*8-10; group<sector*8+10; ++group) {
        RNG rng(phys::hash3i(group,0,0,stream.key));
        float x = (group-sector*8)*16 + offsetX(rng.range(2,14));
        float z = shoreZ(x)+rng.range(-8,4);
        if(riverMode() && std::abs(sector*double(span)+x-stream.river.centerX(z))<
                          0.5*stream.river.widthAt(z)+5) continue;
        for(int j=0;j<3;++j) {
            float radius = j==0 ? rng.range(0.6f,2.0f) : rng.range(0.17f,0.55f);
            boulders.push_back({x+offsetX(rng.range(-2,2)),z+rng.range(-2,2),radius,radius*rng.range(0.4f,0.85f),
                                radius*rng.range(0.65f,1.15f),rng.range(0,6),rng.u32()&0xFFFFFFu,j==0 ? 4 : 3});
        }
    }
    finishTerrain();
    if(riverMode()) riverCameras(*this);
    std::fprintf(stderr,"[planet] sector=%lld coast=(%.6f, %.6f) biome=%s soil=%s temp=%.1f C "
                 "rain=%.2f m/y runoff=%.1f m3/y g=%.5f m/s2\n", (long long)sector,site.coastLat,
                 site.coastLon,site.biome.c_str(),site.soil.c_str(),site.annualTempC,
                 site.annualRainM,site.peakRunoffM3Yr,site.gravity);
    if(riverMode()) {
        const auto& r=site.river;
        std::fprintf(stderr,"[river] outlet=%d mouth=(%.6f, %.6f) width=%.2f m depth=%.2f m "
                     "discharge=%.3f m3/s boundary=%.3f m3/s\n",r.outlet,r.mouthLat,r.mouthLon,
                     r.widthM,r.depthM,r.dischargeM3s,r.fluxM3s(SHORE_X0,SHORE_X0+SHORE_NX*SHORE_CELL));
    }
    return true;
}

} // namespace tl
