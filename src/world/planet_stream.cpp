// Deterministic moving coastal charts on a seeded ellipsoid. Terrain tiles are
// defined in global metres along the coast, independent of the current origin.
#include "world/world.h"
#include "physics/engine/planet.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

namespace tl {
namespace {
using namespace phys;
constexpr int span = World::sectorWidth;
constexpr int pitch = 4;
constexpr int cols = 3*span/pitch+1, rows = World::HM/pitch+3;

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
} // namespace

struct PlanetStream {
    phys::PlanetTerrain planet;
    phys::GeoPoint anchor;
    double inlandBearing = 0;
    uint64_t key = 0;
    std::map<int64_t,Strip> cache;

    explicit PlanetStream(uint32_t s)
        : planet(phys::PlanetParams{.seed=phys::splitmix64(s),.detailSeed=phys::splitmix64(s+1ull)}) {}

    bool locate(double lat, double lon) {
        if(!findCoast(planet,lat,lon,anchor)) return false;
        auto h = [&](double az) {
            auto p = phys::geodesicDirect(anchor.latDeg,anchor.lonDeg,az,500);
            return planet.elevationM(p.latDeg,p.lonDeg);
        };
        inlandBearing = std::atan2(h(90)-h(270),h(0)-h(180))/phys::wgs84::deg;
        key = phys::hash3i(std::llround(anchor.latDeg*1e6),std::llround(anchor.lonDeg*1e6),0,
                           planet.params().detailSeed);
        return true;
    }

    void generateStrip(int64_t index, Strip& result) const {
        using namespace phys;
        const double x0 = index*double(span);
        const auto coast = geodesicDirect(anchor.latDeg,anchor.lonDeg,inlandBearing+90,x0);
        const auto land = geodesicDirect(coast.latDeg,coast.lonDeg,inlandBearing,800);
        const auto dir = geodeticToUnit(land.latDeg,land.lonDeg);
        const auto tectonic = planet.tectonicState(dir);
        const auto climate = planet.climateSummary(dir);
        const auto soil = planet.soilAt(dir);
        auto& site = result.site;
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
            const double shore = std::clamp(6+16*bay-(6+7*resistance)*ledge,-17.,14.);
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
};

bool World::generatePlanet(uint32_t s, double lat, double lon, int64_t sector) {
    if(!(lat>=-90 && lat<=90 && lon>=-180 && lon<=180) ||
       sector < -150000 || sector > 150000) return false;
    auto data = std::make_shared<PlanetStream>(s);
    if (!data->locate(lat,lon)) return false;
    seed = s;
    latitude = lat;
    longitude = lon;
    isPlanet = true;
    planetStream = std::move(data);
    return loadSector(sector);
}

bool World::loadSector(int64_t sector) {
    if(!planetStream || sector < -150000 || sector > 150000) return false;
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
        shoreSamples[i] = mixf(value(left,u),value(right,u-span/pitch),smoothstep(0,span,float(offset)));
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
    boulders.clear();
    for(int64_t group = sector*8-10; group<sector*8+10; ++group) {
        RNG rng(phys::hash3i(group,0,0,stream.key));
        float x = (group-sector*8)*16 + rng.range(2,14);
        float z = shoreZ(x)+rng.range(-8,4);
        for(int j=0;j<3;++j) {
            float radius = j==0 ? rng.range(0.6f,2.0f) : rng.range(0.17f,0.55f);
            boulders.push_back({x+rng.range(-2,2),z+rng.range(-2,2),radius,radius*rng.range(0.4f,0.85f),
                                radius*rng.range(0.65f,1.15f),rng.range(0,6),rng.u32()&0xFFFFFFu,j==0 ? 4 : 3});
        }
    }
    finishTerrain();
    std::fprintf(stderr,"[planet] sector=%lld coast=(%.6f, %.6f) biome=%s soil=%s temp=%.1f C "
                 "rain=%.2f m/y runoff=%.1f m3/y g=%.5f m/s2\n", (long long)sector,site.coastLat,
                 site.coastLon,site.biome.c_str(),site.soil.c_str(),site.annualTempC,
                 site.annualRainM,site.peakRunoffM3Yr,site.gravity);
    return true;
}

} // namespace tl
