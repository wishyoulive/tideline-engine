#include "world/drainage.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <numeric>

using namespace tl;
using namespace tl::phys;
using Drain=PlanetDrainage;

#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"FAIL drainage.cpp line %d: %s\n",__LINE__,#condition); \
    std::exit(1); } } while(false)

namespace {
bool near(double a,double b,double rel=3e-12) {
    return std::abs(a-b)<=rel*std::max({1.,std::abs(a),std::abs(b)});
}

void audit(const Drain& d) {
    int side=d.side(),n=6*side*side;
    CHECK(int(d.cells().size())==n);
    const auto& cells=d.cells();
    std::vector<double> area(n),inflow(n);
    std::vector<int> order(n),ties(n);
    double coast=0,land=0,ocean=0,stored=0,capacity=0,rain=0,evap=0,ice=0;
    int terminals=0,faceCrossings=0,dateLineCrossings=0;
    // Independently verify the topology with floating point corner positions.
    auto corners=[side](int cell) {
        std::array<Vec3,4> vertices;
        auto edge=[side](int k){ return std::tan((double(k)/side-.5)*90*wgs84::deg); };
        for(int v=0;v<4;++v) {
            vertices[v]=cubeFaceDirection(cell/(side*side),
                edge(cell%side+(v&1)),edge(cell/side%side+(v>>1)));
        }
        return vertices;
    };
    for(int i=0;i<n;++i) {
        const auto& c=cells[i];
        CHECK(d.cellAt(c.center.latDeg,c.center.lonDeg)==i);
        CHECK(c.areaM2>0 && std::isfinite(c.areaM2));
        CHECK(c.dischargeM3s>=0 && std::isfinite(c.dischargeM3s));
        CHECK(c.lakeCapacityM3()>=0);
        CHECK(c.ocean==(c.center.heightM<0));
        if(c.ocean) {
            ocean+=c.areaM2;
            CHECK(c.receiver==-1 && c.outlet==-1 && c.order==0 && c.filledM==0);
            coast+=c.dischargeM3s;
            continue;
        }
        land+=c.areaM2;
        area[i]+=c.areaM2;
        capacity+=c.lakeCapacityM3();
        CHECK(c.filledM>=c.center.heightM);
        CHECK(c.precipitationMyr>=0 && c.evaporationMyr>=0 && c.iceMyr>=0 && c.runoffMyr>=0);
        CHECK(near(c.runoffMyr,std::max(0.,c.precipitationMyr-c.evaporationMyr-c.iceMyr)));
        const double factor=c.areaM2/Drain::yearSeconds;
        rain+=c.precipitationMyr*factor;
        evap+=c.evaporationMyr*factor;
        ice+=c.iceMyr*factor;
        int r=c.receiver;
        if(r<0) {
            CHECK(c.outlet==-1);
            stored+=c.dischargeM3s;
            ++terminals;
            continue;
        }
        CHECK(r<n && r!=i);
        CHECK(c.filledM>=cells[r].filledM && c.lengthM>0 && std::isfinite(c.lengthM));
        CHECK(near(c.slope*c.lengthM,c.filledM-cells[r].filledM));
        CHECK(c.outlet==(cells[r].ocean ? i : cells[r].outlet));
        // Each of the four half-steps via the shared corner has an angular
        // length no greater than pi/(4*side) on this equiangular mesh.
        CHECK(c.lengthM < 180*wgs84::deg*wgs84::R_authalic/side);
        auto a=corners(i),b=corners(r);
        int shared=0;
        for(const auto& x:a) for(const auto& y:b) shared+=length(x-y)<1e-13;
        CHECK(shared==1 || shared==2);
        faceCrossings+=i/(side*side)!=r/(side*side);
        dateLineCrossings+=std::abs(c.center.lonDeg-cells[r].center.lonDeg)>180;
        area[r]+=c.catchmentM2;
        inflow[r]+=c.dischargeM3s;
        if(order[r]<c.order) {
            order[r]=c.order;
            ties[r]=1;
        } else if(order[r]==c.order) ++ties[r];
    }
    CHECK(terminals==(ocean==0 ? 1 : 0));
    if(land>0) CHECK(faceCrossings>0);
    if(ocean==0) CHECK(dateLineCrossings>0);
    for(int i=0;i<n;++i) {
        const auto& c=cells[i];
        CHECK(near(area[i],c.catchmentM2));
        if(!c.ocean) {
            CHECK(c.order==(order[i]==0 ? 1 : order[i]+(ties[i]>=2)));
            // Downstream traversal must terminate, independently of trace().
            int r=i,steps=0;
            while(cells[r].receiver>=0) {
                CHECK(++steps<n);
                r=cells[r].receiver;
            }
            const auto path=d.trace(i);
            CHECK(int(path.size())==steps+1 && path.front()==i && path.back()==r);
            if(ocean>0) CHECK(cells[r].ocean && steps>0 && path[steps-1]==c.outlet);
        }
        const double factor=c.areaM2/Drain::yearSeconds;
        CHECK(near(inflow[i]+c.precipitationMyr*factor,
                   c.dischargeM3s+(c.evaporationMyr+c.iceMyr)*factor));
    }
    const auto& b=d.budget();
    CHECK(near(land+ocean,wgs84SurfaceAreaM2()));
    CHECK(near(land,b.landM2) && near(ocean,b.oceanM2) && near(capacity,b.lakeCapacityM3));
    CHECK(near(rain,b.precipitationM3s) && near(evap,b.evaporationM3s) && near(ice,b.iceM3s));
    CHECK(near(coast,b.coastalM3s) && near(stored,b.retainedM3s));
    CHECK(near(rain,evap+ice+coast+stored));
    CHECK(std::abs(b.residualM3s)<3e-12*std::max(rain,1.));
    area.assign(n,0);
    double outletArea=0,outletFlow=0;
    for(auto& m:d.mouths()) {
        CHECK(m.cell>=0 && m.cell<n && area[m.cell]==0);
        const auto& c=cells[m.cell];
        CHECK(c.outlet==m.cell && cells[c.receiver].ocean && m.order==c.order);
        CHECK(m.catchmentM2==c.catchmentM2 && c.dischargeM3s==m.dischargeM3s);
        CHECK(near(m.runoffMyr*c.catchmentM2/Drain::yearSeconds,m.dischargeM3s));
        outletArea+=m.catchmentM2;
        outletFlow+=m.dischargeM3s;
        area[m.cell]=m.catchmentM2;
    }
    CHECK(near(outletFlow,coast) && near(outletArea,ocean>0 ? land : 0));
    for(double lat:{-90.,-88.,-45.,0.,37.,89.,90.}) {
        CHECK(d.cellAt(lat,-180)==d.cellAt(lat,180));
        CHECK(d.cellAt(lat,540)==d.cellAt(lat,-540));
        CHECK(d.cellAt(lat,22.25)==d.cellAt(lat,-337.75));
    }
    for(double lat:{-90.,90.}) CHECK(d.cellAt(lat,-179)==d.cellAt(lat,13));
    std::printf("    side %d, %d cube-face links, %d date-line links, %.2f m3/s ice, %.2f m3/s storage\n",
                side,faceCrossings,dateLineCrossings,ice,stored);
}

void events(const Drain& d) {
    size_t n=d.cells().size();
    std::vector<double> pulse(n),storage,coast;
    int land=-1,pit=-1,sea=-1;
    auto sum=[](auto& a){return std::accumulate(a.begin(),a.end(),0.);};
    for(size_t i=0;i<n;++i) {
        const auto& c=d.cells()[i];
        if(c.ocean) { sea=int(i); continue; }
        land=int(i);
        if(c.lakeCapacityM3()>0) pit=int(i);
        pulse[i]=c.areaM2*0.025;
    }
    // 25 mm net runoff, first on empty ground, then two more events.
    for(int repeat=1;repeat<=3;++repeat) {
        double initial=sum(storage);
        CHECK(d.route(pulse,storage,coast));
        CHECK(storage.size()==n && coast.size()==d.mouths().size());
        CHECK(near(initial+sum(pulse),sum(coast)+sum(storage)));
        if(d.mouths().empty()) CHECK(sum(coast)==0);
    }
    auto checkReject=[&] {
        const auto keepStorage=storage,keepCoast=coast;
        CHECK(!d.route(pulse,storage,coast));
        CHECK(keepStorage==storage && keepCoast==coast);
    };
    pulse.assign(n,0);
    if(sea>=0) {
        pulse[sea]=1;
        checkReject();
        pulse[sea]=0;
        storage[sea]=1;
        checkReject();
        storage[sea]=0;
    }
    if(land<0) return;
    pulse[land]=std::numeric_limits<double>::quiet_NaN();
    checkReject();
    pulse[land]=-1;
    checkReject();
    pulse[land]=0;
    pulse.pop_back();
    checkReject();
    pulse.push_back(0);
    storage.pop_back();
    checkReject();
    storage.assign(n,0);
    CHECK(!d.route(pulse,storage,storage));
    if(sea<0) {
        int sink=d.trace(land).back();
        storage[sink]=pulse[sink]=std::numeric_limits<double>::max();
        checkReject();
        return;
    }
    CHECK(pit>=0);
    double cap=d.cells()[pit].lakeCapacityM3();
    storage[pit]=2*cap;
    checkReject();
    storage[pit]=0;
    pulse[pit]=cap/2;
    CHECK(d.route(pulse,storage,coast));
    CHECK(storage[pit]==cap/2 && sum(coast)==0);
    CHECK(d.route(pulse,storage,coast));
    CHECK(storage[pit]==cap && sum(coast)==0);
    for(size_t i=0;i<n;++i) storage[i]=d.cells()[i].lakeCapacityM3();
    auto full=storage;
    pulse[pit]=12345;
    CHECK(d.route(pulse,storage,coast));
    CHECK(storage==full && sum(coast)==12345);
    for(size_t k=0;k<coast.size();++k)
        CHECK(coast[k]==(d.mouths()[k].cell==d.cells()[pit].outlet ? 12345 : 0));
}

void queries(const Drain& d,const PlanetTerrain& p,const Drain::Mouth& biggest) {
    constexpr double infinity=std::numeric_limits<double>::infinity();
    CHECK(d.cellAt(91,0)==-1 && d.cellAt(-91,0)==-1 && d.cellAt(0,infinity)==-1);
    CHECK(d.trace(-1).empty() && d.trace(int(d.cells().size())).empty());
    CHECK(d.coast(0,0,-1).cell==-1 && d.coast(91,0).cell==-1);
    CHECK(d.river(0,infinity).cell==-1 && d.river(-91,0).cell==-1);
    CHECK(d.refineMouth(p,-1).cell==-1);
    CHECK(d.coast(0,0,biggest.dischargeM3s+1).cell==-1);
    CHECK(d.river(0,0,biggest.dischargeM3s+1).cell==-1);
    auto& pos=biggest.position;
    auto mouth=d.coast(pos.latDeg,pos.lonDeg);
    CHECK(mouth.cell==biggest.cell && mouth.distanceM<0.1);
    auto river=d.river(pos.latDeg,pos.lonDeg,biggest.dischargeM3s);
    CHECK(river.cell==biggest.cell && river.distanceM<0.1);
    CHECK(river.receiver==d.cells()[biggest.cell].receiver);
    CHECK(d.refineMouth(p,river.receiver).cell==-1);
    auto refined=d.refineMouth(p,biggest.cell);
    CHECK(refined.cell==biggest.cell && refined.dischargeM3s==biggest.dischargeM3s);
    CHECK(!p.isOcean(refined.position.latDeg,refined.position.lonDeg));
    CHECK(p.elevationM(refined.position.latDeg,refined.position.lonDeg)<0.01);
    auto offshore=d.cells()[river.receiver].center;
    auto seaward=geodesicInverse(refined.position.latDeg,refined.position.lonDeg,
                                 offshore.latDeg,offshore.lonDeg);
    auto across=geodesicDirect(refined.position.latDeg,refined.position.lonDeg,seaward.azimuth1Deg,0.1);
    CHECK(p.isOcean(across.latDeg,across.lonDeg));

    // Test an interior point of a flowing reach crossing a cube-face seam.
    auto sphere=[](const GeoPoint& g){
        double b=authalicLatitudeRad(g.latDeg),l=g.lonDeg*wgs84::deg;
        return Vec3(std::cos(b)*std::cos(l),std::cos(b)*std::sin(l),std::sin(b));
    };
    int tested=0;
    for(int i=0;i<int(d.cells().size());++i) {
        const auto& c=d.cells()[i];
        int j=c.receiver,side2=d.side()*d.side();
        if(j<0 || c.dischargeM3s<=0 || d.cells()[j].ocean || i/side2==j/side2) continue;
        auto& end=d.cells()[j].center;
        Vec3 mid=normalized(sphere(c.center)+sphere(end));
        double lo=-90,hi=90;
        for(int k=0;k<55;++k) {
            double lat=(lo+hi)*0.5;
            if(std::sin(authalicLatitudeRad(lat))>mid.z) hi=lat;
            else lo=lat;
        }
        double lon=std::atan2(mid.y,mid.x)/wgs84::deg;
        auto reach=d.river(lo,lon);
        CHECK(reach.cell==i && reach.receiver==j && reach.distanceM<0.1);
        CHECK(near(reach.position.heightM,(c.filledM+d.cells()[j].filledM)/2));
        CHECK(reach.bearingDeg>=0 && reach.bearingDeg<360);
        auto geodesic=geodesicInverse(lo,lon,end.latDeg,end.lonDeg);
        CHECK(std::abs(std::remainder(reach.bearingDeg-geodesic.azimuth1Deg,360.))<0.4);
        auto routed=d.refineMouth(p,i);
        CHECK(routed.cell==c.outlet && routed.dischargeM3s==d.cells()[c.outlet].dischargeM3s);
        ++tested;
    }
    CHECK(tested>0);
    std::printf("    %d flowing seam crossings projected to the correct reach and downstream shore\n",tested);
}

void repeat(const Drain& first,const Drain& second) {
    CHECK(first.cells().size()==second.cells().size());
    for(size_t i=0;i<first.cells().size();++i) {
        const auto& a=first.cells()[i];
        const auto& b=second.cells()[i];
        CHECK(a.receiver==b.receiver && a.outlet==b.outlet && a.order==b.order);
        CHECK(a.dischargeM3s==b.dischargeM3s && a.catchmentM2==b.catchmentM2 && a.filledM==b.filledM);
    }
}
} // namespace

int main() {
    PlanetParams parameters{.seed=splitmix64(1337),.detailSeed=splitmix64(1338)};
    PlanetTerrain p(parameters),copy(parameters);
    auto start=std::chrono::steady_clock::now();
    auto timer=std::clock();
    auto world=planetDrainage(p);
    CHECK(world && world->side()==32 && world->cells().size()==6144);
    double cpu=1e3*(std::clock()-timer)/CLOCKS_PER_SEC;
    double wall=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    timer=std::clock();
    for(int k=0;k<1000;++k) CHECK(planetDrainage(copy)==world);
    double cache=1e3*(std::clock()-timer)/CLOCKS_PER_SEC;
    auto& b=world->budget();
    CHECK(!world->mouths().empty());
    auto biggest=*std::max_element(world->mouths().begin(),world->mouths().end(),
        [](auto& x,auto& y){return x.dischargeM3s<y.dischargeM3s;});
    timer=std::clock();
    auto refined=world->refineMouth(p,biggest.cell);
    double locate=1e6*(std::clock()-timer)/CLOCKS_PER_SEC;
    std::printf("drainage %zu cells, %zu outlets, land %.3f%%, Q %.2f m3/s, residual %.2g m3/s\n"
                "    build %.1f ms CPU, %.1f ms wall, cache %.3f us, shore %.0f us\n"
                "    strongest %d %.2f m3/s (%.6f,%.6f) elevation %.7f m\n",
                world->cells().size(),world->mouths().size(),100*b.landM2/wgs84SurfaceAreaM2(),
                b.coastalM3s,b.residualM3s,cpu,wall,cache,locate,biggest.cell,biggest.dischargeM3s,
                refined.position.latDeg,refined.position.lonDeg,
                p.elevationM(refined.position.latDeg,refined.position.lonDeg));
    CHECK(!planetDrainage(p,3) && !planetDrainage(p,129));
    audit(*world);
    events(*world);
    queries(*world,p,biggest);
    auto small=planetDrainage(copy,9);
    CHECK(small && small!=world && planetDrainage(p)==world);
    parameters.quantileSeaLevel=false;
    parameters.seaLevelOffsetM=-20000;
    parameters.lapseRateKPerM=0;
    PlanetTerrain closed(parameters);
    auto land=planetDrainage(closed,9);
    CHECK(land && land->mouths().empty() && land->budget().oceanM2==0);
    CHECK(land->budget().retainedM3s>0 && land->coast(0,0).cell==-1);
    CHECK(land->refineMouth(closed,0).cell==-1 && world->refineMouth(closed,biggest.cell).cell==-1);
    audit(*land);
    events(*land);

    parameters.seaLevelOffsetM=20000;
    PlanetTerrain flooded(parameters);
    auto ocean=planetDrainage(flooded,8);
    CHECK(ocean && ocean->budget().landM2==0 && ocean->mouths().empty());
    CHECK(ocean->river(0,0).cell==-1);
    audit(*ocean);
    events(*ocean);
    parameters=p.params();
    parameters.precipitationScale=0;
    PlanetTerrain dry(parameters);
    auto desert=planetDrainage(dry,9);
    CHECK(desert && desert!=small && desert->budget().precipitationM3s==0);
    CHECK(desert->budget().coastalM3s==0 && desert->river(0,0).cell==-1);
    CHECK(desert->mouths().size()==small->mouths().size());
    audit(*desert);
    auto again=planetDrainage(p,9);
    CHECK(again && again!=small);
    repeat(*small,*again);
    std::puts("PASS global drainage, geodetic queries, catchments, closed basins, conservative event routing");
}
