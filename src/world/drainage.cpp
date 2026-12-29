#include "world/drainage.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <mutex>
#include <queue>
#include <utility>

namespace tl {
namespace {
using namespace phys;
using Cell=PlanetDrainage::Cell;
using Mouth=PlanetDrainage::Mouth;
constexpr double halfPi=90*wgs84::deg;
constexpr double radius=wgs84::R_authalic;
constexpr double year=PlanetDrainage::yearSeconds;

bool coordinates(double lat,double lon) {
    return lat>=-90 && lat<=90 && std::isfinite(lon);
}

// PlanetTerrain uses geodetic coordinates. The mesh itself lives on the
// equal-area sphere, where a rectangular cube-face patch has exact area.
Vec3 unit(double lat,double lon) {
    if(std::abs(lat)==90) return {0,0,lat>0 ? 1. : -1.};
    double b=authalicLatitudeRad(lat);
    lon=std::remainder(lon,360.);
    double l=(lon==180 ? -180 : lon)*wgs84::deg;
    return {std::cos(b)*std::cos(l),std::cos(b)*std::sin(l),std::sin(b)};
}

GeoPoint geo(const Vec3& v) {
    // Invert Snyder's authalic q by Newton iteration on sin(latitude).
    const double e=std::sqrt(wgs84::e2);
    auto q=[&](double s) {
        return (1-wgs84::e2)*(s/(1-wgs84::e2*s*s)+std::atanh(e*s)/e);
    };
    const double target=q(1)*v.z;
    double s=v.z;
    for(int k=0;k<3;++k) {
        double w=1-wgs84::e2*s*s;
        s+=(target-q(s))*w*w/(2*(1-wgs84::e2));
    }
    return {std::asin(std::clamp(s,-1.,1.))/wgs84::deg,std::atan2(v.y,v.x)/wgs84::deg,0};
}

double distance(const Vec3& a,const Vec3& b) {
    return radius*std::atan2(length(cross(a,b)),dot(a,b));
}

double solidAngle(double x,double y) {
    return std::atan2(x*y,std::sqrt(1+x*x+y*y));
}

// Exact integer addresses for the shared vertices of cubeFaceDirection().
// A cube corner belongs to three faces and has just three incident cells.
int vertex(int face,int i,int j,int n) {
    const int s=2*i-n,t=2*j-n,base=2*n+1;
    auto key=[&](int x,int y,int z){ return ((x+n)*base+(y+n))*base+(z+n); };
    switch(face) {
        case 0:return key(n,t,-s);
        case 1:return key(-n,t,s);
        case 2:return key(s,n,-t);
        case 3:return key(s,-n,t);
        case 4:return key(s,t,n);
        default:return key(-s,t,-n);
    }
}

struct Neighbors {
    std::array<int,8> ids{};
    int count=0;
    void add(int i) {
        for(int k=0;k<count;++k) if(ids[k]==i) return;
        ids[count++]=i;
    }
};

std::vector<Neighbors> adjacency(int n) {
    std::vector<Neighbors> links(6*n*n);
    std::vector<std::pair<int,int>> incident;
    incident.reserve(4*links.size());
    for(int f=0;f<6;++f) for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
        int id=(f*n+j)*n+i;
        for(int k=0;k<4;++k)
            incident.emplace_back(vertex(f,i+(k&1),j+(k>>1),n),id);
    }
    std::sort(incident.begin(),incident.end());
    for(auto begin=incident.begin();begin!=incident.end();) {
        auto end=begin+1;
        while(end!=incident.end() && end->first==begin->first) ++end;
        for(auto a=begin;a!=end;++a) for(auto b=begin;b!=end;++b)
            if(a!=b) links[a->second].add(b->second);
        begin=end;
    }
    return links;
}

// Long-run partition for a land cell. Enforce both energy and water limits.
double actualET(double precipitation,double pet) {
    if(!(precipitation>0 && pet>0)) return 0;
    const double ratio=pet/precipitation;
    if(!std::isfinite(ratio)) return precipitation;
    const double fraction=std::sqrt(ratio*std::tanh(1/ratio)*(-std::expm1(-ratio)));
    return std::min({precipitation*fraction,precipitation,pet});
}

Mouth sample(int i,const Cell& c,GeoPoint location,double dist=0) {
    return {i,c.order,location,dist,c.catchmentM2,c.dischargeM3s,
            c.catchmentM2>0 ? c.dischargeM3s*year/c.catchmentM2 : 0};
}

} // namespace

std::shared_ptr<const PlanetDrainage> planetDrainage(const phys::PlanetTerrain& planet,int side) {
    if(side<4 || side>128) return {};
    // Exact comparison includes all terrain and climate parameters. A
    // second World constructed for a revisit can reuse the same graph.
    struct Entry {
        std::vector<std::uint8_t> source;
        int side=0;
        std::once_flag once;
        std::shared_ptr<const PlanetDrainage> graph;
    };
    static std::array<std::shared_ptr<Entry>,2> recent;
    static std::mutex mutex;
    auto source=planet.serialize();
    std::shared_ptr<Entry> entry;
    {
        std::lock_guard lock(mutex);
        for(auto& e:recent) if(e && e->side==side && e->source==source) {
            entry=e;
            break;
        }
        if(!entry) {
            entry=std::make_shared<Entry>();
            entry->source=std::move(source);
            entry->side=side;
        }
        if(entry!=recent[0]) {
            recent[1]=std::move(recent[0]);
            recent[0]=entry;
        }
    }
    // A high-resolution build need not stall queries for a different key.
    std::call_once(entry->once,[&]{
        auto graph=std::shared_ptr<PlanetDrainage>(new PlanetDrainage);
        graph->source_=entry->source;
        if(graph->build(planet,side)) entry->graph=std::move(graph);
    });
    return entry->graph;
}

bool PlanetDrainage::build(const phys::PlanetTerrain& planet,int n) {
    side_=n;
    const int size=6*n*n;
    cells_.resize(size);
    directions_.resize(size);
    mouthIndex_.assign(size,-1);
    std::vector<double> edge(n+1),mid(n);
    for(int i=0;i<=n;++i) edge[i]=std::tan((double(i)/n-0.5)*halfPi);
    for(int i=0;i<n;++i) mid[i]=std::tan(((i+0.5)/n-0.5)*halfPi);
    std::vector<unsigned char> seen(size,0);
    using Entry=std::pair<double,int>;
    std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> frontier;
    int lowest=0;
    for(int f=0;f<6;++f) for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
        const int id=(f*n+j)*n+i;
        auto& c=cells_[id];
        directions_[id]=phys::cubeFaceDirection(f,mid[i],mid[j]);
        c.center=geo(directions_[id]);
        c.areaM2=radius*radius*(solidAngle(edge[i+1],edge[j+1])-solidAngle(edge[i],edge[j+1])
                                -solidAngle(edge[i+1],edge[j])+solidAngle(edge[i],edge[j]));
        const double z=planet.elevationM(c.center.latDeg,c.center.lonDeg);
        if(!std::isfinite(z)) return false;
        c.center.heightM=z;
        c.ocean=z<0;
        if(c.ocean) {
            budget_.oceanM2+=c.areaM2;
            seen[id]=1;
            frontier.emplace(0.,id);
        } else {
            budget_.landM2+=c.areaM2;
            c.filledM=z;
            c.catchmentM2=c.areaM2;
            if(z<cells_[lowest].center.heightM) lowest=id;
        }
    }
    if(frontier.empty()) {
        // No outlet on a closed land planet. Its lowest basin stores
        // incoming water, including overflow from smaller depressions.
        seen[lowest]=1;
        frontier.emplace(cells_[lowest].filledM,lowest);
    }

    const auto links=adjacency(n);
    // Multi-source priority flood. The first parent is already downstream
    // in the flood order and can drain a level spill surface without adding
    // an artificial height gradient to a lake.
    while(!frontier.empty()) {
        auto [level,id]=frontier.top();
        frontier.pop();
        auto& c=cells_[id];
        const auto& neighbors=links[id];
        if(!c.ocean) upstream_.push_back(id);
        for(int k=0;k<neighbors.count;++k) {
            int j=neighbors.ids[k];
            auto& neighbor=cells_[j];
            if(!seen[j]) {
                seen[j]=1;
                neighbor.filledM=std::max(neighbor.center.heightM,level);
                neighbor.receiver=id;
                frontier.emplace(neighbor.filledM,j);
            }
            if(c.ocean || neighbor.filledM>=level) continue;
            // Only lower, already settled neighbors are candidates.
            double slope=(level-neighbor.filledM)/distance(directions_[id],directions_[j]);
            if(slope>c.slope || (slope==c.slope && j<c.receiver)) {
                c.receiver=j;
                c.slope=slope;
            }
        }
        if(c.ocean || c.receiver<0) continue;
        const auto& downstream=cells_[c.receiver];
        c.lengthM=distance(directions_[id],directions_[c.receiver]);
        c.outlet=downstream.ocean ? id : downstream.outlet;
    }
    std::reverse(upstream_.begin(),upstream_.end());

    // Each cell contributes its own climate yield once. Keep long-double
    // audit totals independent of the double-precision river accumulation.
    std::vector<int> maxOrder(size),ties(size);
    long double rain=0,loss=0,ice=0,retained=0,coast=0;
    for(int i:upstream_) {
        auto& c=cells_[i];
        auto u=phys::geodeticToUnit(c.center.latDeg,c.center.lonDeg);
        auto weather=planet.climateSummary(u);
        double p=weather.annualPrecipM;
        if(!(p>=0 && std::isfinite(p+weather.petAnnualM))) return false;
        const bool frozen=*std::max_element(weather.monthlyTempC,weather.monthlyTempC+12)<=0;
        const double lake=c.lakeCapacityM3();
        budget_.lakeCapacityM3+=lake;
        const double scale=c.areaM2/year;
        double et=actualET(p,weather.petAnnualM);
        if(lake>0 && !frozen) {
            // A full lake can also evaporate some upstream inflow.
            const double demand=planet.openWaterEvaporationMPerYr(u);
            et=std::min(demand,p+c.dischargeM3s/scale);
        }
        c.precipitationMyr=p;
        c.evaporationMyr=et;
        c.iceMyr=frozen ? p-et : 0;
        c.runoffMyr=frozen ? 0 : std::max(0.,p-et);
        rain+=p*scale;
        loss+=et*scale;
        if(frozen) ice+=c.iceMyr*scale;
        else c.dischargeM3s=std::max(0.,c.dischargeM3s+(p-et)*scale);
        c.order=maxOrder[i]>0 ? maxOrder[i]+(ties[i]>=2) : 1;
        if(c.receiver<0) {
            retained+=c.dischargeM3s;
            continue;
        }
        const int r=c.receiver;
        auto& downstream=cells_[r];
        downstream.dischargeM3s+=c.dischargeM3s;
        downstream.catchmentM2+=c.catchmentM2;
        if(downstream.ocean) {
            coast+=c.dischargeM3s;
            const double t=c.center.heightM/(c.center.heightM-downstream.center.heightM);
            auto end=phys::normalized((1-t)*directions_[i]+t*directions_[r]);
            mouthIndex_[i]=int(mouths_.size());
            mouths_.push_back(sample(i,c,geo(end)));
            ends_.push_back(end);
        } else if(c.order>maxOrder[r]) {
            maxOrder[r]=c.order;
            ties[r]=1;
        } else if(c.order==maxOrder[r]) ++ties[r];
    }
    budget_.precipitationM3s=double(rain);
    budget_.evaporationM3s=double(loss);
    budget_.iceM3s=double(ice);
    budget_.retainedM3s=double(retained);
    budget_.coastalM3s=double(coast);
    budget_.residualM3s=double(rain-loss-ice-retained-coast);
    return std::isfinite(budget_.residualM3s);
}

int PlanetDrainage::cellAt(double lat,double lon) const noexcept {
    if(!coordinates(lat,lon) || side_<=0) return -1;
    const Vec3 v=unit(lat,lon);
    const double x=std::abs(v.x),y=std::abs(v.y),z=std::abs(v.z);
    // Invert cubeFaceDirection on the dominant face. Fixed tie order gives
    // the same address for equivalent coordinates on a shared edge.
    int face;
    double s,t;
    if(x>=y && x>=z) {
        face=v.x>0 ? 0 : 1;
        s=(face==0 ? -v.z : v.z)/x;
        t=v.y/x;
    } else if(y>=z) {
        face=v.y>0 ? 2 : 3;
        s=v.x/y;
        t=(face==2 ? -v.z : v.z)/y;
    } else {
        face=v.z>0 ? 4 : 5;
        s=(face==4 ? v.x : -v.x)/z;
        t=v.y/z;
    }
    auto index=[this](double q){
        return std::clamp(int((std::atan(q)/halfPi+0.5)*side_),0,side_-1);
    };
    return (face*side_+index(t))*side_+index(s);
}

std::vector<int> PlanetDrainage::trace(int i) const {
    std::vector<int> path;
    if(i<0 || i>=int(cells_.size())) return path;
    for(;i>=0;i=cells_[i].receiver) path.push_back(i);
    return path;
}

PlanetDrainage::Mouth PlanetDrainage::coast(double lat,double lon,double minFlow) const {
    if(!coordinates(lat,lon) || !(minFlow>=0 && std::isfinite(minFlow))) return {};
    Vec3 q=unit(lat,lon);
    int nearest=-1;
    double score=-2;
    for(int k=0;k<int(mouths_.size());++k) {
        const auto& m=mouths_[k];
        if(m.dischargeM3s<minFlow) continue;
        double d=dot(q,ends_[k]);
        if(nearest<0 || d>score || (d==score && m.cell<mouths_[nearest].cell)) {
            score=d;
            nearest=k;
        }
    }
    if(nearest<0) return {};
    auto m=mouths_[nearest];
    m.distanceM=distance(q,ends_[nearest]);
    return m;
}

PlanetDrainage::River PlanetDrainage::river(double lat,double lon,double minFlow) const {
    if(!coordinates(lat,lon) || !(minFlow>=0 && std::isfinite(minFlow))) return {};
    const Vec3 q=unit(lat,lon);
    int nearest=-1;
    double score=-2;
    Vec3 point,normal;
    // Orthogonal projection onto each channel's minor arc. Without both
    // half-space checks the opposite side of the globe could also match.
    for(int i:upstream_) {
        const Cell& c=cells_[i];
        if(c.receiver<0 || c.dischargeM3s<=0 || c.dischargeM3s<minFlow) continue;
        const Vec3& a=directions_[i];
        const Vec3& b=mouthIndex_[i]>=0 ? ends_[mouthIndex_[i]] : directions_[c.receiver];
        Vec3 n=normalized(cross(a,directions_[c.receiver]));
        Vec3 tangent=cross(n,a);
        Vec3 p;
        if(dot(q,tangent)>0 && dot(q,cross(n,b))<0) {
            p=normalized(dot(q,a)*a+dot(q,tangent)*tangent);
        } else {
            p=dot(q,a)>dot(q,b) ? a : b;
        }
        double d=dot(q,p);
        if(d>score || (d==score && i<nearest)) {
            nearest=i;
            score=d;
            point=p;
            normal=n;
        }
    }
    if(nearest<0) return {};
    const auto& c=cells_[nearest];
    const Vec3& a=directions_[nearest];
    const Vec3& b=mouthIndex_[nearest]>=0 ? ends_[mouthIndex_[nearest]] : directions_[c.receiver];
    const double lengthM=distance(a,b);
    double fraction=lengthM>0 ? std::min(1.,distance(a,point)/lengthM) : 0;
    GeoPoint location=geo(point);
    location.heightM=std::lerp(c.filledM,cells_[c.receiver].filledM,fraction);
    River r;
    static_cast<Mouth&>(r)=sample(nearest,c,location,distance(q,point));
    r.receiver=c.receiver;
    r.slope=lengthM>0 ? (c.filledM-cells_[c.receiver].filledM)/lengthM : 0;
    const double az=location.lonDeg*wgs84::deg;
    Vec3 east{-std::sin(az),std::cos(az),0}, north=cross(point,east), tangent=cross(normal,point);
    r.bearingDeg=std::atan2(dot(tangent,east),dot(tangent,north))/wgs84::deg;
    if(r.bearingDeg<0) r.bearingDeg+=360;
    if(r.bearingDeg>=360) r.bearingDeg=0;
    return r;
}

PlanetDrainage::Mouth PlanetDrainage::refineMouth(const phys::PlanetTerrain& planet,int i) const {
    if(i<0 || i>=int(cells_.size())) return {};
    const int end=cells_[i].outlet;
    if(end<0 || planet.serialize()!=source_) return {};
    const Vec3 first=directions_[end], last=directions_[cells_[end].receiver];
    Vec3 a=first,b=last;
    auto ocean=[&](const Vec3& v){
        GeoPoint p=geo(v);
        return planet.isOcean(p.latDeg,p.lonDeg);
    };
    // Prefer the first resolved coast along the reach when offshore islands
    // are present. Bisection retains a land/sea bracket even on rocky shores.
    for(int k=1;k<16;++k) {
        Vec3 v=normalized((16-k)*first+k*last);
        if(ocean(v)) { b=v; break; }
        a=v;
    }
    for(int k=0;k<40 && distance(a,b)>0.01;++k) {
        Vec3 mid=normalized(a+b);
        if(ocean(mid)) b=mid;
        else a=mid;
    }
    Mouth m=mouths_[mouthIndex_[end]];
    m.position=geo(a);
    return m;
}

bool PlanetDrainage::route(std::span<const double> runoffM3,std::vector<double>& storageM3,
                           std::vector<double>& coastM3) const {
    const size_t n=cells_.size();
    if(&storageM3==&coastM3 || runoffM3.size()!=n ||
        (!storageM3.empty() && storageM3.size()!=n)) return false;
    std::vector<double> stored(n),water(runoffM3.begin(),runoffM3.end()),out(mouths_.size());
    for(size_t i=0;i<n;++i) {
        const auto& c=cells_[i];
        double s=storageM3.empty() ? 0 : storageM3[i];
        if(!std::isfinite(s) || s<0 || !std::isfinite(water[i]) || water[i]<0 ||
            (c.ocean && (s>0 || water[i]>0)) || (c.receiver>=0 && s>c.lakeCapacityM3())) return false;
        stored[i]=s;
    }
    for(int i:upstream_) {
        const auto& c=cells_[i];
        if(!std::isfinite(water[i])) return false;
        if(c.receiver<0) {
            stored[i]+=water[i];
            if(!std::isfinite(stored[i])) return false;
            continue;
        }
        const double cap=c.lakeCapacityM3();
        double trapped=std::min(water[i],cap-stored[i]);
        stored[i]=std::min(cap,stored[i]+trapped);
        double overflow=water[i]-trapped;
        if(mouthIndex_[i]>=0) out[mouthIndex_[i]]=overflow;
        else water[c.receiver]+=overflow;
    }
    storageM3.swap(stored);
    coastM3.swap(out);
    return true;
}

} // namespace tl
