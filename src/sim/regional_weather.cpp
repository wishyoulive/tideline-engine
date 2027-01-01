#include "sim/regional_weather.h"
#include "physics/engine/photochemistry.h"
#include <algorithm>
#include <cmath>

namespace tl {
namespace w=phys::w3d;
namespace gas=phys::photo;
namespace {
using Mix=w::TracerBoundary::Mix;
using Model=RegionalWeather::Model;
Mix sample(const Model& m,int c){
    Mix values{m.theta[c],m.qv[c],m.qc[c],m.qi[c],m.qr[c],m.qs[c],m.tke[c],m.cloudDrops[c]};
    if(m.config().traceChemistry){
        values[8]=m.noPpb[c]; values[9]=m.no2Ppb[c]; values[10]=m.o3Ppb[c];
    }
    return values;
}
void add(Mix& dst,const Mix& src,double w){
    for(unsigned q=0;q<dst.size();++q) dst[q]+=w*src[q];
}
void write(Model& m,int c,const Mix& v){
    m.theta[c]=v[0]; m.qv[c]=v[1]; m.qc[c]=v[2]; m.qi[c]=v[3];
    m.qr[c]=v[4]; m.qs[c]=v[5]; m.tke[c]=v[6]; m.cloudDrops[c]=v[7];
    if(m.config().traceChemistry){
        m.noPpb[c]=v[8]; m.no2Ppb[c]=v[9]; m.o3Ppb[c]=v[10];
    }
}
double moisture(const Mix& v){ return v[1]+v[2]+v[3]+v[4]+v[5]; }
double energy(const Mix& v,double exner){
    return w::Cpd*exner*v[0]+w::Lv0*v[1]-w::Lf0*(v[3]+v[5])-v[9]*gas::molesPerKg*gas::heatPerMole;
}
} // namespace

RegionalWeather::RegionalWeather(const Model& fine):coarse([&]{
    auto cfg=fine.config();
    cfg.dx=cfg.dy=dx;
    return cfg;
}()){}

RegionalWeather::Mix RegionalWeather::crossing(bool x,int line,int k,double speed,double weight,
                                               const Mix& outgoing){
    // A 4 km face receives four 1 km fluxes. Positive and negative
    // components are reduced independently so counterflows can mix
    // water and heat even at zero net velocity.
    const int band=line/ratio;
    auto& wind=(x ? alongX : alongZ)[k*inner+band];
    const double amount=std::abs(speed)*weight/ratio;
    (speed>0 ? wind.positive : wind.negative)+=amount;
    add(speed>0 ? wind.toHigh : wind.toLow,outgoing,amount);
    const int up=speed>0 ? edge-1 : edge+inner;
    const int across=edge+band;
    return sample(coarse,x ? coarse.cidx(up,across,k) : coarse.cidx(across,up,k));
}

void RegionalWeather::transport(double dt){
    // Extend each measured band around the outer periodic perimeter.
    // The dry flow rate stays constant along a line at this altitude.
    // Store both axis contributions before modifying a donor.
    std::array<Mix,cells> next{};
    const double step=dt/dx;
    auto& m=coarse;
    for(int k=0;k<side;++k){
        const double exner=w::exnerFunction(m.presRef[k]);
        const double factor=dt*dx*dz*m.rho0Cell[m.cidx(0,0,k)];
        auto sweep=[&](const Lines& rows,bool x){
            Wind mean{};
            for(int i=0;i<inner;++i){
                const auto& wind=rows[k*inner+i];
                mean.positive+=wind.positive/inner;
                mean.negative+=wind.negative/inner;
            }
            for(int a=0;a<side;++a){
                const bool split=a>=edge && a<edge+inner;
                const auto& v=split ? rows[k*inner+a-edge] : mean;
                const double speed=v.positive-v.negative;
                for(int i=0;i<=side;++i){
                    if(x) m.u[m.uidx(i,a,k)]=speed;
                    else m.v[m.vidx(a,i,k)]=speed;
                }
                auto index=[&](int i){ return x ? m.cidx(i,a,k) : m.cidx(a,i,k); };
                if(split){
                    Mix net{};
                    add(net,sample(m,index(edge-1)),v.positive);
                    add(net,sample(m,index(edge+inner)),v.negative);
                    add(net,v.toLow,-1);
                    add(net,v.toHigh,-1);
                    total.intoFineKg+=factor*moisture(net);
                    total.intoFineJ+=factor*energy(net,exner);
                    total.intoFineNitrogenMol+=factor*gas::molesPerKg*(net[8]+net[9]);
                    total.intoFineOxidantMol+=factor*gas::molesPerKg*(net[9]+net[10]);
                }
                for(int i=0;i<side;++i){
                    if(covered(i,a)) continue;
                    const auto c=index(i);
                    auto& dest=next[c];
                    auto value=sample(m,c);
                    if(x) dest=value;
                    add(dest,value,-step*(v.positive+v.negative));
                    if(split && i==edge+inner) add(dest,v.toHigh,step);
                    else if(v.positive) add(dest,sample(m,index((i+side-1)%side)),step*v.positive);
                    if(split && i==edge-1) add(dest,v.toLow,step);
                    else if(v.negative) add(dest,sample(m,index((i+1)%side)),step*v.negative);
                }
            }
        };
        sweep(alongX,true);
        sweep(alongZ,false);
    }
    for(int k=0;k<side;++k) for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        if(covered(i,j)) continue;
        auto c=m.cidx(i,j,k);
        write(m,c,next[c]);
    }
}

void RegionalWeather::advance(Model& fine,double dt,double seaC){
    alongX={}; alongZ={};
    fine.step(dt,this);
    transport(dt);
    auto& m=coarse;
    const auto& cfg=fine.config();
    m.setSolarForcing(cfg.cosSolarZenith,cfg.solarConstant);
    for(size_t col=0;col<m.surfaceT.size();++col)
        if(m.surfaceType[col]) m.surfaceT[col]=std::clamp(seaC+273.15,265.,323.);
    m.computeRadiation();
    for(int c=0;c<cells;++c) m.theta[c]+=dt*m.radHeating[c];
    m.reactTraceGases(dt);
    m.applySurfaceFluxes(dt);
    m.stepMicrophysics(dt);
    m.simTime=fine.simTime;
    for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        if(covered(i,j)) continue;
        const auto col=m.colidx(i,j);
        total.fromSurfaceKg+=m.latHeatCol[col]*dt*dx*dx/w::Lv0;
        total.fromSurfaceJ+=(m.sensHeatCol[col]+m.latHeatCol[col])*dt*dx*dx;
    }
}

RegionalWeather::Budget RegionalWeather::budget() const {
    auto b=total;
    for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        if(covered(i,j)) continue;
        const double rain=coarse.surfacePrecip[coarse.colidx(i,j)];
        b.precipKg+=rain*dx*dx;
        b.airKg+=(coarse.columnWaterKgM2(i,j)-rain)*dx*dx;
        if(coarse.config().traceChemistry) for(int k=0;k<side;++k){
            const int c=coarse.cidx(i,j,k);
            const double mol=dx*dx*dz*coarse.rho0Cell[c]*gas::molesPerKg;
            b.nitrogenMol+=mol*(coarse.noPpb[c]+coarse.no2Ppb[c]);
            b.oxidantMol+=mol*(coarse.no2Ppb[c]+coarse.o3Ppb[c]);
        }
    }
    return b;
}

w::CloudOptics RegionalWeather::cloudOptics() const {
    static constexpr auto exterior=[]{
        std::array<bool,side*side> valid{};
        for(int j=0;j<side;++j) for(int i=0;i<side;++i)
            valid[j*side+i]=!covered(i,j);
        return valid;
    }();
    return coarse.meanCloudOptics(exterior);
}

RegionalWeather::Volume RegionalWeather::optics(const Volume& fine) const {
    Volume out;
    for(int k=0;k<side;++k) for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        double liquid=0,ice=0,rain=0,vertical=0;
        if(covered(i,j)){
            // For coarse radiative transport only, restrict the fine
            // extinction over the actual footprint of each missing column.
            for(int z=0;z<ratio;++z) for(int x=0;x<ratio;++x){
                const int u=(i-edge)*ratio+x, v=(j-edge)*ratio+z;
                const auto layer=fine[coarse.cidx(u,v,k)];
                liquid+=layer.x; ice+=layer.y; rain+=layer.z;
                vertical+=layer.w;
            }
            constexpr double weight=1./(ratio*ratio);
            liquid*=weight; ice*=weight; rain*=weight; vertical*=weight;
        } else {
            auto layer=coarse.cellOptics(i,j,k);
            liquid=layer.liquid/dz; ice=layer.ice/dz; rain=(layer.rain+layer.snow)/dz;
        }
        out[coarse.cidx(i,j,k)]={float(liquid),float(ice),float(rain),float(vertical)};
    }
    return out;
}

template<class S,class V> void RegionalWeather::fields(S& s,V visit){
    auto& b=s.total;
    visit(b.intoFineKg,-1e25,1e25); visit(b.intoFineJ,-1e30,1e30);
    visit(b.fromSurfaceKg,-1e25,1e25); visit(b.fromSurfaceJ,-1e30,1e30);
    auto& m=s.coarse;
    if(m.config().traceChemistry){
        visit(b.intoFineNitrogenMol,-1e25,1e25);
        visit(b.intoFineOxidantMol,-1e25,1e25);
    }
    for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        if(covered(i,j)) continue;
        const int col=m.colidx(i,j);
        visit(m.surfaceT[col],100,1000);
        visit(m.surfacePrecip[col],0,1e10);
        visit(m.surfacePrecipIce[col],0,m.surfacePrecip[col]);
        for(int k=0;k<side;++k){
            const int c=m.cidx(i,j,k);
            const double pi=w::exnerFunction(m.presRef[k]);
            visit(m.theta[c],100./pi,420./pi);
            for(auto* water:{&m.qv,&m.qc,&m.qi,&m.qr,&m.qs}) visit((*water)[c],0,1);
            visit(m.tke[c],0,1e8);
            visit(m.cloudDrops[c],0,1e13);
            if(m.config().traceChemistry){
                visit(m.noPpb[c],0,1e6); visit(m.no2Ppb[c],0,1e6); visit(m.o3Ppb[c],0,1e6);
                visit(m.photoLight[c],0,1e4);
            }
        }
    }
}

void RegionalWeather::save(std::vector<double>& data) const {
    fields(*this,[&](double v,double,double){data.push_back(v);});
}
bool RegionalWeather::restore(std::span<const double> data){
    if(data.size()!=size_t(records())) return false;
    // Restored into a newly allocated candidate by Atmosphere::restore.
    bool good=true;
    size_t n=0;
    fields(*this,[&](double& v,double lo,double hi){
        v=data[n++];
        if(!(v>=lo && v<=hi)) good=false;
    });
    return good;
}
} // namespace tl
