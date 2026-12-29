#include "sim/cpu_coast_archive.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace {
using Sim = tl::phys::CoastalSim;
using Data = std::vector<std::uint8_t>;
using Bytes = std::span<const std::uint8_t>;
#define REQUIRE(x) do { if(!(x)) { std::fprintf(stderr,"cpu coast line %d failed: %s\n", __LINE__, #x); std::abort(); } } while(false)

void init(Sim& s,int nx,int ny,double left = -8) {
    std::vector<double> elevation(nx*ny);
    std::vector<tl::phys::CoastalMaterial> material(nx*ny);
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i) {
        const int k = j*nx+i;
        auto& m = material[k];
        m.obstacle = (i%17==4 && j%23==5);
        m.rock = m.obstacle || k%37==3;
        m.gravel = k%13<3;
        m.erodible = !m.rock;
        m.d50 = m.gravel ? 0.003 : 0.0002;
        m.manningMul = m.rock ? 1.25 : 0.9;
        m.infiltrationMul = m.rock ? 0 : 0.85;
        elevation[k] = m.obstacle ? 0.85 : -1.2+1.8*j/ny+0.04*std::sin(0.5*i);
    }
    REQUIRE(s.init(nx,ny,left,-3,0.5,9.805,elevation,material,0.12));
    s.params.foamInitFt = 0.0002;
    s.params.foamInitFr = 0.00006;
    s.params.foamInitGb = 0.00012;
    s.params.foamInitAge = 2.5;
    s.setInitialState(0,s.seaLevel,0.2);
    s.waves.enabled = true;
    s.waves.count = 2;
    s.waves.chop = 0.3;
    s.waves.comp[0] = {0.11,0.7,0,1,2.62,0,0};
    s.waves.comp[1] = {0.06,1.1,0.6,0.8,3.28,1.5,0};
    s.superposeIncidentWaves(s.waves,0.0);
    for(size_t k=0;k<s.sediment.size();++k) {
        s.sediment[k] = 0.001*(k%13);
        s.stranded[k] = 0.002*(k%7);
        s.armour[k] = (k%7)*0.125;
        s.compaction[k] = (k%5)*0.2;
    }
}

void advance(Sim& s,int frame) {
    auto& p = s.params;
    p.substeps = 1+frame%3;
    p.rainFlux = frame%4 ? 0.002 : 0;
    p.windSpeed = 11.0;
    p.canonical = (frame/6)%2;
    p.foamPopulation = frame%9!=0;
    p.wadeActive = (frame%5==0);
    p.playerX = -3; p.playerZ = 0; p.playerVX = 1.1; p.playerVZ = 0.3;
    p.footImpulse = p.wadeActive ? 0.4 : 0;
    p.reactions.push_back({-4.2,-1.4,1.5,-2,0.12,1.5e-5,1000});
    const double dt = frame%3==0 ? 0.065 : 0.016;
    s.step(dt,s.grid->simTime+dt);
    REQUIRE(p.reactions.empty());
}

// Compare independently of the archive's wire table. Comparing two encodes
// alone would miss a field omitted in both directions.
void same(const Sim& a,const Sim& b) {
    auto exact = [](const auto& x,const auto& y) {
        return x.size()==y.size() && std::memcmp(x.data(),y.data(),8*x.size())==0;
    };
    REQUIRE(a.nx==b.nx && a.ny==b.ny && a.x0==b.x0 && a.z0==b.z0 && a.cell==b.cell);
    REQUIRE(a.gravity==b.gravity && a.seaLevel==b.seaLevel && a.initialVolume==b.initialVolume);
    REQUIRE(a.stabilityClamps==b.stabilityClamps && a.grid->simTime==b.grid->simTime);
    REQUIRE(exact(a.baseElev,b.baseElev) && exact(a.wetness,b.wetness) && exact(a.sediment,b.sediment));
    REQUIRE(exact(a.stranded,b.stranded) && exact(a.tke,b.tke) && exact(a.compaction,b.compaction));
    REQUIRE(exact(a.armour,b.armour) && exact(a.foamDx,b.foamDx) && exact(a.foamDz,b.foamDz));
    auto& g = *a.grid;
    auto& h = *b.grid;
    REQUIRE(g.gravity==h.gravity && g.manning==h.manning && g.windDrag==h.windDrag);
    REQUIRE(g.rhoAir==h.rhoAir && g.rhoWater==h.rhoWater && g.maxDepthForCfl==h.maxDepthForCfl);
    REQUIRE(g.foamCBrk==h.foamCBrk && g.foamKThick==h.foamKThick && g.foamKRaft==h.foamKRaft);
    REQUIRE(g.foamRaftYield==h.foamRaftYield && g.foamSubFrac==h.foamSubFrac);
    REQUIRE(g.foamAInjSub==h.foamAInjSub && g.foamAInjSurf==h.foamAInjSurf && g.foamKEp==h.foamKEp);
    REQUIRE(g.foamAMin==h.foamAMin && g.foamAMax==h.foamAMax && g.foamSources==h.foamSources);
    REQUIRE(g.foamFTMax==h.foamFTMax && g.foamFRMax==h.foamFRMax);
    REQUIRE(g.foamGBMax==h.foamGBMax && g.foamNSMax==h.foamNSMax);
    REQUIRE(exact(g.bed,h.bed) && exact(g.h,h.h) && exact(g.qx,h.qx) && exact(g.qy,h.qy));
    REQUIRE(exact(g.foam,h.foam) && exact(g.Ft,h.Ft) && exact(g.Fr,h.Fr) && exact(g.Gb,h.Gb));
    REQUIRE(exact(g.Nb,h.Nb) && exact(g.Ns,h.Ns) && exact(g.foamAge,h.foamAge));
    REQUIRE(a.material.size()==b.material.size());
    for(size_t k=0;k<a.material.size();++k) {
        auto& x = a.material[k];
        auto& y = b.material[k];
        REQUIRE(x.manningMul==y.manningMul && x.infiltrationMul==y.infiltrationMul && x.d50==y.d50);
        REQUIRE(x.rock==y.rock && x.erodible==y.erodible && x.gravel==y.gravel && x.obstacle==y.obstacle);
    }
}

void replay(bool warm) {
    Sim a,b;
    init(a,36,22);
    init(b,36,22);
    for(int frame=1;frame<=14;++frame) advance(a,frame);
    // Terrain and materials may have changed independently of the seed.
    a.baseElev[0] += 0.12;
    a.grid->bed[0] += 0.13;
    a.material[2] = {0.77,0.02,0.004,true,false,true,true};
    a.foamDx[1] = -0.0;
    a.gravity = a.grid->gravity = 9.79;
    a.initialVolume += 0.015;
    a.seaLevel += 0.02;
    a.grid->rhoAir = 1.19;
    a.grid->rhoWater = 1025;
    a.grid->foamAMax = 0.0037;
    a.grid->foamSources = false;
    a.grid->maxDepthForCfl = 3.1;
    a.stabilityClamps = (std::uint64_t(1)<<55)+17;
    auto checkpoint = tl::encodeCpuCoast(a);
    REQUIRE(tl::validCpuCoast(checkpoint,a.nx,a.ny));
    if(warm) for(int frame=70;frame<76;++frame) advance(b,frame);
    b.params.reactions.push_back({-3,1,9,2});
    REQUIRE(tl::decodeCpuCoast(b,checkpoint));
    REQUIRE(b.params.reactions.empty());
    same(a,b);
    REQUIRE(tl::encodeCpuCoast(b)==checkpoint);
    for(int frame=15;frame<47;++frame) {
        advance(a,frame);
        advance(b,frame);
        same(a,b);
    }
    REQUIRE(tl::encodeCpuCoast(a)==tl::encodeCpuCoast(b));
    REQUIRE(a.stabilityClamps==(std::uint64_t(1)<<55)+17);
}

int malformed() {
    constexpr int nx=8, ny=6, n=nx*ny;
    Sim a,b;
    REQUIRE(tl::encodeCpuCoast(a).empty());
    init(a,nx,ny);
    advance(a,1);
    auto valid = tl::encodeCpuCoast(a);
    REQUIRE(!tl::decodeCpuCoast(b,valid));
    init(b,nx,ny);
    advance(b,7);
    auto before = tl::encodeCpuCoast(b);
    REQUIRE(!before.empty() && before!=valid);
    int count=0;
    auto reject = [&](Bytes data) {
        REQUIRE(!tl::validCpuCoast(data,nx,ny));
        b.params.reactions.push_back({0,1,2,3});
        REQUIRE(!tl::decodeCpuCoast(b,data));
        REQUIRE(b.params.reactions.size()==1 && b.params.reactions[0].jz==3);
        b.params.reactions.clear();
        REQUIRE(tl::encodeCpuCoast(b)==before);
        ++count;
    };
    for(size_t len=0;len<valid.size();len+=103) reject(Bytes(valid).first(len));
    reject(Bytes(valid).first(valid.size()-1));
    auto broken = valid;
    broken.back() ^= 1;
    reject(broken);
    broken = valid;
    broken.push_back(0);
    reject(broken);
    REQUIRE(!tl::validCpuCoast(valid,ny,nx));
    REQUIRE(!tl::validCpuCoast(valid,-1,ny));
    REQUIRE(!tl::validCpuCoast(valid,std::numeric_limits<int>::max(),std::numeric_limits<int>::max()));
    constexpr int limit = (64*1024*1024-248)/185;
    REQUIRE(tl::cpu_coast_archive::cells(limit,1)==limit);
    REQUIRE(!tl::cpu_coast_archive::cells(limit+1,1));

    // Repack tampered raw records with a correct block checksum. A late
    // failure in the final material must leave even the clock untouched.
    Data raw;
    REQUIRE(tl::unpackState(valid,raw,64*1024*1024) && raw.size()==248+185*n);
    auto corrupt = [&](size_t pos,double v) {
        auto bytes = raw;
        auto u = std::bit_cast<std::uint64_t>(v);
        for(int i=0;i<8;++i) bytes[pos+i] = std::uint8_t(u>>(8*i));
        reject(tl::packState(bytes));
    };
    for(size_t offset:{0u,7u,8u,12u,24u,unsigned(raw.size()-1)}) {
        auto bytes = raw;
        bytes[offset] ^= 0x80;
        reject(tl::packState(bytes));
    }
    for(size_t i=32;i<248;i+=8) corrupt(i,std::numeric_limits<double>::quiet_NaN());
    for(size_t i=0;i<23;++i) corrupt(248+8*((i+1)*n-1),std::numeric_limits<double>::infinity());
    corrupt(32,-1);
    corrupt(32,1e14);
    corrupt(56,0);
    corrupt(248+8*n,1.01);       // wetness
    corrupt(248+8*10*n,-0.01);   // depth
    corrupt(248+8*11*n,1e300);   // discharge
    corrupt(248+8*22*n,0);       // grain diameter
    reject(tl::packState(Bytes(raw).first(raw.size()-1)));
    raw.push_back(0);
    reject(tl::packState(raw));

    b.x0 = b.grid->x0 = -9;
    REQUIRE(!tl::decodeCpuCoast(b,valid));
    b.x0 = b.grid->x0 = -8;
    REQUIRE(tl::encodeCpuCoast(b)==before);
    b.params.reactions.push_back({0,0,1,1});
    REQUIRE(tl::encodeCpuCoast(b).empty());
    b.params.reactions.clear();
    b.grid->h.pop_back();
    REQUIRE(tl::encodeCpuCoast(b).empty() && !tl::decodeCpuCoast(b,valid));
    a.material[0].d50 = -1;
    REQUIRE(tl::encodeCpuCoast(a).empty());
    return count;
}

void benchmark() {
    using Clock = std::chrono::steady_clock;
    using Millis = std::chrono::duration<double,std::milli>;
    Sim s;
    init(s,384,240);
    advance(s,1);
    auto bed = s.grid->bed;
    auto expected = tl::encodeCpuCoast(s);
    std::array<double,7> encode,restore;
    for(size_t i=0;i<encode.size();++i) {
        const auto start = Clock::now();
        auto bytes = tl::encodeCpuCoast(s);
        const auto middle = Clock::now();
        s.grid->bed[0] = 0;
        REQUIRE(tl::decodeCpuCoast(s,bytes));
        const auto end = Clock::now();
        REQUIRE(s.grid->bed==bed && bytes==expected);
        encode[i] = Millis(middle-start).count();
        restore[i] = Millis(end-middle).count();
    }
    std::sort(encode.begin(),encode.end());
    std::sort(restore.begin(),restore.end());
    std::printf("384x240, %zu bytes packed, median encode %.2f ms, restore %.2f ms\n",
                expected.size(),encode[3],restore[3]);
}
} // namespace

int main(int argc,char**) {
    replay(false);
    replay(true);
    int count = malformed();
    std::printf("cpu coast: 64 replay frames exact, %d malformed archives rejected atomically\n",count);
    if(argc>1) benchmark();
}
