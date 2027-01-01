#include "sim/checkpoint.h"
#include "sim/region_storage.h"
#include "sim/state_block.h"
#include "world/surface_region.h"
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>

namespace {
using namespace tl;
using Bytes=std::vector<char>;
constexpr int stops=601;
int64_t id(int i){
    return surfaceRegionTag+(i%6)*surfaceFaceSize+i*137;
}
Checkpoint start(){
    Checkpoint s;
    s.planet=true;
    s.sector=id(0);
    s.work.timber=7.5;
    s.work.sand=0.375;
    s.work.edge=0.75;
    s.work.exposure=0.1;
    return s;
}
void visit(Checkpoint& s,int i){
    assert(s.prepareRegion(id(i)));
    s.enterRegion(id(i));
    assert(s.sector==id(i) && !s.sectors.contains(s.sector));
    assert(s.sectors.size()<=Checkpoint::residentLimit);
    assert(s.work.timber==7.5 && s.work.sand==0.375 && s.work.edge==0.75 && s.work.exposure==0.1);
}
void populate(Checkpoint& s,int i){
    assert(s.work.elevation.empty() && s.footprints.empty());
    s.work.elevation[17]=2300.f+i;
    s.contactTicks=900000+i;
    s.work.planted.push_back({1,2,3,uint32_t(i)});
    // Several records span multiple pages with a short final page.
    int n=i%37==0 ? 18100 : 137;
    for(int k=0;k<n;k++) s.footprints.emplace(k,uint32_t(i*32768+k));
}
void verify(const Checkpoint& s,int i){
    assert(s.sector==id(i) && s.work.elevation.at(17)==2300.f+i);
    assert(s.contactTicks==900000u+i && s.work.planted.size()==1 && s.work.planted[0].seed==uint32_t(i));
    assert(s.footprints.size()==(i%37==0?18100:137));
    for(auto [k,v]:s.footprints) assert(v==uint32_t(i*32768+k));
}

Bytes read(const char* path){
    std::ifstream f(path,std::ios::binary);
    assert(f);
    return {std::istreambuf_iterator<char>(f),{}};
}
void compare(const char* a,const char* b){
    std::ifstream x(a,std::ios::binary),y(b,std::ios::binary);
    assert(x && y);
    std::array<char,16384> first,second;
    do{
        x.read(first.data(),first.size());
        y.read(second.data(),second.size());
        assert(x.gcount()==y.gcount() && !std::memcmp(first.data(),second.data(),size_t(x.gcount())));
    }while(x && y);
    assert(x.eof() && y.eof());
}
template<class T> void set(Bytes& b,size_t offset,T value){
    assert(offset+sizeof(value)<=b.size());
    std::memcpy(b.data()+offset,&value,sizeof(value));
}
void write(const char* path,Bytes bytes,bool repair=true){
    if(repair){
        uint32_t hash=2166136261u;
        for(size_t i=0;i<bytes.size()-4;++i) hash=(hash^uint8_t(bytes[i]))*16777619u;
        set(bytes,bytes.size()-4,hash);
    }
    std::ofstream f(path,std::ios::binary);
    assert(f.write(bytes.data(),bytes.size()));
}

void route(){
    auto s=start();
    for(int i=0;i<stops;++i){
        visit(s,i);
        populate(s,i);
        assert(s.inactiveCount()==size_t(i));
    }
    assert(s.save("route.sav"));
    Checkpoint resumed;
    assert(resumed.load("route.sav"));
    assert(resumed.save("resumed.sav"));
    compare("route.sav","resumed.sav");
    assert(std::remove("route.sav")==0); // no dependency on the input file
    assert(resumed.sectors.size()==Checkpoint::residentLimit);
    assert(!resumed.prepareRegion(-1) && resumed.sector==id(stops-1));
    for(int i=stops-1;i>=0;--i){
        visit(resumed,i);
        verify(resumed,i);
        assert(resumed.inactiveCount()==stops-1);
    }
    visit(resumed,stops-1);
    assert(resumed.save("cycled.sav"));
    compare("resumed.sav","cycled.sav");

    auto fork=resumed;
    visit(fork,37);
    verify(fork,37);
    fork.work.elevation[17]=10001;
    for(int i=80;i<150;++i) visit(fork,i);
    visit(resumed,37);
    verify(resumed,37);
    resumed={}; // dropping the old route must not remove the fork's pages
    visit(fork,37);
    assert(fork.work.elevation.at(17)==10001);
    visit(fork,74);
    verify(fork,74);

    // A bad victim cannot displace the active region or erase state.
    for(auto& [key,entry]:fork.sectors) entry.work.edge=-1;
    assert(!fork.prepareRegion(id(stops+1)));
    assert(fork.inactiveCount()==stops-1);
    verify(fork,74);
    assert(!fork.save("cycled.sav"));
    compare("resumed.sav","cycled.sav");
}

void corruption(){
    auto s=start();
    assert(s.save("empty.sav"));
    auto empty=read("empty.sav");
    assert(empty[4]==17);
    for(int i=1;i<=6;i++) s.sectors[id(i)]={};
    assert(s.save("many.sav"));
    auto bytes=read("many.sav");
    assert(bytes[4]==18);
    size_t count=empty.size()-8,first=count+8,step=(bytes.size()-first-4)/6;
    auto live=start();
    populate(live,0);
    auto reject=[&](Bytes altered,bool repair=true){
        write("bad.sav",std::move(altered),repair);
        assert(!live.load("bad.sav"));
        verify(live,0);
    };
    auto b=bytes;
    b.back()^=1;
    reject(b,false);
    b=bytes; b.resize(b.size()-13);
    reject(b);
    b=bytes; set(b,count,UINT64_MAX);
    reject(b);
    b=bytes; set(b,first+4*step,s.sector);
    reject(b);
    b=bytes; std::memcpy(b.data()+first+4*step,b.data()+first,8);
    reject(b);
    b=bytes; set(b,first+5*step+8,-1.0); // invalid timber in a cold record
    reject(b);

    // Reconstruct the v17 header with a 32-bit count. Region records
    // retain their previous layout even when they spill during loading.
    b=bytes;
    set(b,4,uint32_t(17));
    b.erase(b.begin()+count+4,b.begin()+count+8);
    write("legacy.sav",std::move(b));
    assert(live.load("legacy.sav") && live.inactiveCount()==6);
    assert(live.save("upgraded.sav"));
    compare("upgraded.sav","many.sav");
}

void terrain(){
    // Alternate between archived and resident charts with v17 absolute
    // heights and v20 camp records. The signed volume table is global.
    auto s=start();
    s.player.vessel.level=1;
    for(int i=0;i<26;i++){
        visit(s,i);
        s.work.elevation[51]=1200+i;
        if(i==7) s.hydroBudget.carriedKg=.75;
    }
    assert(s.save("stock.sav") && read("stock.sav")[4]==20);
    const auto a=id(73),b=id(74);
    s.earthworks.volume[a]={{71,-.18775},{72,.03125}};
    s.earthworks.volume[b]={{515,.01325}};
    assert(s.save("volume.sav"));
    const auto bytes=read("volume.sav");
    assert(bytes[4]==21 && bytes.size()==read("stock.sav").size()+68);
    Checkpoint copy;
    assert(copy.load("volume.sav") && copy.earthworks.volume==s.earthworks.volume);
    for(int i=0;i<26;i++){
        visit(copy,i);
        assert(copy.work.elevation.at(51)==1200+i && copy.earthworks.volume==s.earthworks.volume);
        if(i==7) assert(copy.hydroBudget.carriedKg==.75);
    }
    assert(copy.save("round.sav"));
    compare("volume.sav","round.sav");

    size_t pos=8;
    while(pos+8<=bytes.size() && std::memcmp(bytes.data()+pos,&a,8)) ++pos;
    assert(pos+60<bytes.size());
    auto corrupt=[&](size_t offset,auto value){
        auto bad=bytes;
        set(bad,offset,value);
        write("bad.sav",std::move(bad)); // fix the checksum to exercise validation
        assert(!copy.load("bad.sav") && copy.earthworks.volume==s.earthworks.volume);
    };
    corrupt(pos-8,UINT64_MAX);
    corrupt(pos,int64_t(0));
    corrupt(pos+8,uint32_t(0));
    corrupt(pos+12,uint32_t(1024*1024));
    corrupt(pos+16,0.);
    corrupt(pos+16,32001.);
    corrupt(pos+16,std::numeric_limits<double>::quiet_NaN());
    corrupt(pos+24,uint32_t(70));
    corrupt(pos+24,uint32_t(71));
    corrupt(pos+36,a);
    copy.earthworks.volume.clear();
    assert(copy.save("round.sav"));
    compare("stock.sav","round.sav");
    copy.earthworks.volume[a]={};
    assert(!copy.save("stock.sav"));
    copy={};
    copy.earthworks=s.earthworks;
    assert(!copy.save("stock.sav")); // coastal strips have no geodetic chart
    compare("stock.sav","round.sav");
    for(const auto name:{"stock.sav","volume.sav","round.sav"}) std::remove(name);
}

void recycling(){
    using namespace region_storage;
    auto store=std::make_shared<Store>();
    assert(store->file.create(std::filesystem::temp_directory_path(),true));
    std::string payload(pageBytes*2+13,'x');
    for(int i=0;i<50;++i){
        payload[pageBytes+3]=char(i);
        Record record(store);
        Output outBuffer(record);
        std::ostream out(&outBuffer);
        assert((out<<payload).flush());
        assert(record.bytes==payload.size() && store->pageCount==3);
        Input inBuffer(record);
        std::istream in(&inBuffer);
        std::string restored(payload.size(),0);
        assert(in.read(restored.data(),restored.size()) && restored==payload);
    }
    assert(store->freePages.size()==3);
}

void scratchFailure(){
#ifndef _WIN32
    const char* setting=std::getenv("TMPDIR");
    const bool hadSetting=setting!=nullptr;
    const std::string old=setting ? setting : "";
    auto s=start();
    for(int i=0;i<=int(Checkpoint::residentLimit);++i){
        visit(s,i);
        populate(s,i);
    }
    assert(setenv("TMPDIR","empty.sav/no-directory",1)==0);
    assert(!s.prepareRegion(id(10)));
    assert(!s.load("many.sav"));
    verify(s,int(Checkpoint::residentLimit));
    assert(s.inactiveCount()==Checkpoint::residentLimit);
    if(hadSetting) assert(setenv("TMPDIR",old.c_str(),1)==0);
    else assert(unsetenv("TMPDIR")==0);
    visit(s,10);
    visit(s,0);
    verify(s,0);
#endif
}

// Opt-in disk stress test. Exercise both the final checkpoint and
// scratch-file offsets above 2 GiB with real packed coast fields.
void large(){
    namespace fs=std::filesystem;
    constexpr auto path="large-route.sav";
    assert(!fs::exists(path) && fs::space(".").available>(6ull<<30));
    assert(fs::space(fs::temp_directory_path()).available>(6ull<<30));
    CoastCheckpoint coast;
    coast.backend=1;
    std::vector<uint8_t> raw(CoastCheckpoint::particleBytes);
    coast.particles=packState(raw);
    raw.resize(CoastCheckpoint::planeBytes);
    coast.planes.fill(packState(raw));
    std::mt19937 rng(1337);
    for(size_t i=0;i<raw.size();i+=4){
        // Positive finite floats below 0.5, with little redundancy.
        uint32_t value=uint32_t(rng()%0x3f000000u)+1;
        std::memcpy(raw.data()+i,&value,4);
    }
    coast.planes[0]=packState(raw);
    const auto bytes=coast.planes[0].size();
    assert(bytes>(8u<<20));
    const int full=int((2ull<<30)/bytes)+5;
    const int total=full+80;
    {
        auto s=start();
        for(int i=0;i<=total;++i){
            visit(s,i);
            s.contactTicks=i;
            s.work.elevation[17]=2500+i;
            if(i<full) s.coast=coast;
        }
        assert(s.inactiveCount()==size_t(total) && s.save(path));
    }
    auto n=fs::file_size(path);
    assert(n>(2ull<<30));
    Checkpoint restored;
    assert(restored.load(path) && fs::remove(path));
    assert(restored.inactiveCount()==size_t(total) && restored.contactTicks==uint64_t(total));
    for(int i:{full-1,0,full,full/2,total-4,full-2,1}){
        visit(restored,i);
        assert(restored.work.elevation.at(17)==2500+i && restored.contactTicks==uint64_t(i));
        if(i<full) assert(restored.coast.planes==coast.planes);
        else assert(!restored.coast.active());
    }
    std::printf("PASS %llu bytes across %d archived regions, %d with coast planes\n",
                static_cast<unsigned long long>(n),total,full);
}
} // namespace

int main(int argc,char** argv){
    if(argc==2 && !std::strcmp(argv[1],"--large")){
        large();
        return 0;
    }
    route();
    corruption();
    terrain();
    recycling();
    scratchFailure();
    for(auto name:{"empty.sav","many.sav","resumed.sav","cycled.sav","bad.sav","legacy.sav","upgraded.sav"})
        std::remove(name);
    std::printf("PASS %d regions, reverse travel, copied sessions, bounded paging, v17, v18, v20 and v21, failed saves and corrupt input\n",stops);
}
