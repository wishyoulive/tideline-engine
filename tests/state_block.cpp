#include "sim/state_block.h"
#include <cassert>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <limits>
#include <random>

namespace {
using Byte=std::uint8_t;
using Data=std::vector<Byte>;
using View=std::span<const Byte>;
using tl::packState,tl::unpackState;
constexpr size_t block=65536;
int rejected=0,rounds=0;

// Independent byte-at-a-time reference. Exercise the parser with damaged
// token streams that nevertheless pass the complete frame checksum.
std::uint32_t reference(View data){
    std::uint32_t a=1,b=0;
    for(auto v:data){ a=(a+v)%65521; b=(b+a)%65521; }
    return (b<<16)|a;
}
void put(Data& data,std::uint64_t x,int n){
    for(int i=0;i<n;++i) data.push_back(Byte(x>>(8*i)));
}
Data frame(std::uint64_t bytes,const Data& body){
    Data data{'T','S','B',1};
    put(data,bytes,8);
    data.insert(data.end(),body.begin(),body.end());
    put(data,reference(data),4);
    return data;
}
void reject(View bad,size_t maximum=std::numeric_limits<size_t>::max()){
    const Data sentinel={3,7,5};
    Data out=sentinel;
    assert(!unpackState(bad,out,maximum) && out==sentinel);
    ++rejected;
}

Data check(const Data& raw){
    ++rounds;
    auto encoded=packState(raw);
    assert(encoded.size()<=16+raw.size()+(raw.size()+block-1)/block);
    assert(encoded==packState(raw));
    assert(tl::state_block::word(encoded.data()+encoded.size()-4)==reference(View(encoded).first(encoded.size()-4)));
    Data out{123};
    assert(unpackState(encoded,out,raw.size()) && raw==out);
    if(!raw.empty()) reject(encoded,raw.size()-1);
    // The span may alias the previous save in the destination vector.
    out=encoded;
    assert(unpackState(out,out,raw.size()) && raw==out);
    return encoded;
}

void malformed(){
    Data expected;
    assert(unpackState(frame(64,{3,5,0,0x1f,'x',1,0,44}),expected,64));
    assert(expected==Data(64,'x'));
    auto valid=frame(64,{3,5,0,0x1f,'x',1,0,44});
    for(size_t i=0;i<valid.size();++i){
        reject(View(valid).first(i));
        for(unsigned bit=0;bit<8;++bit){
            auto invalid=valid;
            invalid[i]^=Byte(1u<<bit);
            reject(invalid);
        }
    }
    reject(frame(0,{1}));
    reject(frame(UINT64_MAX,{1}));
    reject(frame(std::uint64_t(1)<<40,{1,1,1}));
    reject(frame(16,{0,1}));
    reject(frame(15,{1}));
    reject(frame(16,{2}));
    reject(frame(64,{2,1,2,3}));
    reject(frame(64,{6}));
    reject(frame(64,{1,1}));
    reject(frame(64,{3,5,0,0x1f,'x',1,0,44,0})); // trailing block bytes
    reject(frame(64,{3,5,0,0x1f,'x',0,0,44}));   // distance zero
    reject(frame(64,{3,5,0,0x1f,'x',2,0,44}));   // before block start
    reject(frame(64,{3,5,0,0x1f,'x',1,0,45}));   // output overrun
    reject(frame(64,{3,5,0,0x1f,'x',1,0,43}));   // output too short
    reject(frame(64,{3,4,0,0x1f,'x',1,0}));      // missing match length
    reject(frame(64,{3,6,0,0x1f,'x',1,0,172,0})); // redundant varint byte
    reject(frame(64,{3,7,0,0x1f,'x',1,0,128,128,4})); // length exceeds 16 bits
    reject(frame(64,{3,4,0,0xf0,99,99,99}));    // missing literals
    reject(frame(64,{3,4,0,0x20,'x','y',1}));    // truncated distance
    reject(frame(64,{3,5,0,0x1f,'x',1,0}));      // truncated block
    reject(frame(64,{5,5,0,0x1f,'x',1,0,44}));   // invalid filtered extent
    reject(frame(64,{3,255,255,1,2,3}));         // oversized compressed payload
    reject(frame(block+64,{1,3,4,0,0x0f,1,0,45})); // reference into preceding block
    auto corrupt=frame(block+64,{1,3,5,0,0x1f,'x',0,0,44});
    auto untouched=corrupt;
    assert(!unpackState(corrupt,corrupt,block+64) && corrupt==untouched);
}

template<size_t width> void lanes(View raw){
    // Compare both fast and portable paths against a direct matrix index.
    size_t rows=raw.size()/width;
    Data expected(raw.begin(),raw.end()),filtered(raw.size()+2,7),decoded(raw.size()+2,8);
    for(size_t j=0;j<rows*width;++j)
        expected[(j%width)*rows+j/width]=Byte(raw[j]-(j<width?0:raw[j-width]));
    tl::state_block::transform<width,false>(raw.data(),filtered.data()+1,raw.size());
    assert(filtered.front()==7 && filtered.back()==7 &&
           std::equal(expected.begin(),expected.end(),filtered.begin()+1));
    tl::state_block::transform<width,true>(filtered.data()+1,decoded.data()+1,raw.size());
    assert(decoded.front()==8 && decoded.back()==8 && std::equal(raw.begin(),raw.end(),decoded.begin()+1));
}

void varied(){
    std::mt19937 rng(260111);
    assert(check({})==frame(0,{}));
    assert(check({1,2,3})==frame(3,{0,1,2,3}));
    for(int n:{1,2,3,4,10,11,12,14,15,16,17,31,63,64,65,127,128,129,255,256,257,1023,
               1024,1025,2048,4095,4096,4097,65534,65535,65536,65537,131072,131081}){
        Data v(n);
        for(auto& b:v) b=Byte(rng());
        lanes<4>(v);
        lanes<16>(v);
        check(v);
        for(int period:{1,2,3,7,16,35,193}){
            for(auto& b:v) b=Byte(rng());
            for(int i=period;i<n;++i) v[i]=v[i-period];
            check(v);
        }
    }
    Data data(1024*640*16);
    assert(check(data).size()==176);
    // Correlated RGBA32F bit patterns with negative zero, a NaN payload,
    // an alternating sign and a final dry area. No float conversion.
    for(size_t i=0;i<data.size()/32;++i){
        auto* p=data.data()+16*i;
        std::uint32_t fields[]={0x3f800000u+unsigned(i),0x80000000u,0x7fc15a02u,
                               0x40000000u+unsigned(i/1024)+unsigned(i%2)*0x80000000u};
        for(int f=0;f<4;++f) for(int b=0;b<4;++b) p[4*f+b]=Byte(fields[f]>>(8*b));
    }
    auto dense=check(data);
    assert(dense[12]==5 && dense.size()<data.size()/8);
    for(size_t i=0;i<data.size();i+=2663) data[i]=Byte(rng());
    check(data);
    for(auto& b:data) b=Byte(rng());
    auto random=check(data);
    assert(random[12]==0 && random.size()<=data.size()+176);
    std::printf("RGBA32F 10 MiB pattern -> %zu bytes, random -> %zu bytes\n",dense.size(),random.size());
    for(int i=0;i<500;++i){
        Data stream(rng()%8192);
        unsigned alphabet=1+rng()%256;
        for(auto& b:stream) b=Byte(rng()%alphabet);
        auto packed=check(stream);
        if(stream.empty()) continue;
        packed[12+rng()%(packed.size()-16)]^=Byte(1u<<(rng()%8));
        reject(packed);
        packed.resize(packed.size()-4);
        put(packed,reference(packed),4);
        Data out{9,8,7};
        if(unpackState(packed,out,stream.size())) assert(out.size()==stream.size());
        else assert(out==Data({9,8,7}));
    }
}

void measure(const char* path){
    using namespace std::chrono;
    std::ifstream input(path,std::ios::binary);
    assert(input);
    Data data(std::istreambuf_iterator<char>(input),{});
    std::array<double,11> encode{},decode{};
    size_t size=0;
    for(size_t i=0;i<encode.size();++i){
        auto start=steady_clock::now();
        auto packed=packState(data);
        auto mid=steady_clock::now();
        Data out;
        bool ok=unpackState(packed,out,data.size());
        auto end=steady_clock::now();
        assert(ok && out==data);
        size=packed.size();
        encode[i]=duration<double,std::milli>(mid-start).count();
        decode[i]=duration<double,std::milli>(end-mid).count();
    }
    std::sort(encode.begin(),encode.end());
    std::sort(decode.begin(),decode.end());
    std::printf("%s %zu -> %zu bytes, median pack %.3f ms, unpack %.3f ms\n",
                path,data.size(),size,encode[5],decode[5]);
}
} // namespace

int main(int argc,char** argv){
    malformed();
    varied();
    std::printf("%d lossless round trips, %d invalid inputs rejected atomically\n",rounds,rejected);
    for(int i=1;i<argc;++i) measure(argv[i]);
}
