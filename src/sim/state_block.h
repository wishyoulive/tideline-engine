#pragma once
// Bounded lossless storage for local snapshots. No serialized native structs,
// pointers, floating-point arithmetic or dictionary shared across calls.
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <vector>
#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#endif

namespace tl {
namespace state_block {
using Byte=std::uint8_t;
using Bytes=std::span<const Byte>;
using std::size_t;
inline constexpr size_t block=65536;
enum Mode : Byte { raw=0, zero=1, repeat=2, lz=3, delta4=4, delta16=5 };

inline std::uint32_t word(const Byte* p){
    return std::uint32_t(p[0]) | (std::uint32_t(p[1])<<8) |
           (std::uint32_t(p[2])<<16) | (std::uint32_t(p[3])<<24);
}

// Adler-32 covers the frame header, mode tags and compressed bytes.
// It detects accidental damage before allocating the destination.
inline std::uint32_t checksum(Bytes src){
    std::uint32_t a=1,b=0;
    while(!src.empty()){
        // Independent partial sums expose vectorization on CPUs without
        // requiring an instruction-set-specific checksum implementation.
        size_t n=std::min<size_t>(src.size(),4096),i=0;
        if(n>=64){
            std::uint32_t first[16]{},second[16]{};
            for(;i+16<=n;i+=16) for(unsigned k=0;k<16;++k){
                first[k]+=src[i+k];
                second[k]+=first[k];
            }
            b+=std::uint32_t(i)*a;
            for(unsigned k=0;k<16;++k){
                a+=first[k];
                b+=16*second[k]-k*first[k];
            }
        }
        for(;i<n;++i){ a+=src[i]; b+=a; }
        a%=65521;
        b%=65521;
        src=src.subspan(n);
    }
    return (b<<16)|a;
}

// Correlated RGBA grids have coherent exponent bytes interleaved with
// varying mantissas. Compare neighboring tuples to decide when to group
// first differences into byte planes. Irregular records stay in wire order.
inline Mode choose(Bytes src){
    if(src.size()<1024) return lz;
    unsigned n=0, near4=0, near16=0;
    for(size_t i=16;i+16<=src.size();i+=512){
        const auto p=src.data()+i;
        if(std::memcmp(p,p-16,16)==0) continue;
        for(int j=0;j<16;++j){
            near4+=Byte(p[j]-p[j-4]+4)<9;
            near16+=Byte(p[j]-p[j-16]+4)<9;
        }
        n+=16;
    }
    if(n<64) return lz;
    if(near16>n/3 && near16>near4+n/16) return delta16;
    if(near4>n*2/5 && near4>near16+n/16) return delta4;
    return lz;
}

#if defined(__SSE2__) || defined(_M_X64)
// Each interleave combines pairs of rows and halves the number of
// columns in a vector. Four stages transpose the full 16x16 tile.
template<int step>
inline void interleave(const __m128i* a,__m128i* b){
    for(int base=0;base<16;base+=2*step){
        for(int i=0;i<step;++i){
            auto x=a[base+i], y=a[base+i+step];
            auto& lo=b[base+i*2];
            auto& hi=b[base+i*2+1];
            if constexpr(step==1){ lo=_mm_unpacklo_epi8(x,y); hi=_mm_unpackhi_epi8(x,y); }
            if constexpr(step==2){ lo=_mm_unpacklo_epi16(x,y); hi=_mm_unpackhi_epi16(x,y); }
            if constexpr(step==4){ lo=_mm_unpacklo_epi32(x,y); hi=_mm_unpackhi_epi32(x,y); }
            if constexpr(step==8){ lo=_mm_unpacklo_epi64(x,y); hi=_mm_unpackhi_epi64(x,y); }
        }
    }
}

template<bool decode>
inline void lanes16(const Byte* src,Byte* dst,size_t rows){
    __m128i a[16],b[16],last=_mm_setzero_si128();
    for(size_t i=0;i<rows;i+=16){
        for(size_t j=0;j<16;++j){
            size_t offset=decode ? j*rows+i : (i+j)*16;
            auto x=_mm_loadu_si128(reinterpret_cast<const __m128i*>(src+offset));
            if constexpr(decode) a[j]=x;
            else { a[j]=_mm_sub_epi8(x,last); last=x; }
        }
        interleave<1>(a,b);
        interleave<2>(b,a);
        interleave<4>(a,b);
        interleave<8>(b,a);
        for(size_t j=0;j<16;++j){
            size_t offset=decode ? (i+j)*16 : j*rows+i;
            if constexpr(decode) last=_mm_add_epi8(last,a[j]);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(dst+offset),decode ? last : a[j]);
        }
    }
}
#endif

template<size_t width,bool decode>
inline void transform(const Byte* src,Byte* dst,size_t n){
    size_t rows=n/width;
#if defined(__SSE2__) || defined(_M_X64)
    if(width==16 && n%256==0){
        lanes16<decode>(src,dst,rows);
        return;
    }
#endif
    for(size_t lane=0;lane<width;++lane){
        Byte last=0;
        for(size_t i=0;i<rows;++i){
            if constexpr(decode){
                last=Byte(last+src[rows*lane+i]);
                dst[width*i+lane]=last;
            } else {
                Byte x=src[width*i+lane];
                dst[rows*lane+i]=Byte(x-last);
                last=x;
            }
        }
    }
    if(n%width) std::memcpy(dst+rows*width,src+rows*width,n%width);
}

inline size_t extent(const Byte* a,const Byte* b,size_t n){
    size_t k=4;
    while(k+8<=n){
        std::uint64_t x,y;
        std::memcpy(&x,a+k,8);
        std::memcpy(&y,b+k,8);
        if(x!=y){
            if constexpr(std::endian::native==std::endian::little) return k+std::countr_zero(x^y)/8;
            if constexpr(std::endian::native==std::endian::big) return k+std::countl_zero(x^y)/8;
            break;
        }
        k+=8;
    }
    while(k<n && a[k]==b[k]) ++k;
    return k;
}

inline void extra(Byte*& out,size_t n){
    while(n>=128){
        *out++=Byte(n|128);
        n>>=7;
    }
    *out++=Byte(n);
}

// A token has a four-bit literal length and a four-bit match length less
// four. Saturated nibbles are followed by an unsigned base-128 extension.
// Since each search is confined to one block, offsets fit in two bytes.
inline size_t encode(Bytes src,Byte* out){
    std::array<std::uint16_t,8192> recent{};
    const auto* s=src.data();
    const size_t size=src.size();
    Byte* p=out;
    size_t pos=1,base=0,miss=0;
    auto slot=[](std::uint32_t x){ return (x*2654435761u)>>19; };
    while(pos+4<=size){
        auto w=word(s+pos);
        auto& last=recent[slot(w)];
        size_t prev=last;
        last=std::uint16_t(pos);
        if(w!=word(s+prev)){
            // Reduce work in high-entropy mantissas and raw blocks. A
            // skipped match affects only the encoded size.
            pos+=1+std::min<size_t>(miss++/12,24);
            continue;
        }
        size_t end=pos+extent(s+pos,s+prev,size-pos);
        while(pos>base && prev && s[pos-1]==s[prev-1]){--pos; --prev;}
        size_t lit=pos-base, copy=end-pos-4, distance=pos-prev;
        // At most two three-byte extensions, one token and a distance.
        if(size_t(p-out)+lit+9>size) return size;
        *p++=Byte((std::min<size_t>(lit,15)<<4)|std::min<size_t>(copy,15));
        if(lit>=15) extra(p,lit-15);
        if(lit){ std::memcpy(p,s+base,lit); p+=lit; }
        *p++=Byte(distance);
        *p++=Byte(distance>>8);
        if(copy>=15) extra(p,copy-15);
        pos=base=end;
        miss=0;
        if(pos+4<=size) recent[slot(word(s+pos-2))]=std::uint16_t(pos-2);
    }
    if(base<size){
        size_t lit=size-base;
        if(size_t(p-out)+lit+4>size) return size;
        *p++=Byte(std::min<size_t>(lit,15)<<4);
        if(lit>=15) extra(p,lit-15);
        std::memcpy(p,s+base,lit);
        p+=lit;
    }
    return size_t(p-out);
}

inline bool length(Bytes src,size_t& i,size_t& value){
    if(value<15) return true;
    for(unsigned shift=0;shift<=14;shift+=7){
        if(i==src.size()) return false;
        unsigned b=src[i++];
        if((shift && !b) || (shift==14 && b>3)) return false;
        value+=size_t(b&127)<<shift;
        if(b<128) return true;
    }
    return false;
}

// A match can extend into itself (a short repeated period). Copy only
// initialized bytes, doubling the available prefix at each iteration.
inline void expand(Byte* dst,size_t distance,size_t n){
    if(distance==1){ std::memset(dst,dst[-1],n); return; }
    size_t copied=std::min(distance,n);
    std::memcpy(dst,dst-distance,copied);
    while(copied<n){
        size_t step=std::min(copied,n-copied);
        std::memcpy(dst+copied,dst,step);
        copied+=step;
    }
}

inline bool decode(Bytes src,Byte* out,size_t size){
    size_t i=0,written=0;
    while(i<src.size()){
        auto token=src[i++];
        size_t lit=token>>4,copy=token&15;
        if(!length(src,i,lit) || lit>src.size()-i || lit>size-written) return false;
        if(lit){ std::memcpy(out+written,src.data()+i,lit); written+=lit; i+=lit; }
        if(i==src.size()) return lit>0 && copy==0 && written==size;
        if(src.size()-i<2) return false;
        size_t distance=src[i]+(size_t(src[i+1])<<8);
        i+=2;
        if(!distance || distance>written || !length(src,i,copy)) return false;
        copy+=4;
        if(copy>size-written) return false;
        expand(out+written,distance,copy);
        written+=copy;
    }
    return written==size;
}

struct Scratch { Byte filtered[block],packed[block]; };

inline Mode simple(Bytes src){
    static constexpr Byte zeros[16]{};
    if(src.size()<16) return src.size()>=12 ? lz : raw;
    auto tail=src.subspan(16);
    if(std::equal(tail.begin(),tail.end(),src.begin())){
        if(!std::memcmp(src.data(),zeros,16)) return zero;
        if(!tail.empty()) return repeat;
    }
    return choose(src);
}

// Read the exact block extent before taking a subspan. Both the framing
// pass and the decoder share this path to avoid divergent size checks.
inline bool take(Bytes& body,size_t n,Byte& mode,Bytes& payload){
    if(body.empty()) return false;
    mode=body[0];
    body=body.subspan(1);
    size_t count=0;
    if(mode==raw) count=n;
    else if(mode==zero){ if(n<16) return false; }
    else if(mode==repeat){ if(n<=16) return false; count=16; }
    else if(mode>=lz && mode<=delta16){
        if(body.size()<2) return false;
        count=body[0]+(size_t(body[1])<<8);
        if(count<4 || count+2>=n || (mode!=lz && n<1024)) return false;
        body=body.subspan(2);
    } else return false;
    if(count>body.size()) return false;
    payload=body.first(count);
    body=body.subspan(count);
    return true;
}
} // namespace state_block

inline std::vector<std::uint8_t> packState(std::span<const std::uint8_t> input){
    using namespace state_block;
    std::vector<Byte> out{'T','S','B',1};
    for(int k=0;k<8;++k) out.push_back(Byte(std::uint64_t(input.size())>>(8*k)));
    // An entirely dry field needs just one byte per block. Reserve the
    // full bound lazily when there is a nonconstant block to encode.
    const size_t blocks=input.size()/block+(input.size()%block!=0);
    out.reserve(16+blocks);
    std::unique_ptr<Scratch> temp;
    while(!input.empty()){
        Bytes part=input.first(std::min(input.size(),block));
        input=input.subspan(part.size());
        Mode mode=simple(part);
        Bytes payload=part;
        if(mode==zero) payload={};
        if(mode==repeat) payload=part.first(16);
        if(mode>=lz){
            if(!temp){
                temp.reset(new Scratch);
                out.reserve(out.size()+part.size()+input.size()+blocks+4);
            }
            if(mode==delta4) transform<4,false>(part.data(),temp->filtered,part.size());
            if(mode==delta16) transform<16,false>(part.data(),temp->filtered,part.size());
            Bytes source=mode==lz ? part:Bytes(temp->filtered,part.size());
            size_t count=encode(source,temp->packed);
            if(count+2<part.size()) payload=Bytes(temp->packed,count);
            else mode=raw;
        }
        out.push_back(Byte(mode));
        if(mode>=lz){
            out.push_back(Byte(payload.size()));
            out.push_back(Byte(payload.size()>>8));
        }
        if(!payload.empty()) out.insert(out.end(),payload.begin(),payload.end());
    }
    auto sum=state_block::checksum(out);
    for(int k=0;k<4;++k) out.push_back(Byte(sum>>(8*k)));
    if(out.capacity()/2>out.size()) out.shrink_to_fit();
    return out;
}

[[nodiscard]] inline bool unpackState(std::span<const std::uint8_t> encoded,
                                     std::vector<std::uint8_t>& dest,std::size_t maxBytes){
    using namespace state_block;
    if(encoded.size()<16 || word(encoded.data())!=0x01425354u) return false;
    std::uint64_t size=word(encoded.data()+4)|(std::uint64_t(word(encoded.data()+8))<<32);
    if(size>maxBytes || size>dest.max_size()) return false;
    const size_t total=size_t(size),blocks=total/block+(total%block!=0);
    Bytes body=encoded.subspan(12,encoded.size()-16);
    if(body.size()<blocks || (body.size()>total && body.size()-total>blocks)) return false;
    if(state_block::checksum(encoded.first(encoded.size()-4))!=word(encoded.data()+encoded.size()-4)) return false;
    Bytes scan=body,payload;
    Byte mode;
    for(size_t i=0;i<total;){
        size_t n=std::min(total-i,block);
        if(!take(scan,n,mode,payload)) return false;
        i+=n;
    }
    if(!scan.empty()) return false;
    // Decode in private storage. Even when encoded aliases dest, no input
    // is touched until all lengths, references and blocks have succeeded.
    std::vector<Byte> result;
    try { result.resize(total); }
    catch(const std::bad_alloc&) { return false; }
    catch(const std::length_error&) { return false; }
    std::array<Byte,block> filtered;
    for(size_t i=0;i<total;){
        auto* dst=result.data()+i;
        size_t n=std::min(total-i,block);
        if(!take(body,n,mode,payload)) return false;
        if(mode==raw) std::memcpy(dst,payload.data(),n);
        else if(mode==repeat){
            std::memcpy(dst,payload.data(),16);
            expand(dst+16,16,n-16);
        } else if(mode>=lz){
            if(!decode(payload,mode==lz?dst:filtered.data(),n)) return false;
            if(mode==delta4) transform<4,true>(filtered.data(),dst,n);
            if(mode==delta16) transform<16,true>(filtered.data(),dst,n);
        }
        i+=n;
    }
    dest.swap(result);
    return true;
}
} // namespace tl
