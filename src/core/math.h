#pragma once
#include <cmath>
#include <cstdint>
#include <algorithm>

namespace tl {

constexpr float PI = 3.14159265358979323846f;
constexpr float TAU = 6.28318530717958647692f;

struct V2 { float x=0,y=0; };
struct V3 { float x=0,y=0,z=0; };
struct V4 { float x=0,y=0,z=0,w=0; };

inline V2 operator+(V2 a, V2 b){ return {a.x+b.x,a.y+b.y}; }
inline V2 operator-(V2 a, V2 b){ return {a.x-b.x,a.y-b.y}; }
inline V2 operator*(V2 a, float s){ return {a.x*s,a.y*s}; }
inline V3 operator+(V3 a, V3 b){ return {a.x+b.x,a.y+b.y,a.z+b.z}; }
inline V3 operator-(V3 a, V3 b){ return {a.x-b.x,a.y-b.y,a.z-b.z}; }
inline V3 operator-(V3 a){ return {-a.x,-a.y,-a.z}; }
inline V3 operator*(V3 a, float s){ return {a.x*s,a.y*s,a.z*s}; }
inline V3 operator*(float s, V3 a){ return {a.x*s,a.y*s,a.z*s}; }
inline V3 operator/(V3 a, float s){ float i=1.0f/s; return {a.x*i,a.y*i,a.z*i}; }
inline V3& operator+=(V3& a, V3 b){ a.x+=b.x; a.y+=b.y; a.z+=b.z; return a; }

inline float dot(V2 a, V2 b){ return a.x*b.x+a.y*b.y; }
inline float dot(V3 a, V3 b){ return a.x*b.x+a.y*b.y+a.z*b.z; }
inline V3 cross(V3 a, V3 b){ return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
inline float length(V3 a){ return std::sqrt(dot(a,a)); }
inline V3 normalize(V3 a){ float l=length(a); return l>1e-20f ? a/l : V3{0,1,0}; }
inline float clampf(float v,float a,float b){ return v<a?a:(v>b?b:v); }
inline float mixf(float a,float b,float t){ return a+(b-a)*t; }
inline V3 mix(V3 a,V3 b,float t){ return a+(b-a)*t; }
inline float smoothstep(float e0,float e1,float x){ float t=clampf((x-e0)/(e1-e0),0.0f,1.0f); return t*t*(3.0f-2.0f*t); }
inline float radians(float d){ return d*(PI/180.0f); }
inline float fractf(float x){ return x-std::floor(x); }
inline float signf(float x){ return x<0?-1.0f:(x>0?1.0f:0.0f); }
inline V3 reflectY(V3 v){ return {v.x,-v.y,v.z}; }
inline V3 reflectV(V3 i, V3 n){ return i - n*(2.0f*dot(i,n)); }
inline V3 vmul(V3 a, V3 b){ return {a.x*b.x,a.y*b.y,a.z*b.z}; }
inline V3 vmin(V3 a, V3 b){ return {std::min(a.x,b.x),std::min(a.y,b.y),std::min(a.z,b.z)}; }
inline V3 vmax(V3 a, V3 b){ return {std::max(a.x,b.x),std::max(a.y,b.y),std::max(a.z,b.z)}; }

// Column-major 4x4, like GLSL/HLSL column-major (translation in m[12..14]).
struct M4 {
    float m[16];
    M4(){ for(int i=0;i<16;i++) m[i]=(i%5==0)?1.0f:0.0f; }
    static M4 identity(){ return M4(); }
    static M4 zero(){ M4 r; for(int i=0;i<16;i++) r.m[i]=0; return r; }
};

inline M4 operator*(const M4& a, const M4& b){
    M4 r = M4::zero();
    for(int c=0;c<4;c++) for(int rr=0;rr<4;rr++){
        float s=0; for(int k=0;k<4;k++) s += a.m[k*4+rr]*b.m[c*4+k];
        r.m[c*4+rr]=s;
    }
    return r;
}
inline V4 mul4(const M4& a, V4 v){
    return { a.m[0]*v.x+a.m[4]*v.y+a.m[8]*v.z+a.m[12]*v.w,
             a.m[1]*v.x+a.m[5]*v.y+a.m[9]*v.z+a.m[13]*v.w,
             a.m[2]*v.x+a.m[6]*v.y+a.m[10]*v.z+a.m[14]*v.w,
             a.m[3]*v.x+a.m[7]*v.y+a.m[11]*v.z+a.m[15]*v.w };
}
inline V3 transformPoint(const M4& a, V3 p){
    V4 r = mul4(a, {p.x,p.y,p.z,1});
    float iw = std::fabs(r.w)>1e-12f ? 1.0f/r.w : 1.0f;
    return {r.x*iw, r.y*iw, r.z*iw};
}
inline V3 transformDir(const M4& a, V3 p){
    V4 r = mul4(a, {p.x,p.y,p.z,0});
    return {r.x,r.y,r.z};
}
// Extract rows for unambiguous shader dot-products.
inline void matRows(const M4& m, float rows[4][4]){
    for(int r=0;r<4;r++) for(int c=0;c<4;c++) rows[r][c] = m.m[c*4+r];
}
inline M4 perspective(float fovyRad, float aspect, float zn, float zf){
    // Vulkan clip space: z in [0,1], y flipped handled in projection (positive height).
    M4 r = M4::zero();
    float f = 1.0f/std::tan(fovyRad*0.5f);
    r.m[0]=f/aspect;
    r.m[5]=-f; // Vulkan NDC y down; flip so +Y world camera up maps correctly with lookAt
    r.m[10]=zf/(zn-zf);
    r.m[11]=-1.0f;
    r.m[14]=(zf*zn)/(zn-zf);
    return r;
}
inline M4 ortho(float l, float r_, float b, float t, float n, float f){
    M4 r = M4::zero();
    r.m[0]=2.0f/(r_-l);
    r.m[5]=2.0f/(t-b);
    r.m[10]=1.0f/(n-f);
    r.m[12]=-(r_+l)/(r_-l);
    r.m[13]=-(t+b)/(t-b);
    r.m[14]=n/(n-f);
    r.m[15]=1.0f;
    return r;
}
inline M4 lookAt(V3 eye, V3 target, V3 up){
    V3 f = normalize(target-eye);
    V3 s = normalize(cross(f, up));
    V3 u = cross(s, f);
    M4 r = M4();
    r.m[0]=s.x; r.m[4]=s.y; r.m[8]=s.z; r.m[12]=-dot(s,eye);
    r.m[1]=u.x; r.m[5]=u.y; r.m[9]=u.z; r.m[13]=-dot(u,eye);
    r.m[2]=-f.x; r.m[6]=-f.y; r.m[10]=-f.z; r.m[14]=dot(f,eye);
    r.m[3]=0; r.m[7]=0; r.m[11]=0; r.m[15]=1;
    return r;
}
inline M4 translation(V3 t){ M4 r; r.m[12]=t.x; r.m[13]=t.y; r.m[14]=t.z; return r; }
inline M4 scaleM(V3 s){ M4 r; r.m[0]=s.x; r.m[5]=s.y; r.m[10]=s.z; return r; }
inline M4 rotY(float a){
    M4 r; float c=std::cos(a), s=std::sin(a);
    r.m[0]=c; r.m[2]=-s; r.m[8]=s; r.m[10]=c; return r;
}
inline M4 rotX(float a){
    M4 r; float c=std::cos(a), s=std::sin(a);
    r.m[5]=c; r.m[6]=s; r.m[9]=-s; r.m[10]=c; return r;
}
inline M4 rotZ(float a){
    M4 r; float c=std::cos(a), s=std::sin(a);
    r.m[0]=c; r.m[1]=s; r.m[4]=-s; r.m[5]=c; return r;
}
// Reflect across plane y = y0: p' = (x, 2*y0 - y, z)
inline M4 mirrorY(float y0){
    M4 r; r.m[5]=-1.0f; r.m[13]=2.0f*y0; return r;
}

// ---------------- deterministic CPU noise ----------------
inline uint32_t hash32(uint32_t x){ x^=x>>16; x*=0x7feb352dU; x^=x>>15; x*=0x846ca68bU; x^=x>>16; return x; }
inline float hash2i(int x, int y, uint32_t seed=0){
    uint32_t h = hash32((uint32_t)x*0x9E3779B1u ^ (uint32_t)y*0x85EBCA77u ^ seed*0xC2B2AE3Du);
    return (h & 0xFFFFFF) * (1.0f/16777216.0f);
}
inline float hash3i(int x, int y, int z, uint32_t seed=0){
    uint32_t h = hash32((uint32_t)x*0x9E3779B1u ^ (uint32_t)y*0x85EBCA77u ^ (uint32_t)z*0xC2B2AE3Du ^ seed*0x27D4EB2Fu);
    return (h & 0xFFFFFF) * (1.0f/16777216.0f);
}
inline float vnoise2(float x, float y, uint32_t seed=0){
    int ix=(int)std::floor(x), iy=(int)std::floor(y);
    float fx=x-ix, fy=y-iy;
    float ux=fx*fx*(3-2*fx), uy=fy*fy*(3-2*fy);
    float a=hash2i(ix,iy,seed), b=hash2i(ix+1,iy,seed), c=hash2i(ix,iy+1,seed), d=hash2i(ix+1,iy+1,seed);
    return mixf(mixf(a,b,ux), mixf(c,d,ux), uy);
}
inline float fbm2(float x, float y, int oct, uint32_t seed=0, float lac=2.03f, float gain=0.5f){
    float a=0.5f, s=0, n=0;
    for(int i=0;i<oct;i++){ s += a*vnoise2(x,y,seed+i*101u); n+=a; x=x*lac+13.7f; y=y*lac-7.3f; a*=gain; }
    return s/n;
}
inline float ridged2(float x,float y,int oct,uint32_t seed=0){
    float a=0.5f,s=0,n=0;
    for(int i=0;i<oct;i++){ float v=1.0f-std::fabs(vnoise2(x,y,seed+i*131u)*2.0f-1.0f); s+=a*v*v; n+=a; x=x*2.07f+5.1f; y=y*2.07f-3.7f; a*=0.5f; }
    return s/n;
}
inline float vnoise3(float x,float y,float z,uint32_t seed=0){
    int ix=(int)std::floor(x), iy=(int)std::floor(y), iz=(int)std::floor(z);
    float fx=x-ix, fy=y-iy, fz=z-iz;
    float ux=fx*fx*(3-2*fx), uy=fy*fy*(3-2*fy), uz=fz*fz*(3-2*fz);
    float n000=hash3i(ix,iy,iz,seed), n100=hash3i(ix+1,iy,iz,seed);
    float n010=hash3i(ix,iy+1,iz,seed), n110=hash3i(ix+1,iy+1,iz,seed);
    float n001=hash3i(ix,iy,iz+1,seed), n101=hash3i(ix+1,iy,iz+1,seed);
    float n011=hash3i(ix,iy+1,iz+1,seed), n111=hash3i(ix+1,iy+1,iz+1,seed);
    float x00=mixf(n000,n100,ux), x10=mixf(n010,n110,ux), x01=mixf(n001,n101,ux), x11=mixf(n011,n111,ux);
    return mixf(mixf(x00,x10,uy), mixf(x01,x11,uy), uz);
}
inline float fbm3(float x,float y,float z,int oct,uint32_t seed=0){
    float a=0.5f,s=0,n=0;
    for(int i=0;i<oct;i++){ s+=a*vnoise3(x,y,z,seed+i*173u); n+=a; x=x*2.03f+11.3f; y=y*2.03f-7.9f; z=z*2.03f+4.1f; a*=0.5f; }
    return s/n;
}

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed=0x9E3779B97F4A7C15ull):s(seed?seed:1){}
    uint32_t u32(){ s^=s>>12; s^=s<<25; s^=s>>27; return (uint32_t)((s*2685821657736338717ull)>>32); }
    float f(){ return (u32()&0xFFFFFF)*(1.0f/16777216.0f); }
    float range(float a,float b){ return a+(b-a)*f(); }
};

} // namespace tl
