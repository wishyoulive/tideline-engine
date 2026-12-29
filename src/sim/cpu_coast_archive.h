#pragma once
// Frame-boundary checkpoint of the CPU coast. The caller supplies the same
// grid geometry, run-time parameters and forcing on the next solver step.
#include "physics/engine/coastal.h"
#include "sim/state_block.h"
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <span>
#include <vector>

namespace tl {
namespace cpu_coast_archive {
using Byte = std::uint8_t;
using Bytes = std::span<const Byte>;
using Data = std::vector<Byte>;
using Sim = phys::CoastalSim;
using Grid = phys::FluidGrid2D;
using Material = phys::CoastalMaterial;
using std::size_t;
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);

// The member lists define wire order and validation for both directions.
// Keep aggregate members, bool representations and allocator state off disk.
template<class Owner, class Value = double>
struct Field {
    Value Owner::* member;
    double low, high;
};
inline constexpr Field<Sim> scalars[] = {
    {&Sim::x0,-1e12,1e12}, {&Sim::z0,-1e12,1e12}, {&Sim::cell,1e-9,1e9},
    {&Sim::gravity,0,1e6}, {&Sim::seaLevel,-1e9,1e9}, {&Sim::initialVolume,0,1e30}
};
inline constexpr Field<Grid> settings[] = {
    {&Grid::gravity,0,1e6}, {&Grid::manning,0,1e6}, {&Grid::windDrag,0,1e6},
    {&Grid::rhoAir,1e-12,1e9}, {&Grid::rhoWater,1e-12,1e9}, {&Grid::maxDepthForCfl,0,1e9},
    {&Grid::foamCBrk,0,1e6}, {&Grid::foamKThick,0,1e6}, {&Grid::foamKRaft,0,1e6},
    {&Grid::foamRaftYield,0,1}, {&Grid::foamSubFrac,0,1},
    {&Grid::foamAInjSub,1e-12,1e3}, {&Grid::foamAInjSurf,1e-12,1e3},
    {&Grid::foamKEp,0,1e6}, {&Grid::foamAMin,1e-12,1e3}, {&Grid::foamAMax,1e-12,1e3},
    {&Grid::foamFTMax,0,1e6}, {&Grid::foamFRMax,0,1e6}, {&Grid::foamGBMax,0,1e6},
    {&Grid::foamNSMax,0,1e30}
};
inline constexpr Field<Sim,std::vector<double>> shore[] = {
    {&Sim::baseElev,-1e9,1e9}, {&Sim::wetness,0,1}, {&Sim::sediment,0,1e12},
    {&Sim::stranded,0,1e9}, {&Sim::tke,0,1e9}, {&Sim::compaction,0,1},
    {&Sim::armour,0,1}, {&Sim::foamDx,-1e9,1e9}, {&Sim::foamDz,-1e9,1e9}
};
inline constexpr Field<Grid,std::vector<double>> water[] = {
    {&Grid::bed,-1e9,1e9}, {&Grid::h,0,1e4}, {&Grid::qx,-1e9,1e9}, {&Grid::qy,-1e9,1e9},
    {&Grid::foam,0,1e6}, {&Grid::Ft,0,1e6}, {&Grid::Fr,0,1e6}, {&Grid::Gb,0,1e6},
    {&Grid::Nb,0,1e30}, {&Grid::Ns,0,1e30}, {&Grid::foamAge,0,1e14}
};
inline constexpr Field<Material> materials[] = {
    {&Material::manningMul,0,1e6}, {&Material::infiltrationMul,0,1e6}, {&Material::d50,1e-12,1e6}
};
inline constexpr Byte magic[] = {'T','L','C','O','A','S','T',1};
inline constexpr size_t maxBytes = 64u * 1024 * 1024;
inline constexpr size_t header = 40 + 8*(std::size(scalars)+std::size(settings));
inline constexpr size_t stride = 1 + 8*(std::size(shore)+std::size(water)+std::size(materials));
static_assert(header == 248 && stride == 185);

inline size_t cells(int nx, int ny) {
    if(nx <= 0 || ny <= 0) return 0;
    auto n = std::uint64_t(nx)*std::uint64_t(ny);
    return n <= (maxBytes-header)/stride ? size_t(n) : 0;
}

inline bool ready(const Sim& s, size_t n) {
    if(!n || !s.grid || s.material.size()!=n) return false;
    const Grid& g = *s.grid;
    if(g.nx!=s.nx || g.ny!=s.ny || g.x0!=s.x0 || g.z0!=s.z0 || g.cell!=s.cell) return false;
    for(auto f:shore) if((s.*f.member).size()!=n) return false;
    for(auto f:water) if((g.*f.member).size()!=n) return false;
    return true;
}

// Little-endian words. memcpy permits unaligned storage in the byte vector.
inline void put(Byte* p, std::uint64_t v) {
    if constexpr(std::endian::native == std::endian::little) std::memcpy(p,&v,8);
    else for(unsigned i=0;i<8;++i) p[i] = Byte(v>>(8*i));
}
inline std::uint64_t get(const Byte* p) {
    std::uint64_t v = 0;
    if constexpr(std::endian::native == std::endian::little) std::memcpy(&v,p,8);
    else for(unsigned i=0;i<8;++i) v |= std::uint64_t(p[i])<<(8*i);
    return v;
}
inline double number(const Byte* p) { return std::bit_cast<double>(get(p)); }
inline std::uint64_t dimensions(int nx, int ny) { return std::uint64_t(nx) | (std::uint64_t(ny)<<32); }

// The exact shape check bounds every following read. Scan all numeric planes
// and reserved bits before allowing any write into the live solver.
inline bool valid(Bytes raw, int nx, int ny, size_t n) {
    if(!n || raw.size()!=header+stride*n) return false;
    auto p = raw.data();
    if(std::memcmp(p,magic,8) || get(p+8)!=dimensions(nx,ny) || get(p+24)>1) return false;
    const double seconds = number(p+32);
    if(!(seconds>=0 && seconds<1e14)) return false;
    p += 40;
    auto check = [&](const auto& list, size_t count) {
        for(auto f:list) for(size_t k=0;k<count;++k,p+=8) {
            const double v = number(p);
            if(!(v>=f.low && v<=f.high)) return false;
        }
        return true;
    };
    if(!check(scalars,1) || !check(settings,1) ||
       !check(shore,n) || !check(water,n) || !check(materials,n)) return false;
    for(size_t k=0;k<n;++k) if(p[k] & 0xf0) return false;
    return true;
}

inline bool read(Bytes data, int nx, int ny, Data& raw) {
    size_t n = cells(nx,ny);
    return n && unpackState(data,raw,header+stride*n) && valid(raw,nx,ny,n);
}
} // namespace cpu_coast_archive

[[nodiscard]] inline std::vector<std::uint8_t> encodeCpuCoast(const phys::CoastalSim& sim) {
    using namespace cpu_coast_archive;
    const auto n = cells(sim.nx,sim.ny);
    if(!ready(sim,n) || !sim.params.reactions.empty()) return {};
    const auto& grid = *sim.grid;
    Data raw(header+stride*n);
    auto p = raw.data();
    std::memcpy(p,magic,8);
    put(p+8,dimensions(sim.nx,sim.ny));
    put(p+16,sim.stabilityClamps);
    put(p+24,grid.foamSources);
    p += 32;
    auto write = [&](double v) { put(p,std::bit_cast<std::uint64_t>(v)); p+=8; };
    write(grid.simTime);
    for(auto f:scalars) write(sim.*f.member);
    for(auto f:settings) write(grid.*f.member);
    auto plane = [&](const std::vector<double>& a) {
        if constexpr(std::endian::native == std::endian::little) {
            std::memcpy(p,a.data(),8*n);
            p += 8*n;
        } else for(double v:a) write(v);
    };
    for(auto f:shore) plane(sim.*f.member);
    for(auto f:water) plane(grid.*f.member);
    for(auto f:materials) for(const auto& m:sim.material) write(m.*f.member);
    for(const auto& m:sim.material)
        *p++ = Byte(m.rock | (m.erodible<<1) | (m.gravel<<2) | (m.obstacle<<3));
    if(!valid(raw,sim.nx,sim.ny,n)) return {};
    return packState(raw);
}

[[nodiscard]] inline bool validCpuCoast(std::span<const std::uint8_t> data, int nx, int ny) {
    cpu_coast_archive::Data raw;
    return cpu_coast_archive::read(data,nx,ny,raw);
}

[[nodiscard]] inline bool decodeCpuCoast(phys::CoastalSim& sim, std::span<const std::uint8_t> data) {
    using namespace cpu_coast_archive;
    const auto n = cells(sim.nx,sim.ny);
    Data raw;
    if(!ready(sim,n) || !read(data,sim.nx,sim.ny,raw)) return false;
    const auto* p = raw.data();
    if(number(p+40)!=sim.x0 || number(p+48)!=sim.z0 || number(p+56)!=sim.cell) return false;
    // No allocations or fallible operations follow a successful clock restore.
    if(!sim.restoreClock(number(p+32))) return false;
    auto& grid = *sim.grid;
    sim.stabilityClamps = get(p+16);
    grid.foamSources = get(p+24)!=0;
    p += 40;
    auto next = [&]() { double v = number(p); p+=8; return v; };
    for(auto f:scalars) sim.*f.member = next();
    grid.x0 = sim.x0; grid.z0 = sim.z0; grid.cell = sim.cell;
    for(auto f:settings) grid.*f.member = next();
    auto plane = [&](std::vector<double>& a) {
        if constexpr(std::endian::native == std::endian::little) {
            std::memcpy(a.data(),p,8*n);
            p += 8*n;
        } else for(auto& v:a) v = next();
    };
    for(auto f:shore) plane(sim.*f.member);
    for(auto f:water) plane(grid.*f.member);
    for(auto f:materials) for(auto& m:sim.material) m.*f.member = next();
    for(auto& m:sim.material) {
        Byte flags = *p++;
        m.rock = flags&1; m.erodible = flags&2; m.gravel = flags&4; m.obstacle = flags&8;
    }
    sim.params.reactions.clear();
    return true;
}
} // namespace tl
