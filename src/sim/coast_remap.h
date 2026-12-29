#pragma once
// Frame-boundary transfer of the five dynamic coast planes. The coarse and
// fine grids share the same 2 m block boundaries, including at the shoreline.
#include "sim/coast_contract.h"
#include "sim/cpu_coast_archive.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <type_traits>

namespace tl {
namespace coast_remap {

using Sim = phys::CoastalSim;
inline constexpr int blocksX = SWASH_NX/8, blocksZ = SWASH_NZ/8;
static_assert(3*blocksX==COAST_CPU_NX && 3*blocksZ==COAST_CPU_NZ);
static_assert(8*blocksX==SWASH_NX && 8*blocksZ==SWASH_NZ);

// Waterborne inventories come first. Bed change and stranded gas stay
// fixed to the ground. The last four scalars are area means.
enum Field {
    H, Qx, Qz, Sediment, Tke, Thick, Raft, Gas, Bubbles, Surface, Age, Dx, Dz,
    Stranded, BedChange, Foam, Wet, Compact, Armour, Count
};
using Cell = std::array<double,Count>;

inline bool ready(const Sim& s) {
    return s.nx==COAST_CPU_NX && s.ny==COAST_CPU_NZ &&
           s.x0==SWASH_X0 && s.z0==SWASH_Z0 && std::abs(s.cell-COAST_CPU_CELL)<1e-7 &&
           cpu_coast_archive::ready(s,std::size_t(s.nx)*s.ny);
}

template<class Float>
inline bool validPlanes(const std::array<Float*,5>& planes, const float* terrain) {
    constexpr auto bytes = std::uintptr_t(SWASH_NX)*SWASH_NZ*4*sizeof(float);
    for (int i=0; i<5; ++i) {
        if (!planes[i]) return false;
        if constexpr (std::is_const_v<Float>) continue; // read-only planes may share zero data
        const auto a = reinterpret_cast<std::uintptr_t>(planes[i]);
        for (int j=-1; j<i; ++j) {
            if (j<0 && !terrain) continue;
            const auto b = reinterpret_cast<std::uintptr_t>(j<0 ? terrain : planes[j]);
            if (a<b ? b-a<bytes : a-b<(j<0 ? bytes/4 : bytes)) return false;
        }
    }
    return true;
}

// Intersection of the CPU and image ranges. Comparison pairs also reject
// NaNs and infinities. A dry cell may legitimately retain bubbles and sand.
inline bool valid(const Cell& c) {
    return c[H]>=0 && c[H]<=1e4 &&
           std::abs(c[Qx])<1e8 && std::abs(c[Qz])<1e8 &&
           std::abs(c[Qx])<=1e4*c[H] && std::abs(c[Qz])<=1e4*c[H] &&
           c[Sediment]>=0 && c[Sediment]<1e8 && c[Tke]>=0 && c[Tke]<=1e9 &&
           c[Thick]>=0 && c[Thick]<=1e6 && c[Raft]>=0 && c[Raft]<=1e6 &&
           c[Gas]>=0 && c[Gas]<=1e6 && c[Bubbles]>=0 && c[Bubbles]<1e20 &&
           c[Surface]>=0 && c[Surface]<1e20 && c[Age]>=0 && c[Age]<=1e14 &&
           std::abs(c[Dx])<1e8 && std::abs(c[Dz])<1e8 &&
           c[Stranded]>=0 && c[Stranded]<=1e9 && std::abs(c[BedChange])<=1e4 &&
           c[Foam]>=0 && c[Foam]<=1e4 && c[Wet]>=0 && c[Wet]<=1.0001f &&
           c[Compact]>=0 && c[Compact]<=1.0001f && c[Armour]>=0 && c[Armour]<=1.0001f;
}

inline Cell readCpu(const Sim& s, int k) {
    const auto& g = *s.grid;
    return {g.h[k],g.qx[k],g.qy[k],s.sediment[k],s.tke[k],g.Ft[k],g.Fr[k],
            g.Gb[k],g.Nb[k],g.Ns[k],g.foamAge[k],s.foamDx[k],s.foamDz[k],
            s.stranded[k],g.bed[k]-s.baseElev[k],g.foam[k],s.wetness[k],
            s.compaction[k],s.armour[k]};
}

inline void writeCpu(Sim& s, int k, const Cell& c) {
    auto& g = *s.grid;
    g.h[k]=c[H]; g.qx[k]=c[Qx]; g.qy[k]=c[Qz]; g.foam[k]=c[Foam];
    s.wetness[k]=c[Wet]; s.sediment[k]=c[Sediment]; s.stranded[k]=c[Stranded];
    s.tke[k]=c[Tke]; g.Ft[k]=c[Thick]; g.Fr[k]=c[Raft]; g.Gb[k]=c[Gas];
    g.Nb[k]=c[Bubbles]; g.Ns[k]=c[Surface]; g.foamAge[k]=c[Age];
    s.foamDx[k]=c[Dx]; s.foamDz[k]=c[Dz];
    g.bed[k]=s.baseElev[k]+c[BedChange];
    s.compaction[k]=c[Compact]; s.armour[k]=c[Armour];
}

// Exact overlap lengths on a 24 by 24 subgrid within each common block.
// S and D are source and destination cells per side. Source width is D.
template<int S,int D>
constexpr auto overlaps() {
    struct Entry { int source; double weight; };
    struct Row { int count=0; Entry entry[4]{}; };
    std::array<Row,D> rows{};
    for (int i=0; i<D; ++i) for (int j=0; j<S; ++j) {
        const int length = std::min((i+1)*S,(j+1)*D)-std::max(i*S,j*D);
        if (length>0) rows[i].entry[rows[i].count++] = {j,double(length)/S};
    }
    return rows;
}

// Fit depths to the wet free surface on the new bed. One offset per
// connected wet patch enforces its original volume. Remove emerged cells
// from the solve until the remaining depths are positive. Carried mass
// and momentum follow the displaced water, including at newly exposed rocks.
template<int D>
inline void balance(Cell* cells, double* depth) {
    constexpr int n = D*D;
    bool visited[n]{};
    for (int first=0; first<n; ++first) {
        if (visited[first] || cells[first][H]==0) continue;
        int group[n], count=0;
        auto visit = [&](int k) {
            if (!visited[k] && cells[k][H]>0) {
                visited[k]=true;
                group[count++]=k;
            }
        };
        visit(first);
        for (int p=0; p<count; ++p) {
            const int k = group[p];
            if (k%D) visit(k-1);
            if (k%D<D-1) visit(k+1);
            if (k>=D) visit(k-D);
            if (k<n-D) visit(k+D);
        }
        if (count==1) continue;
        double volume = 0;
        for (int p=0; p<count; ++p) volume += cells[group[p]][H];
        int active = count;
        while (active>1) {
            double sum=0;
            for (int p=0; p<active; ++p) sum += depth[group[p]];
            const double shift = (volume-sum)/active;
            const int before = active;
            for (int p=active-1; p>=0 && active>1; --p) {
                if (depth[group[p]]+shift>0) continue;
                depth[group[p]]=0;
                std::swap(group[p],group[--active]);
            }
            if (active==before) {
                for (int p=0; p<active; ++p) depth[group[p]] += shift;
                break;
            }
        }
        if (active==1) depth[group[0]]=volume;
        double give=0, receive=0;
        for (int p=0; p<count; ++p) {
            const int k=group[p];
            const double extra = cells[k][H]-depth[k];
            give += std::max(0.0,extra);
            receive += std::max(0.0,-extra);
        }
        if (!(give>0 && receive>0)) continue;
        Cell pool{};
        for (int p=0; p<count; ++p) {
            const int k=group[p];
            auto& c=cells[k];
            if (depth[k]>=c[H]) continue;
            const double keep=depth[k]/c[H];
            for (int f=Qx; f<Stranded; ++f) {
                const double retained=c[f]*keep;
                pool[f] += c[f]-retained;
                c[f]=retained;
            }
            c[H]=depth[k];
        }
        for (int p=0; p<count; ++p) {
            const int k=group[p];
            auto& c=cells[k];
            if (depth[k]<=c[H]) continue;
            const double share=(depth[k]-c[H])/receive;
            for (int f=Qx; f<Stranded; ++f) c[f] += pool[f]*share;
            c[H] += give*share;
        }
    }
}

template<int S,int D,class Read,class Base,class Write>
inline bool convert(double areaRatio, bool terrain, Read read, Base base, Write write) {
    constexpr auto weights=overlaps<S,D>();
    // Validate every input and result before the first store. The second
    // pass avoids allocating another full-resolution five-plane snapshot.
    for (int pass=0; pass<2; ++pass)
    for (int bz=0; bz<blocksZ; ++bz) for (int bx=0; bx<blocksX; ++bx) {
        Cell in[S*S], out[D*D]{};
        double level[S*S]{}, depth[D*D]{};
        for (int j=0; j<S; ++j) for (int i=0; i<S; ++i) {
            const int k=j*S+i, global=(bz*S+j)*blocksX*S+bx*S+i;
            auto& c=in[k];
            double bed=0;
            c=read(global,bed);
            if (!pass && (!valid(c) || !(std::abs(bed)<=1e9))) return false;
            level[k]=bed+c[BedChange]+c[H];
            // Convert intensive properties to moments of their carriers.
            c[Tke]*=c[H];
            const double surface=c[Thick]+c[Raft];
            c[Age]*=surface; c[Dx]*=surface; c[Dz]*=surface;
        }
        for (int j=0; j<D; ++j) for (int i=0; i<D; ++i) {
            const int k=j*D+i;
            Cell& c=out[k];
            double wet=0, eta=0;
            for (int y=0; y<weights[j].count; ++y)
            for (int x=0; x<weights[i].count; ++x) {
                const auto a=weights[i].entry[x], b=weights[j].entry[y];
                const int q=b.source*S+a.source;
                const double w=a.weight*b.weight;
                for (int f=0; f<Count; ++f) c[f]+=in[q][f]*w;
                if (terrain && in[q][H]>0) { wet+=w; eta+=w*level[q]; }
            }
            // The CPU spacing is stored as a rounded float (2/3 metre).
            for (int f=0; f<Foam; ++f) c[f]*=areaRatio;
            const int global=(bz*D+j)*blocksX*D+bx*D+i;
            const double bed=base(global);
            if (!pass && !(std::abs(bed)<=1e9 && std::abs(bed+c[BedChange])<=1e9)) return false;
            if (wet>0) depth[k]=eta/wet-(bed+c[BedChange]);
        }
        if (terrain) balance<D>(out,depth);
        for (int j=0; j<D; ++j) for (int i=0; i<D; ++i) {
            Cell& c=out[j*D+i];
            c[Tke]=c[H]>0 ? c[Tke]/c[H] : 0;
            const double surface=c[Thick]+c[Raft];
            for (int f=Age; f<=Dz; ++f) c[f]=surface>0 ? c[f]/surface : 0;
            for (int f=Wet; f<=Armour; ++f) c[f]=std::clamp(c[f],0.0,1.0);
            if (!pass) {
                // Check the representable result as well as the source.
                // A subnormal depth could disappear while a flux remains.
                if constexpr (D==8) for (double& v:c) v=static_cast<float>(v);
                if (!valid(c)) return false;
            }
            if (pass) write((bz*D+j)*blocksX*D+bx*D+i,c);
        }
    }
    return true;
}

} // namespace coast_remap

// The optional fine-grid base is the elevation image including rock tops.
// Without it only geometric overlap is used. Each plane must cover
// SWASH_NX * SWASH_NZ RGBA pixels and stay stable until the call returns.
[[nodiscard]] inline bool lowerCoast(phys::CoastalSim& dest,
        const std::array<const float*,5>& gpu, const float* gpuBaseElev=nullptr) {
    using namespace coast_remap;
    if (!ready(dest) || !validPlanes(gpu,gpuBaseElev)) return false;
    const double ratio=64*swashCellArea()/(9*dest.cell*dest.cell);
    return convert<8,3>(ratio,gpuBaseElev!=nullptr,[&](int k,double& base) -> Cell {
        if (gpuBaseElev) base=gpuBaseElev[k];
        const int p=k*4;
        const auto *st=gpu[0]+p, *bd=gpu[1]+p, *fm=gpu[2]+p, *fa=gpu[3]+p, *sh=gpu[4]+p;
        // The CPU has a single wetness field. Preserve the canonical shore
        // film in canonical mode and the solver's pore value in legacy mode.
        const bool goodWet=bd[0]>=0 && bd[0]<=1.0001f && sh[0]>=0 && sh[0]<=1.0001f;
        const float wet=goodWet ? (dest.params.canonical ? sh[0] : bd[0]) : -1;
        return {st[0],st[1],st[2],bd[1],bd[3],fm[0],fm[1],fm[2],fm[3],fa[2],
                fa[3],fa[0],fa[1],bd[2],sh[1],st[3],wet,sh[2],sh[3]};
    },[&](int k){ return dest.baseElev[k]; },
      [&](int k,const Cell& c){ writeCpu(dest,k,c); });
}

[[nodiscard]] inline bool raiseCoast(const phys::CoastalSim& src,
        const std::array<float*,5>& gpu, const float* gpuBaseElev=nullptr) {
    using namespace coast_remap;
    if (!ready(src) || !validPlanes(gpu,gpuBaseElev)) return false;
    const double ratio=9*src.cell*src.cell/(64*swashCellArea());
    return convert<3,8>(ratio,gpuBaseElev!=nullptr,[&](int k,double& base) {
        base=src.baseElev[k];
        return readCpu(src,k);
    },[&](int k){ return gpuBaseElev ? gpuBaseElev[k] : 0.0; },
    [&](int k,const Cell& c) {
        const int p=k*4;
        auto *st=gpu[0]+p, *bd=gpu[1]+p, *fm=gpu[2]+p, *fa=gpu[3]+p, *sh=gpu[4]+p;
        st[0]=float(c[H]); st[1]=float(c[Qx]); st[2]=float(c[Qz]); st[3]=float(c[Foam]);
        bd[0]=float(c[Wet]); bd[1]=float(c[Sediment]); bd[2]=float(c[Stranded]); bd[3]=float(c[Tke]);
        fm[0]=float(c[Thick]); fm[1]=float(c[Raft]); fm[2]=float(c[Gas]); fm[3]=float(c[Bubbles]);
        fa[0]=float(c[Dx]); fa[1]=float(c[Dz]); fa[2]=float(c[Surface]); fa[3]=float(c[Age]);
        sh[0]=float(c[Wet]); sh[1]=float(c[BedChange]); sh[2]=float(c[Compact]); sh[3]=float(c[Armour]);
    });
}

} // namespace tl
