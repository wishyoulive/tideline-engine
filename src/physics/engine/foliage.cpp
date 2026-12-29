// Engine-owned procedural foliage: cellular tissue growth, physiology, biomechanics and weather response.
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace tl::phys {
namespace fol {
namespace {

constexpr double PI = 3.14159265358979323846;
inline double clampd(double v, double a, double b){ return v < a ? a : (v > b ? b : v); }
inline double sat(double v){ return clampd(v, 0.0, 1.0); }
inline double smooth(double a, double b, double x){
    if(b <= a) return x >= b ? 1.0 : 0.0;
    double t = sat((x - a) / (b - a));
    return t * t * (3.0 - 2.0 * t);
}

struct V3d { double x=0, y=0, z=0; };
inline V3d operator+(V3d a, V3d b){ return {a.x+b.x, a.y+b.y, a.z+b.z}; }
inline V3d operator-(V3d a, V3d b){ return {a.x-b.x, a.y-b.y, a.z-b.z}; }
inline V3d operator*(V3d a, double s){ return {a.x*s, a.y*s, a.z*s}; }
inline double dot(V3d a, V3d b){ return a.x*b.x + a.y*b.y + a.z*b.z; }
inline V3d cross(V3d a, V3d b){ return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x}; }
inline double len(V3d a){ return std::sqrt(dot(a, a)); }
inline V3d norm(V3d a){ double l = len(a); return l > 1e-12 ? a * (1.0 / l) : V3d{0.0, 1.0, 0.0}; }

struct Q { double x=0, y=0, z=0, w=1; };
inline Q qmul(Q a, Q b){
    return { a.w*b.x + a.x*b.w + a.y*b.z - a.z*b.y,
             a.w*b.y - a.x*b.z + a.y*b.w + a.z*b.x,
             a.w*b.z + a.x*b.y - a.y*b.x + a.z*b.w,
             a.w*b.w - a.x*b.x - a.y*b.y - a.z*b.z };
}
inline Q qconj(Q q){ return {-q.x, -q.y, -q.z, q.w}; }
inline Q qnorm(Q q){ double l = std::sqrt(q.x*q.x + q.y*q.y + q.z*q.z + q.w*q.w); if(l < 1e-15) return {0,0,0,1}; double k = 1.0/l; return {q.x*k,q.y*k,q.z*k,q.w*k}; }
inline V3d qrot(Q q, V3d v){
    V3d u{q.x, q.y, q.z};
    V3d t = cross(u, v) * 2.0;
    return v + t * q.w + cross(u, t);
}
inline Q qaxis(double ax, double ay, double az, double ang){
    double s = std::sin(ang * 0.5), c = std::cos(ang * 0.5);
    double l = std::sqrt(ax*ax + ay*ay + az*az);
    if(l < 1e-12) return {0,0,0,1};
    return qnorm({ax/l*s, ay/l*s, az/l*s, c});
}
Q qFromYTo(V3d dir){
    dir = norm(dir);
    double d = clampd(dir.y, -1.0, 1.0);
    if(d > 0.999999) return {0,0,0,1};
    if(d < -0.999999) return {1,0,0,0};
    V3d axis = cross(V3d{0,1,0}, dir);
    double ang = std::acos(d);
    return qaxis(axis.x, axis.y, axis.z, ang);
}
Q qFromNode(const double q[4]){ return qnorm({q[0],q[1],q[2],q[3]}); }
void qToNode(Q q, double out[4]){ q = qnorm(q); out[0]=q.x; out[1]=q.y; out[2]=q.z; out[3]=q.w; }
Q qEulerXYZ(double rx, double ry, double rz){
    return qmul(qmul(qaxis(0,0,1,rz), qaxis(0,1,0,ry)), qaxis(1,0,0,rx));
}
Q qFromZY(V3d zAxis, V3d approxY){
    V3d z = norm(zAxis);
    V3d y = approxY - z * dot(approxY, z);
    if(len(y) < 1e-5){
        V3d alt{1.0, 0.0, 0.0};
        if(std::fabs(z.x) > 0.8) alt = V3d{0.0, 1.0, 0.0};
        y = alt - z * dot(alt, z);
    }
    y = norm(y);
    V3d x = norm(cross(y, z));
    // rotation matrix columns x,y,z -> quaternion
    double m00=x.x, m01=y.x, m02=z.x;
    double m10=x.y, m11=y.y, m12=z.y;
    double m20=x.z, m21=y.z, m22=z.z;
    double tr = m00 + m11 + m22;
    Q q;
    if(tr > 0.0){
        double S = std::sqrt(tr + 1.0) * 2.0;
        q.w = 0.25 * S;
        q.x = (m21 - m12) / S; q.y = (m02 - m20) / S; q.z = (m10 - m01) / S;
    } else if(m00 > m11 && m00 > m22){
        double S = std::sqrt(1.0 + m00 - m11 - m22) * 2.0;
        q.w = (m21 - m12) / S; q.x = 0.25 * S; q.y = (m01 + m10) / S; q.z = (m02 + m20) / S;
    } else if(m11 > m22){
        double S = std::sqrt(1.0 + m11 - m00 - m22) * 2.0;
        q.w = (m02 - m20) / S; q.x = (m01 + m10) / S; q.y = 0.25 * S; q.z = (m12 + m21) / S;
    } else {
        double S = std::sqrt(1.0 + m22 - m00 - m11) * 2.0;
        q.w = (m10 - m01) / S; q.x = (m02 + m20) / S; q.y = (m12 + m21) / S; q.z = 0.25 * S;
    }
    return qnorm(q);
}
Q qslerp(Q a, Q b, double t){
    double d = a.x*b.x + a.y*b.y + a.z*b.z + a.w*b.w;
    if(d < 0.0){ b = {-b.x, -b.y, -b.z, -b.w}; d = -d; }
    d = clampd(d, -1.0, 1.0);
    if(d > 0.9995) return qnorm({a.x+(b.x-a.x)*t, a.y+(b.y-a.y)*t, a.z+(b.z-a.z)*t, a.w+(b.w-a.w)*t});
    double th0 = std::acos(d), th = th0 * t;
    double s0 = std::sin(th0 - th) / std::sin(th0), s1 = std::sin(th) / std::sin(th0);
    return qnorm({a.x*s0+b.x*s1, a.y*s0+b.y*s1, a.z*s0+b.z*s1, a.w*s0+b.w*s1});
}

struct Rng {
    uint64_t s;
    explicit Rng(uint32_t seed) : s((uint64_t)seed * 2862933555777941757ull + 3037000493ull) {}
    uint32_t nextu(){ s ^= s >> 12; s ^= s << 25; s ^= s >> 27; return (uint32_t)((s * 2685821657736338717ull) >> 32); }
    double unit(){ return (double)(nextu() & 0xFFFFFFu) / 16777216.0; }
    double range(double a, double b){ return a + (b - a) * unit(); }
};

uint32_t addCell(Plant& p, CellType type, uint32_t node, uint32_t leaf, double vol, double wall, double water, double chl){
    PlantCell c;
    c.type = type; c.node = node; c.leaf = leaf;
    c.volume = std::max(vol, 1e-14); c.targetVolume = c.volume;
    c.wall = clampd(wall, 0.0, 1.0);
    c.water = clampd(water, 0.0, 1.0);
    c.chlorophyll = clampd(chl, 0.0, 1.0);
    c.turgorPa = 4.0e5 * c.water * c.wall;
    p.cells.push_back(c);
    return (uint32_t)(p.cells.size() - 1);
}

void tagNodeCells(Plant& p, uint32_t node, uint32_t first, uint32_t count){
    if(node < p.nodes.size()){ p.nodes[node].firstCell = first; p.nodes[node].cellCount = count; }
}
void tagLeafCells(Plant& p, uint32_t leaf, uint32_t first, uint32_t count){
    auto& blade=p.leaves[leaf];
    blade.firstCell=first;
    blade.cellCount=count;
    tagNodeCells(p,blade.node,first,count);
}

void addStemTissueCells(Plant& p, uint32_t node, double length, double r0, double r1, double woodFrac){
    double r = 0.5 * (r0 + r1);
    double vol = PI * r * r * std::max(0.02, length);
    uint32_t first = (uint32_t)p.cells.size();
    // concentric tissue rings: xylem core, phloem, bark, apical meristem
    int rings = 3;
    for(int i = 0; i < rings; ++i)
        addCell(p, CellType::Xylem, node, 0xFFFFFFFFu, vol * 0.42 / rings, clampd(woodFrac * (0.85 + 0.1 * i), 0.05, 0.98), 0.82, 0.0);
    addCell(p, CellType::Phloem, node, 0xFFFFFFFFu, vol * 0.12, 0.25, 0.86, 0.0);
    addCell(p, CellType::Bark, node, 0xFFFFFFFFu, vol * 0.18, 0.35, 0.74, 0.0);
    addCell(p, CellType::Bark, node, 0xFFFFFFFFu, vol * 0.10, 0.35, 0.74, 0.0);
    addCell(p, CellType::Meristem, node, 0xFFFFFFFFu, vol * 0.025, 0.12, 0.92, 0.0);
    tagNodeCells(p, node, first, (uint32_t)p.cells.size() - first);
}

void addRootCells(Plant& p, uint32_t node, double length, double radius){
    double vol = PI * radius * radius * std::max(0.05, length);
    uint32_t first = (uint32_t)p.cells.size();
    addCell(p, CellType::Root, node, 0xFFFFFFFFu, vol * 0.5, 0.30, 0.90, 0.0);
    addCell(p, CellType::Root, node, 0xFFFFFFFFu, vol * 0.35, 0.25, 0.90, 0.0);
    addCell(p, CellType::RootHair, node, 0xFFFFFFFFu, vol * 0.12, 0.10, 0.94, 0.0);
    addCell(p, CellType::RootHair, node, 0xFFFFFFFFu, vol * 0.12, 0.10, 0.94, 0.0);
    tagNodeCells(p, node, first, (uint32_t)p.cells.size() - first);
}

void addLeafTissueCells(Plant& p, uint32_t leafIdx, LeafShape shape, double area, double thickness){
    Leaf& lf = p.leaves[leafIdx];
    double vol = std::max(area, 1e-5) * std::max(thickness, 4e-4);
    uint32_t first = (uint32_t)p.cells.size();
    if(shape == LeafShape::FlowerCluster){
        // petal epidermis cells (pigment) + a few mesophyll/epidermis cells
        for(int i = 0; i < 3; ++i) addCell(p, CellType::Petal, lf.node, leafIdx, vol * 0.22, 0.18, 0.90, 0.06);
        addCell(p, CellType::Epidermis, lf.node, leafIdx, vol * 0.12, 0.35, 0.85, 0.04);
        tagLeafCells(p, leafIdx, first, (uint32_t)p.cells.size() - first);
        return;
    }
    if(shape == LeafShape::SeedHead || shape == LeafShape::CoconutCluster || shape == LeafShape::PineCone){
        // storage/fruit cells with low chlorophyll + protective epidermis
        int nf = (shape == LeafShape::CoconutCluster) ? 5 : 3;
        for(int i = 0; i < nf; ++i) addCell(p, CellType::Fruit, lf.node, leafIdx, vol * (0.85 / (double)nf), 0.42, 0.82, 0.04);
        addCell(p, CellType::Epidermis, lf.node, leafIdx, vol * 0.12, 0.55, 0.74, 0.02);
        tagLeafCells(p, leafIdx, first, (uint32_t)p.cells.size() - first);
        return;
    }
    double chl = (shape == LeafShape::PineCluster) ? 0.82 : 0.74;
    // palisade (light capture), spongy mesophyll (gas exchange), epidermis (protection/wetness)
    for(int i = 0; i < 2; ++i)
        addCell(p, CellType::Palisade, lf.node, leafIdx, vol * 0.24, 0.30, 0.86, chl);
    for(int i = 0; i < 2; ++i)
        addCell(p, CellType::Spongy, lf.node, leafIdx, vol * 0.15, 0.18, 0.88, chl * 0.55);
    addCell(p, CellType::Epidermis, lf.node, leafIdx, vol * 0.09, 0.42, 0.78, 0.05);
    tagLeafCells(p, leafIdx, first, (uint32_t)p.cells.size() - first);
}

int addNode(Plant& p, int parent, NodeKind kind, double length, double r0, double r1,
            V3d attachLocal, Q restQuat, double dragArea, double leafIdx = -1){
    SkeletonNode n;
    n.parent = parent;
    n.kind = kind;
    n.length = length; n.radiusBase = r0; n.radiusTip = r1;
    n.attach[0] = attachLocal.x; n.attach[1] = attachLocal.y; n.attach[2] = attachLocal.z;
    qToNode(restQuat, n.restQuat);
    n.dragArea = dragArea; n.effectiveDrag = dragArea;
    n.leafIndex = leafIdx >= 0 ? (uint32_t)leafIdx : 0xFFFFFFFFu;
    double mass = 650.0 * PI * (0.5*(r0+r1)) * (0.5*(r0+r1)) * length;
    n.massKg = std::max(1e-5, mass);
    if(kind == NodeKind::Leaf) n.massKg = std::max(1e-5, mass * 0.15);
    // effective stiffness from a typical plant tissue E ~ 0.05-1.2 GPa scaled by radius^4
    double E = (kind == NodeKind::Root) ? 3.0e6 : 1.5e7;
    double I = PI * std::pow(std::max(r0, r1), 4.0) * 0.25;
    n.stiffness = std::max(1e-3, E * I / std::max(length, 0.05));
    n.damping = (kind == NodeKind::Leaf) ? 0.55 : 0.20;
    // rupture bending moment from cell-wall strength (~4.5 MPa effective stem wood incl. decay)
    n.maxStress = std::max(1e-4, 3.75e5 * PI * std::pow(std::max(0.5*(r0+r1), 0.001), 3.0) * 0.25);
    n.woodFrac = 0.55;
    n.turgor = 1.0; n.health = 1.0;
    p.nodes.push_back(n);
    return (int)(p.nodes.size() - 1);
}

int addRootBase(Plant& p, Rng& rng, int count, double lengthMin, double lengthMax, double radius){
    int first = -1;
    for(int i = 0; i < count; ++i){
        double az = 6.2831853 * ((double)i / (double)count + rng.range(-0.15, 0.15));
        V3d dir{std::sin(az) * rng.range(0.25, 0.65), -1.0, std::cos(az) * rng.range(0.25, 0.65)};
        double len = rng.range(lengthMin, lengthMax);
        V3d attach{std::sin(az) * radius * 0.8, -0.02, std::cos(az) * radius * 0.8};
        int node = addNode(p, -1, NodeKind::Root, len, radius, radius * 0.4, attach, qFromYTo(dir), 0.0);
        addRootCells(p, (uint32_t)node, len, radius);
        p.nodes[node].dragArea = 0.0;
        if(first < 0) first = node;
    }
    return first;
}

int addLeaf(Plant& p, int parentNode, LeafShape shape, double length, double width, double thickness,
            double pitch, double yaw, double attachFrac, Rng& rng, double areaOverride = -1.0){
    // local direction in parent frame (parent +Y is shoot axis): pitch from +Y toward horizontal
    V3d ld{std::sin(pitch) * std::cos(yaw), std::cos(pitch), std::sin(pitch) * std::sin(yaw)};
    V3d attach{0.0, p.nodes[parentNode].length * attachFrac, 0.0};
    Leaf lf;
    lf.shape = shape;
    lf.length = length; lf.width = width; lf.thickness = thickness;
    lf.restPitch = pitch; lf.restYaw = yaw;
    double area = areaOverride > 0.0 ? areaOverride : (shape == LeafShape::PalmFrond ? length * width * 0.52 :
                  (shape == LeafShape::GrassBlade ? length * width * 0.62 : length * width * 0.68));
    lf.area = area;
    lf.turgor = 1.0; lf.chlorophyll = 0.78; lf.senescence = 0.0; lf.health = 1.0;
    lf.wetness = 0.0; lf.carbon = 0.0; lf.damage = 0.0;
    lf.flutterPhase = rng.range(0.0, 6.2831853);
    lf.alive = true; lf.abscised = false;
    int idx = (int)p.leaves.size();
    p.leaves.push_back(lf);
    // The upper face (+Z) points towards the shoot tip in the parent
    // frame. Fixing roll also keeps photosynthesis and the rendered normal
    // in agreement at every azimuth. Clusters have no preferred face.
    const bool planar = shape==LeafShape::PalmFrond || shape==LeafShape::GrassBlade ||
                        shape==LeafShape::BroadLeaf;
    const Q basis = planar && std::abs(ld.y)<0.99999 ?
        qFromZY(V3d{0,1,0}-ld*ld.y,ld) : qFromYTo(ld);
    int node = addNode(p, parentNode, NodeKind::Leaf, length, 0.006, 0.0015, attach, basis,
                       area * 0.34, idx);
    p.leaves[idx].node = node;
    p.nodes[node].woodFrac = 0.10;
    p.nodes[node].stiffness *= 0.02;
    p.nodes[node].maxStress = 1e9;
    addLeafTissueCells(p, (uint32_t)idx, shape, area, thickness);
    return idx;
}

int countShape(const Plant& p, LeafShape shape){
    int n = 0;
    for(const auto& lf : p.leaves) if(lf.shape == shape) n++;
    return n;
}

// ------------------------------------------------------------------------- cellular growth / architecture
struct GrowthState {
    int stage = 0;
    int stemCursor = 0;
    int baseStem = -1;
    std::vector<int> branchTips;
};

double cellCarbonCost(Species sp, NodeKind kind, double length, double radius){
    double vol = PI * radius * radius * length;
    double cost = vol * 650.0 * 0.45; // structural dry carbon ~45% of wood mass
    if(kind == NodeKind::Leaf) cost *= 0.15;
    if(sp == Species::DuneGrass) cost *= 0.5;
    return std::max(1e-7, cost);
}

void buildPalmStep(Plant& p, GrowthState& gs, Rng& rng, int trunkTarget, int frondTarget){
    if((int)p.nodes.size() == 0 || gs.stage == 0){
        addRootBase(p, rng, 4 + (int)(rng.unit() * 3.0), 0.35, 0.65, 0.035);
        // first trunk internode
        double len = rng.range(0.45, 0.62);
        double lean = rng.range(0.02, 0.12);
        Q q = qEulerXYZ(lean * rng.range(-1,1), rng.range(0, 6.283), lean * rng.range(-1,1));
        int n = addNode(p, -1, NodeKind::Stem, len, 0.20, 0.185, V3d{0, 0.02, 0}, q, 0.04);
        addStemTissueCells(p, (uint32_t)n, len, 0.20, 0.185, 0.72);
        gs.stage = 1; gs.stemCursor = n;
        return;
    }
    if(gs.stage == 1){
        int parent = gs.stemCursor;
        int count = 1;
        for(size_t i = 0; i < p.nodes.size(); ++i) if(p.nodes[i].kind == NodeKind::Stem) count++;
        if(count < trunkTarget){
            double t = (double)count / (double)std::max(1, trunkTarget);
            double len = rng.range(0.48, 0.66) * (1.0 - 0.25 * t);
            double r0 = 0.20 * (1.0 - 0.36 * t), r1 = r0 * (0.90 - 0.03 * t);
            double lean = rng.range(0.03, 0.16);
            Q q = qEulerXYZ(lean * rng.range(-0.6, 0.6), rng.range(-0.5, 0.5), lean * rng.range(-0.8, 0.8));
            int n = addNode(p, parent, NodeKind::Stem, len, r0, r1, V3d{0, p.nodes[parent].length, 0}, q, 0.03);
            addStemTissueCells(p, (uint32_t)n, len, r0, r1, 0.74);
            gs.stemCursor = n;
        } else {
            gs.stage = 2;
        }
        return;
    }
    if(gs.stage == 2){
        int parent = gs.stemCursor;
        int fronds = 0;
        for(size_t i = 0; i < p.leaves.size(); ++i) fronds++;
        if(fronds < frondTarget){
            // phyllotaxis spiral around crown
            double yaw = fronds * 2.39996323 + rng.range(-0.18, 0.18);
            double pitch = (fronds < 4) ? rng.range(0.35, 0.80) : rng.range(0.95, 1.48); // older lower fronds droop
            if(fronds < 2) pitch = rng.range(0.30, 0.68);
            double len = rng.range(2.9, 4.4) * (1.0 - 0.10 * (fronds / (double)std::max(1, frondTarget)));
            double wid = len * rng.range(0.27, 0.35);
            addLeaf(p, parent, LeafShape::PalmFrond, len, wid, 0.0022, pitch, yaw, 0.92, rng);
            // crown bole cells around attachment (short petiole tissue)
            int pn = (int)p.nodes.size() - 1;
            p.nodes[pn].woodFrac = 0.15;
        } else {
            gs.stage = 3;
        }
        return;
    }
    if(gs.stage == 3){
        int nuts = countShape(p, LeafShape::CoconutCluster);
        if(nuts < 2){
            double yaw = rng.range(0.0, 6.2831853);
            int idx = addLeaf(p, gs.stemCursor, LeafShape::CoconutCluster, rng.range(0.38, 0.55), 0.30, 0.004,
                               rng.range(1.15, 1.48), yaw, 0.70, rng, 0.035);
            p.leaves[(size_t)idx].chlorophyll = 0.16;
        } else {
            gs.stage = 4;
        }
    }
}

void buildPineStep(Plant& p, GrowthState& gs, Rng& rng, int trunkTarget, int branchTarget){
    if((int)p.nodes.size() == 0 || gs.stage == 0){
        addRootBase(p, rng, 4 + (int)(rng.unit() * 2.0), 0.35, 0.75, 0.032);
        double len = rng.range(0.55, 0.72);
        int n = addNode(p, -1, NodeKind::Stem, len, 0.17, 0.155, V3d{0, 0.0, 0}, qEulerXYZ(0.02, rng.range(0,6.28), 0.02), 0.035);
        addStemTissueCells(p, (uint32_t)n, len, 0.17, 0.155, 0.82);
        gs.stage = 1; gs.stemCursor = n;
        return;
    }
    if(gs.stage == 1){
        int stems = 0; for(size_t i=0;i<p.nodes.size();++i) if(p.nodes[i].kind==NodeKind::Stem) stems++;
        if(stems < trunkTarget){
            int parent = gs.stemCursor;
            double t = (double)stems / (double)std::max(1, trunkTarget);
            double len = rng.range(0.50, 0.68);
            double r0 = 0.17 * (1.0 - 0.55 * t), r1 = r0 * 0.90;
            Q q = qEulerXYZ(rng.range(-0.09,0.09), 0.0, rng.range(-0.09,0.09));
            int n = addNode(p, parent, NodeKind::Stem, len, r0, r1, V3d{0, p.nodes[parent].length, 0}, q, 0.035);
            addStemTissueCells(p, (uint32_t)n, len, r0, r1, 0.82);
            gs.stemCursor = n;
            // lateral branches on upper trunk nodes
            if(stems >= 2 && stems < trunkTarget){
                int nb = 3 + (int)(rng.unit() * 2.0);
                for(int b = 0; b < nb; ++b){
                    double yaw = (6.2831853 * b / nb) + rng.range(-0.35, 0.35);
                    double tilt = rng.range(0.95, 1.25) * (1.0 - 0.15 * t);
                    V3d dir{std::sin(tilt) * std::cos(yaw), std::cos(tilt), std::sin(tilt) * std::sin(yaw)};
                    double bl = rng.range(1.0, 2.0) * (1.15 - 0.55 * t);
                    double br = 0.035 * (1.0 - 0.35 * t);
                    int bn = addNode(p, n, NodeKind::Branch, bl, br, br * 0.45, V3d{0, p.nodes[n].length * rng.range(0.25, 0.9), 0},
                                     qFromYTo(dir), 0.04);
                    addStemTissueCells(p, (uint32_t)bn, bl, br, br * 0.45, 0.80);
                    gs.branchTips.push_back(bn);
                    // needle clusters along outer half
                    int clusters = 3 + (int)(rng.unit() * 3.0);
                    for(int c = 0; c < clusters; ++c){
                        double yaw2 = rng.range(0, 6.2831853);
                        double pitch = rng.range(0.45, 1.25);
                        double cl = rng.range(0.38, 0.68);
                        addLeaf(p, bn, LeafShape::PineCluster, cl, cl * 0.72, 0.0014, pitch, yaw2,
                                rng.range(0.3, 0.98), rng);
                    }
                }
            }
        } else {
            gs.stage = 2;
        }
        return;
    }
    if(gs.stage == 2){
        // crown shoot + needles
        int clusters = 0; for(size_t i=0;i<p.leaves.size();++i) if(p.leaves[i].shape==LeafShape::PineCluster) clusters++;
        if(clusters < branchTarget){
            double yaw = rng.range(0, 6.2831853), pitch = rng.range(0.15, 0.95);
            double cl = rng.range(0.42, 0.72);
            addLeaf(p, gs.stemCursor, LeafShape::PineCluster, cl, cl * 0.74, 0.0014, pitch, yaw, rng.range(0.55, 0.98), rng);
        } else {
            gs.stage = 3;
        }
        return;
    }
    if(gs.stage == 3){
        int cones = countShape(p, LeafShape::PineCone);
        if(cones < 3){
            int node = gs.branchTips.empty() ? gs.stemCursor : gs.branchTips.back();
            for(int tries = 0; tries < 24; ++tries){
                int cand = (int)(rng.unit() * (double)p.nodes.size()) % (int)p.nodes.size();
                if(p.nodes[cand].kind == NodeKind::Branch){ node = cand; break; }
            }
            int idx = addLeaf(p, node, LeafShape::PineCone, rng.range(0.13, 0.21), 0.095, 0.002,
                              rng.range(0.55, 1.15), rng.range(0.0, 6.2831853), rng.range(0.55, 0.98), rng, 0.018);
            p.leaves[(size_t)idx].chlorophyll = 0.12;
        } else {
            gs.stage = 4;
        }
    }
}

void buildShrubStep(Plant& p, GrowthState& gs, Rng& rng, int stemCount, int leafTarget){
    if((int)p.nodes.size() == 0 || gs.stage == 0){
        addRootBase(p, rng, 3 + (int)(rng.unit() * 2.0), 0.28, 0.55, 0.022);
        int n0 = addNode(p, -1, NodeKind::Stem, 0.30, 0.060, 0.050, V3d{0,0,0}, qFromYTo(V3d{rng.range(-0.2,0.2), 1.0, rng.range(-0.2,0.2)}), 0.03);
        addStemTissueCells(p, (uint32_t)n0, 0.30, 0.060, 0.050, 0.58);
        gs.stage = 1; gs.baseStem = gs.stemCursor = n0;
        return;
    }
    if(gs.stage == 1){
        if((int)gs.branchTips.size() < stemCount){
            const int baseNode = gs.baseStem;
            int bi = (int)gs.branchTips.size();
            double az = 6.2831853 * bi / (double)std::max(1, stemCount - 1) + rng.range(-0.3, 0.3);
            double tilt = rng.range(0.35, 0.80);
            V3d dir{std::sin(tilt) * std::cos(az), std::cos(tilt), std::sin(tilt) * std::sin(az)};
            double len = rng.range(0.42, 0.66);
            int n = addNode(p, baseNode, NodeKind::Branch, len, 0.032, 0.023, V3d{0, 0.06, 0}, qFromYTo(dir), 0.025);
            addStemTissueCells(p, (uint32_t)n, len, 0.028, 0.020, 0.55);
            gs.branchTips.push_back(n);
            gs.stemCursor = n;
        } else {
            gs.stage = 2;
        }
        return;
    }
    if(gs.stage == 2){
        // extend branch tips until each has 4-6 nodes, with leaves
        bool extended = false;
        for(size_t bi = 0; bi < gs.branchTips.size(); ++bi){
            int tip = gs.branchTips[bi];
            if(tip < 0) continue;
            int chain = 0; int cur = tip;
            while(cur >= 0 && p.nodes[cur].kind == NodeKind::Branch){ chain++; cur = p.nodes[cur].parent; }
            if(chain < 6){
                int parent = tip;
                double t = (double)chain / 6.0;
                double len = rng.range(0.30, 0.48) * (1.0 - 0.14*t);
                double r0 = 0.023 * (1.0 - 0.32*t), r1 = r0 * 0.80;
                Q q = qEulerXYZ(rng.range(-0.28, 0.28), rng.range(-0.2, 0.2), rng.range(-0.28, 0.28));
                int n = addNode(p, parent, NodeKind::Branch, len, r0, r1, V3d{0, p.nodes[parent].length, 0}, q, 0.025);
                addStemTissueCells(p, (uint32_t)n, len, r0, r1, 0.60);
                gs.branchTips[bi] = n;
                // 2-4 broad leaves near the branch tip / node
                int nl = 3 + (int)(rng.unit() * 3.0);
                for(int li = 0; li < nl; ++li){
                    double yaw = rng.range(0, 6.2831853);
                    double pitch = rng.range(0.55, 1.35);
                    double ll = rng.range(0.14, 0.25);
                    addLeaf(p, n, LeafShape::BroadLeaf, ll, ll * rng.range(0.62, 0.90), 0.0014, pitch, yaw,
                            rng.range(0.25, 0.95), rng);
                }
                extended = true;
                break;
            }
        }
        if(!extended) gs.stage = 3;
        return;
    }
    if(gs.stage == 3){
        int leaves = (int)p.leaves.size();
        if(leaves < leafTarget && !gs.branchTips.empty()){
            // Keep the seeded draws, with a real tip as fallback in a dense crown.
            int idx = (int)(rng.unit() * (double)p.nodes.size()) % (int)p.nodes.size();
            for(int tries = 0; tries < 8 && p.nodes[idx].kind != NodeKind::Branch; ++tries)
                idx = (int)(rng.unit() * (double)p.nodes.size()) % (int)p.nodes.size();
            int n = p.nodes[idx].kind==NodeKind::Branch ? idx : gs.branchTips[idx%gs.branchTips.size()];
            // small twig
            double az = rng.range(0, 6.2831853);
            double tilt = rng.range(0.55, 1.2);
            V3d dir{std::sin(tilt)*std::cos(az), std::cos(tilt), std::sin(tilt)*std::sin(az)};
            int tn = addNode(p, n, NodeKind::Branch, rng.range(0.16, 0.30), 0.012, 0.006,
                             V3d{0, p.nodes[n].length * rng.range(0.3, 0.95), 0}, qFromYTo(dir), 0.015);
            addStemTissueCells(p, (uint32_t)tn, 0.2, 0.012, 0.006, 0.55);
            int nl = 5 + (int)(rng.unit()*4.0);
            for(int i=0;i<nl;++i)
                addLeaf(p, tn, LeafShape::BroadLeaf, rng.range(0.13,0.24), rng.range(0.08,0.15), 0.0014,
                        rng.range(0.6,1.38), rng.range(0,6.2831853), rng.range(0.25,0.98), rng);
        } else {
            gs.stage = 4;
        }
        return;
    }
    if(gs.stage == 4){
        int flowers = countShape(p, LeafShape::FlowerCluster);
        int flowerTarget = 12 + (int)(rng.unit() * 8.0);
        if(flowers < flowerTarget){
            int node = gs.baseStem;
            for(int tries = 0; tries < 40; ++tries){
                int cand = (int)(rng.unit() * (double)p.nodes.size()) % (int)p.nodes.size();
                if(p.nodes[cand].kind == NodeKind::Branch || p.nodes[cand].kind == NodeKind::Stem){
                    if(cand>=2) node=cand;
                    break;
                }
            }
            int idx = addLeaf(p, node, LeafShape::FlowerCluster, rng.range(0.075, 0.13), rng.range(0.07, 0.12), 0.0015,
                              rng.range(0.45, 1.25), rng.range(0.0, 6.2831853), rng.range(0.45, 0.98), rng,
                              rng.range(0.006, 0.012));
            p.leaves[(size_t)idx].chlorophyll = 0.10;
        } else {
            gs.stage = 5;
        }
    }
}

void buildGrassStep(Plant& p, GrowthState& gs, Rng& rng, int bladeTarget){
    if((int)p.nodes.size() == 0 || gs.stage == 0){
        addRootBase(p, rng, 3 + (int)(rng.unit()*2.0), 0.22, 0.45, 0.008);
        int base = addNode(p, -1, NodeKind::Stem, 0.05, 0.016, 0.012, V3d{0,0,0}, qFromYTo(V3d{0,1,0}), 0.005);
        addStemTissueCells(p, (uint32_t)base, 0.05, 0.016, 0.012, 0.35);
        gs.stage = 1; gs.stemCursor = base;
        return;
    }
    int blades = countShape(p, LeafShape::GrassBlade);
    // Choose tillers independently of leaf generation. Changing the number
    // of culms must preserve the organ sequence used by saved harvests.
    Rng shoot(p.seed*0x85ebca6bU+uint32_t(p.leaves.size())*0x9e3779b9U);
    if(gs.stage >= 2){
        int heads = countShape(p, LeafShape::SeedHead);
        int headTarget = 3 + (int)(rng.unit() * 3.0);
        if(heads < headTarget){
            int baseNode = gs.stemCursor;
            if(!gs.branchTips.empty()) baseNode = gs.branchTips[heads%gs.branchTips.size()];
            int idx = addLeaf(p, baseNode, LeafShape::SeedHead, rng.range(0.42, 0.68), 0.030, 0.0012,
                              rng.range(0.12, 0.42), rng.range(0.0, 6.2831853), 0.55, rng, 0.010);
            p.leaves[(size_t)idx].chlorophyll = 0.20;
        } else {
            gs.stage = 3;
        }
        return;
    }
    if(blades < bladeTarget){
        int baseNode = gs.stemCursor;
        // Limit tillers, not total nodes (the first six blades and their
        // roots already occupy more than eight nodes).
        if(blades > 0 && blades % 6 == 0 && gs.branchTips.size() < 7){
            double az = gs.branchTips.size()*2.39996323+shoot.range(-0.3,0.3);
            double tilt = shoot.range(0.40, 0.92);
            V3d dir{std::sin(tilt)*std::cos(az), std::cos(tilt), std::sin(tilt)*std::sin(az)};
            const double length=shoot.range(0.045,0.095);
            int tn = addNode(p, baseNode, NodeKind::Stem, length, 0.009, 0.007,
                             V3d{0,0.012,0}, qFromYTo(dir), 0.002);
            addStemTissueCells(p, (uint32_t)tn, length, 0.009, 0.007, 0.32);
            gs.branchTips.push_back(tn);
        }
        int attachNode = baseNode;
        if(!gs.branchTips.empty()) attachNode=gs.branchTips.back();
        double yaw = blades * 2.39996323 + rng.range(-0.4, 0.4);
        double pitch = rng.range(0.18, 0.85);
        double len = rng.range(0.46, 1.12) * (0.86 + 0.22 * rng.unit());
        double wid = rng.range(0.020, 0.034);
        addLeaf(p, attachNode, LeafShape::GrassBlade, len, wid, 0.0007, pitch, yaw, 0.4, rng);
        p.nodes[p.nodes.size() - 1].dragArea = len * wid * 0.6;
    } else {
        gs.stage = 2;
    }
}

void ensureInitialCells(Plant& p, const FoliageWeather& env){
    if(!p.cells.empty()) return;
    // seed: one root meristem and one shoot meristem cell (cell-built plant starts here)
    uint32_t seedNode = addNode(p, -1, NodeKind::Stem, 0.03, 0.008, 0.007, V3d{0,0,0}, qFromYTo(V3d{0,1,0}), 0.001);
    addStemTissueCells(p, seedNode, 0.03, 0.008, 0.007, 0.35);
    uint32_t rn = addNode(p, -1, NodeKind::Root, 0.08, 0.006, 0.004, V3d{0,0,0}, qFromYTo(V3d{0,-1,0}), 0.0);
    addRootCells(p, rn, 0.08, 0.006);
    p.waterKg = 0.001; p.waterCapKg = 0.01;
    p.turgor = 1.0; p.soilMoistureLocal = env.soilMoisture;
}

FoliageWeather effectiveInitEnv(const FoliageWeather& e){
    FoliageWeather out = e;
    // ensure a viable growth baseline even when initialized under dim/cloudy conditions
    out.sunElevationRad = std::max(out.sunElevationRad, 0.35);
    out.sunIntensity = std::max(out.sunIntensity, 0.75);
    out.cloudCover = std::min(out.cloudCover, 0.55);
    out.soilMoisture = std::max(out.soilMoisture, 0.55);
    out.humidity = std::max(out.humidity, 0.45);
    return out;
}

void recomputeAggregates(Plant& p){
    double leafArea = 0.0, rootArea = 0.0, biomass = 0.0;
    double waterCap = 0.0;
    for(const auto& lf : p.leaves){
        if(!lf.alive || lf.abscised) continue;
        leafArea += lf.area;
        waterCap += lf.area * lf.thickness * 1000.0 * 0.25;
    }
    for(const auto& c : p.cells){
        if(!c.alive) continue;
        double density = 650.0;
        if(c.type >= CellType::Palisade && c.type <= CellType::Epidermis) density = 850.0;
        if(c.type == CellType::Meristem) density = 900.0;
        biomass += c.volume * density;
        if(c.type == CellType::Root) rootArea += 0.12 + std::cbrt(std::max(0.0, c.volume)) * 1.0;
        if(c.type == CellType::RootHair) rootArea += 0.42;
        waterCap += c.volume * density * 0.72;
    }
    p.leafArea = leafArea;
    p.rootArea = rootArea;
    p.biomassKg = std::max(1e-6, biomass);
    p.waterCapKg = std::max(1e-5, leafArea * 0.07 + biomass * 0.16);
    if(p.waterKg < 0.0) p.waterKg = 0.0;
    if(p.waterKg > p.waterCapKg) p.waterKg = p.waterCapKg;
    p.height = 0.0;
    for(const auto& n : p.nodes) if(n.kind != NodeKind::Root) p.height = std::max(p.height, n.worldPos[1] - p.y + n.length);
}

} // namespace

double speciesDefaultHeight(Species s){
    switch(s){
        case Species::DuneGrass: return 0.55;
        case Species::BeachShrub: return 1.45;
        case Species::CoconutPalm: return 6.8;
        case Species::CoastalPine: return 7.6;
    }
    return 1.0;
}

bool initPlant(Plant& p, const PlantPlacement& place, const FoliageWeather& envIn){
    p = Plant{};
    p.species = place.species; p.seed = place.seed;
    p.x = place.x; p.y = place.y; p.z = place.z; p.yaw = place.yaw;
    Rng rng(place.seed * 2654435761u + 97u);
    FoliageWeather env = effectiveInitEnv(envIn);
    p.soilMoistureLocal = env.soilMoisture;
    ensureInitialCells(p, env);
    GrowthState gs;
    Species sp = p.species;
    // Architecture growth driven by cell divisions. Each division event must be paid for from
    // photosynthetic carbon accumulated in leaves/cells; number of events differs by species/age.
    int days = (place.ageDays > 0.0) ? (int)std::max(1.0, place.ageDays) :
               (sp == Species::DuneGrass ? 240 : (sp == Species::BeachShrub ? 340 : (sp == Species::CoconutPalm ? 1800 : 2200)));
    int steps = std::min(days, 600);
    double lightBaseline = clampd(env.sunIntensity * std::max(0.25, std::sin(env.sunElevationRad)) * (1.0 - 0.45 * env.cloudCover), 0.08, 1.2);
    double tempFactor = smooth(1.0, 8.0, env.airTempC) * (1.0 - 0.8 * smooth(35.0, 45.0, env.airTempC));
    if(sp == Species::CoconutPalm) tempFactor *= smooth(6.0, 15.0, env.airTempC);
    double growthPerDay = 0.34 * lightBaseline * tempFactor * (0.55 + 0.45 * env.soilMoisture) * env.humidity;
    // seed cells begin division
    for(int day = 0; day < steps; ++day){
        double gain = growthPerDay * (0.45 + 0.55 * env.soilMoisture) * 3.2;
        // each division event adds cells; carbon cost tied to new tissue volume
        p.growthBudget += gain;
        int guard = 0;
        while(p.growthBudget >= 1.0 && guard++ < 8){
            // find meristem cell and divide it
            PlantCell* mer = nullptr;
            for(auto& c : p.cells){
                if(c.alive && c.type == CellType::Meristem && (c.divisions % 2 == 0 || mer == nullptr)){ mer = &c; break; }
            }
            if(mer){
                mer->divisions++;
                mer->volume *= 1.015; mer->targetVolume = std::max(mer->targetVolume, mer->volume);
                p.meristemDivisions++;
            }
            p.growthBudget -= 1.0;
            size_t beforeNodes = p.nodes.size(), beforeLeaves = p.leaves.size();
            switch(sp){
                case Species::DuneGrass: {
                    int targetBlades = 48 + (int)(rng.unit() * 20.0);
                    buildGrassStep(p, gs, rng, targetBlades);
                    break;
                }
                case Species::BeachShrub: {
                    int stemCount = 4 + (int)(rng.unit() * 3.0);
                    int leafTarget = 150 + (int)(rng.unit() * 55.0);
                    buildShrubStep(p, gs, rng, stemCount, leafTarget);
                    break;
                }
                case Species::CoconutPalm: {
                    int trunkTarget = 9 + (int)(rng.unit() * 3.0);
                    int frondTarget = 15 + (int)(rng.unit() * 5.0);
                    buildPalmStep(p, gs, rng, trunkTarget, frondTarget);
                    break;
                }
                case Species::CoastalPine: {
                    int trunkTarget = 9 + (int)(rng.unit() * 2.0);
                    int clusterTarget = 46 + (int)(rng.unit() * 16.0);
                    buildPineStep(p, gs, rng, trunkTarget, clusterTarget);
                    break;
                }
            }
            if(p.nodes.size() != beforeNodes || p.leaves.size() != beforeLeaves){
                p.growthEvents++;
                // scale new cells toward mature volume over subsequent days
            }
            bool mature = false;
            switch(sp){
                case Species::DuneGrass: mature = gs.stage >= 3; break;
                case Species::BeachShrub: mature = gs.stage >= 5; break;
                case Species::CoconutPalm: mature = gs.stage >= 4; break;
                case Species::CoastalPine: mature = gs.stage >= 4; break;
            }
            if(mature){ p.growthBudget = std::min(p.growthBudget, 0.5); break; }
            (void)days;
        }
        // cells expand toward target volume (turgor-driven wall relaxation)
        for(auto& c : p.cells){
            if(!c.alive) continue;
            c.age += 86400.0;
            if(c.type == CellType::Xylem){
                // secondary wall thickening and radial expansion, bounded by geometry
                c.wall = std::min(0.98, c.wall + 0.0006);
                c.volume = std::min(c.targetVolume * 1.25, c.volume * 1.003);
            } else if(c.type == CellType::Palisade || c.type == CellType::Spongy){
                c.volume = std::min(c.targetVolume * 1.2, c.volume * 1.004);
            } else {
                c.volume = std::min(c.targetVolume * 1.15, c.volume * 1.002);
            }
            c.targetVolume = std::max(c.targetVolume, c.volume);
        }
    }
    // Transfer embryonic tissue to the first permanent shoot and root.
    // Each cell belongs to exactly one contiguous range after the seed
    // nodes are removed. In particular, the shoot meristem stays on a stem.
    if(p.nodes.size() > 4){
        const uint32_t count=p.nodes[2].firstCell;
        for(uint32_t embryonic=0;embryonic<2;++embryonic){
            auto parent=std::find_if(p.nodes.begin()+2,p.nodes.end(),[&](const auto& n){
                return n.kind==p.nodes[embryonic].kind;
            });
            if(parent==p.nodes.end()) return false;
            const auto& seed=p.nodes[embryonic];
            for(uint32_t i=0;i<seed.cellCount;++i){
                const auto& from=p.cells[seed.firstCell+i];
                auto& into=p.cells[parent->firstCell+i];
                into.volume+=from.volume;
                into.targetVolume+=from.targetVolume;
                into.divisions+=from.divisions;
            }
        }
        p.cells.erase(p.cells.begin(),p.cells.begin()+count);
        for(auto& n:p.nodes) if(n.firstCell>=count) n.firstCell-=count;
        for(auto& leaf:p.leaves) leaf.firstCell-=count;
        for(auto& n : p.nodes){ if(n.parent >= 2) n.parent -= 2; else if(n.parent >= 0) n.parent = -1; }
        for(auto& lf : p.leaves) lf.node-=2;
        for(auto& c : p.cells) c.node-=2;
        p.nodes.erase(p.nodes.begin(), p.nodes.begin() + 2);
    }
    // final leaf expansion to requested geometric area / thickness; initialize tissue water & chlorophyll
    for(size_t li = 0; li < p.leaves.size(); ++li){
        Leaf& lf = p.leaves[li];
        double vol = std::max(lf.area, 1e-5) * std::max(lf.thickness, 4e-4);
        uint32_t cnt = lf.cellCount;
        if(cnt > 0){
            for(uint32_t k = 0; k < cnt; ++k){
                PlantCell& c = p.cells[lf.firstCell + k];
                if(c.type == CellType::Palisade || c.type == CellType::Spongy) c.volume = vol * (c.type == CellType::Palisade ? 0.24 : 0.15);
                else if(c.type == CellType::Epidermis) c.volume = vol * 0.09;
                c.targetVolume = c.volume;
                c.chlorophyll = (c.type == CellType::Palisade || c.type == CellType::Spongy) ?
                                (c.type == CellType::Palisade ? 0.82 : 0.55) : 0.04;
            }
        }
        if(lf.shape == LeafShape::FlowerCluster) lf.chlorophyll = 0.10;
        else if(lf.shape == LeafShape::SeedHead || lf.shape == LeafShape::CoconutCluster || lf.shape == LeafShape::PineCone) lf.chlorophyll = 0.16;
        else lf.chlorophyll = 0.78;
        lf.turgor = 1.0; lf.health = 1.0;
    }
    p.ageS = (double)days * 86400.0;
    p.meristemDivisions += 1;
    computeTransforms(p);
    recomputeAggregates(p);
    p.waterKg = p.waterCapKg * 0.86;
    p.turgor = 1.0; p.waterStress = 0.0;
    p.biomassGrowthKg = p.biomassKg;
    // initial biomechanics / leaf directions
    for(auto& n : p.nodes){
        n.bendX = n.bendZ = n.bendVX = n.bendVZ = 0.0;
        n.stress = 0.0; n.broken = false;
    }
    updateLeafColors(p, env);
    computeTransforms(p);
    return !p.nodes.empty() && p.biomassKg > 0.0;
}

void computeTransforms(Plant& p){
    // parent indices are always earlier than child indices
    for(size_t i = 0; i < p.nodes.size(); ++i){
        SkeletonNode& n = p.nodes[i];
        Q bend = qmul(qaxis(1,0,0, n.bendX), qaxis(0,0,1, n.bendZ));
        Q rest = qFromNode(n.restQuat);
        Q local = qmul(bend, rest);
        if(n.parent < 0){
            Q yq = qaxis(0,1,0,p.yaw);
            if(p.fallAngle>0) yq = qmul(qaxis(std::cos(p.fallYaw),0,-std::sin(p.fallYaw),p.fallAngle),yq);
            V3d ao = qrot(yq, V3d{n.attach[0], n.attach[1], n.attach[2]});
            n.worldPos[0] = p.x + ao.x;
            n.worldPos[1] = p.y + ao.y;
            n.worldPos[2] = p.z + ao.z;
            Q wq = qmul(yq, local);
            qToNode(wq, n.worldQuat);
        } else {
            const SkeletonNode& par = p.nodes[(size_t)n.parent];
            Q pq = qFromNode(par.worldQuat);
            V3d ap{n.attach[0], n.attach[1], n.attach[2]};
            V3d wo = qrot(pq, ap);
            n.worldPos[0] = par.worldPos[0] + wo.x;
            n.worldPos[1] = par.worldPos[1] + wo.y;
            n.worldPos[2] = par.worldPos[2] + wo.z;
            Q wq = qmul(pq, local);
            qToNode(wq, n.worldQuat);
        }
    }
}

void updateLeafColors(Plant& p, const FoliageWeather& env){
    double sunEl = clampd(env.sunElevationRad, -0.2, 1.5);
    double rainWet = clampd(env.rainRate * 90.0, 0.0, 1.0);
    double drying = (1.0 - env.humidity) * 0.55 + std::max(0.0, std::sin(sunEl)) * 0.30 + env.windSpeed * 0.025;
    for(auto& lf : p.leaves){
        if(lf.abscised){ lf.alive = false; continue; }
        (void)rainWet; (void)drying;
        lf.turgor = clampd(p.turgor * (0.85 + 0.15 * lf.health), 0.0, 1.0);
        // senescence / salt necrosis degrade chlorophyll; healthy leaves synthesize it
        bool repro = (lf.shape >= LeafShape::FlowerCluster);
        double wantChl = (repro ? 0.14 : 0.80) * lf.health * (1.0 - 0.75 * lf.saltBurn) * (1.0 - 0.65 * lf.senescence);
        double chlRate = (wantChl > lf.chlorophyll) ? 0.000035 : 0.00010;
        lf.chlorophyll = clampd(lf.chlorophyll + (wantChl - lf.chlorophyll) * chlRate * (1.0 + 20.0 * std::max(0.0, env.rainRate)), 0.0, 1.0);
        lf.droop = clampd((1.0 - lf.turgor) * 1.15 + 0.18 * lf.saltBurn + 0.20 * lf.senescence + 0.10 * env.windSpeed / 20.0, 0.0, 1.0);
        // update leaf cells' optical/water state
        for(uint32_t c = 0; c < lf.cellCount; ++c){
            uint32_t ci = lf.firstCell + c;
            if(ci >= p.cells.size()) break;
            PlantCell& cell = p.cells[ci];
            cell.water = clampd(lf.turgor * 0.92 + lf.wetness * 0.06, 0.0, 1.0);
            cell.turgorPa = 5.0e5 * cell.water * (0.50 + 0.50 * cell.wall);
            cell.health = lf.health;
            if(cell.type == CellType::Palisade || cell.type == CellType::Spongy){
                cell.chlorophyll = clampd(lf.chlorophyll * (cell.type == CellType::Palisade ? 1.08 : 0.72), 0.0, 1.0);
            } else if(cell.type == CellType::Petal || cell.type == CellType::Fruit){
                cell.chlorophyll = clampd(lf.chlorophyll, 0.0, 1.0);
            }
            cell.carbon = lf.carbon / std::max(1u, lf.cellCount);
            cell.alive = lf.alive ? 1 : 0;
        }
    }
}

static double canopyWind(const Plant& p, const FoliageWeather& env){
    double gust = 1.0 + 0.34 * std::sin(env.time * 1.3 + p.seed * 0.01) + 0.17 * std::sin(env.time * 3.3 + p.x * 0.21)
                + 0.09 * std::sin(env.time * 7.7 + p.z * 0.37 + p.seed * 0.013);
    return env.windSpeed * gust;
}

void stepPlant(Plant& p, double dt, const FoliageWeather& env, double growthScale, const FoliageLocalEnv* local){
    if(p.dead || dt <= 0.0 || p.nodes.empty() || p.leaves.empty()) return;
    dt = clampd(dt, 0.0, 3600.0);
    if(dt <= 0.0) return;
    p.ageS += dt;
    Species sp = p.species;

    // ---- local soil moisture & salt spray exposure from weather/tide
    double rainBoost = clampd(env.rainRate * 120.0, 0.0, 0.9);
    double tideWet = clampd((env.seaLevel + 0.15 - p.y) * 1.5, 0.0, 0.35);
    double targetSoil = clampd(env.soilMoisture * 0.85 + rainBoost * 0.35 + tideWet, 0.02, 1.0);
    if(local && local->soilMoisture >= 0.0){
        targetSoil = clampd(0.35 * targetSoil + 0.65 * (local->soilMoisture * 0.85 + rainBoost * 0.15), 0.02, 1.0);
    }
    p.soilMoistureLocal += (targetSoil - p.soilMoistureLocal) * clampd(dt / 240.0, 0.0, 1.0);
    p.soilMoistureLocal = clampd(p.soilMoistureLocal, 0.02, 1.0);

    // species tolerances (salt/thermal/wind) grounded in coastal ecology
    double saltTol = (sp == Species::DuneGrass) ? 0.90 : (sp == Species::BeachShrub ? 0.75 :
                     (sp == Species::CoconutPalm ? 0.62 : 0.55));
    double sprayHeight = clampd(1.0 - (p.y - (env.seaLevel + 0.25)) / 6.0, 0.12, 1.0);
    double localSaltMul = local ? clampd(local->saltMul, 0.0, 3.0) : 1.0;
    double saltDep = env.saltSpray * sprayHeight * localSaltMul * (0.35 + 0.65 * clampd(env.windSpeed / 12.0, 0.0, 1.5));
    // sand burial / erosion stress from solver bed change (shoreTex.g tile readback)
    double burial = local ? local->burialDelta : 0.0;
    p.burialDepth = burial;
    double burialTol = (sp == Species::DuneGrass) ? 0.38 : ((sp == Species::BeachShrub) ? 0.24 :
                       ((sp == Species::CoconutPalm) ? 0.08 : 0.05));
    double burialStress = smooth(burialTol * 0.45, burialTol * 1.7, std::max(0.0, burial))
                        + 0.7 * smooth(0.12, 0.55, std::max(0.0, -burial));
    double rainWash = clampd(env.rainRate * 160.0, 0.0, 2.5);
    p.saltLoad = clampd(p.saltLoad + saltDep * dt * 0.00022 - rainWash * dt * 0.00030, 0.0, 2.0);
    double saltBurnRate = saltDep * dt * (1.0 - saltTol) * 0.00075 - rainWash * dt * 0.0005;
    p.saltBurn = clampd(p.saltBurn + saltBurnRate, 0.0, 1.0);
    {
        double hsum = 0.0; int hcnt = 0;
        for(const auto& lf : p.leaves) if(lf.alive && !lf.abscised){ hsum += lf.health; hcnt++; }
        p.health = hcnt > 0 ? hsum / (double)hcnt : 0.0;
    }
    for(auto& lf : p.leaves){
        if(lf.abscised) continue;
        lf.saltLoad = clampd(lf.saltLoad + saltDep * dt * 0.00018 - rainWash * dt * 0.00028, 0.0, 2.0);
        lf.saltBurn = clampd(p.saltBurn * (0.75 + 0.5 * lf.saltLoad), 0.0, 1.0);
    }

    // ---- thermal stress
    double T = env.airTempC;
    double tOpt = (sp == Species::CoconutPalm) ? 27.0 : ((sp == Species::CoastalPine) ? 20.0 : 23.0);
    double tMin = (sp == Species::CoconutPalm) ? 12.0 : ((sp == Species::CoastalPine) ? -8.0 : -3.0);
    double tMax = (sp == Species::CoconutPalm) ? 38.0 : ((sp == Species::CoastalPine) ? 40.0 : 42.0);
    double cold = smooth(tMin, tMin + 7.0, T);         // 0 below tMin .. 1 warm enough
    double heat = 1.0 - smooth(tMax - 5.0, tMax + 5.0, T);
    double tempStress = clampd(1.0 - cold * heat, 0.0, 1.0);
    p.temperatureStress = tempStress;
    double tempGrowth = std::exp(-std::pow((T - tOpt) / 12.0, 2.0)) * cold * heat;

    // ---- light interception: sun direction from elevation/azimuth; cloud attenuation
    double sunEl = clampd(env.sunElevationRad, -0.05, 1.45);
    double sunAz = env.sunAzimuthRad;
    V3d sunDir{std::sin(sunAz) * std::cos(sunEl), std::max(0.02, std::sin(sunEl)), std::cos(sunAz) * std::cos(sunEl)};
    sunDir = norm(sunDir);
    double sunUp = clampd(sunDir.y, 0.0, 1.0);
    double cloudAtten = 1.0 - 0.55 * clampd(env.cloudCover, 0.0, 1.0);
    double sunPower = std::max(0.0, env.sunIntensity) * (0.15 + sunUp) * cloudAtten;
    double* _ = nullptr; (void)_;

    // shading: sort leaves roughly by height via normalized height factor
    double hmax = std::max(p.height, 0.2);
    double meanChl = 0.0, meanSen = 0.0, meanWet = 0.0, meanSalt = 0.0; int aliveLeaves = 0;
    double totalLeafAreaAlive = 0.0;
    for(const auto& lf : p.leaves) if(lf.alive && !lf.abscised){ totalLeafAreaAlive += lf.area; }

    // VPD [kPa] from temperature & humidity (Magnus)
    double esat = 0.6108 * std::exp(17.27 * T / (T + 237.3));
    double vpd = std::max(0.0, esat * (1.0 - clampd(env.humidity, 0.0, 1.0)));

    // ---- root water uptake and transpiration (cell/tissue budget)
    recomputeAggregates(p);
    double soilAvail = smooth(0.08, 0.46, p.soilMoistureLocal);
    double salinityBlock = 1.0 - 0.55 * clampd(p.saltLoad, 0.0, 1.0);
    // Transpiration demand (leaf area, VPD, sunlight, wind); rain suppresses it.
    double windFac = 0.65 + 0.35 * clampd(env.windSpeed / 6.0, 0.0, 2.0);
    double wantTransp = totalLeafAreaAlive * (2.0e-5 * vpd + 3.0e-7) * (0.35 + 0.65 * p.turgor)
                      * (0.30 + 0.70 * sunPower) * windFac * (1.0 - 0.75 * clampd(env.rainRate * 120.0, 0.0, 0.8));
    double cap = std::max(1e-5, p.waterCapKg);
    double rootUptakeCap = p.rootArea * 2.4e-4 * soilAvail * salinityBlock;
    // Roots replace transpiration loss and refill storage deficit only up to soil supply.
    double uptakeDemand = wantTransp * dt + std::max(0.0, cap - p.waterKg) * (0.35 * sat(dt / 120.0));
    double wantUptake = std::min(rootUptakeCap * dt, uptakeDemand);
    double newW = clampd(p.waterKg + wantUptake - wantTransp * dt, 0.02 * cap, cap);
    double actualUptake = clampd(newW - p.waterKg + wantTransp * dt, 0.0, wantUptake + 1e-12);
    double actualTransp = clampd(actualUptake + p.waterKg - newW, 0.0, wantTransp * dt + 1e-12);
    p.waterKg = newW;
    p.transpiredKg += actualTransp;
    p.waterUptakeKg += actualUptake;
    double waterFrac = clampd(p.waterKg / cap, 0.0, 1.0);
    // leaf water potential integrates plant storage and soil water potential (drought avoids
    // unrealistic turgor from a full internal tank when the root zone is dry)
    double soilTurg = 0.12 + 0.88 * smooth(0.10, 0.44, p.soilMoistureLocal);
    double turgTarget = smooth(0.25, 0.68, waterFrac) * soilTurg * (1.0 - 0.35 * clampd(p.saltLoad, 0.0, 1.0));
    double tauT = dt / (90.0 + dt);
    p.turgor += (turgTarget - p.turgor) * tauT;
    p.turgor = clampd(p.turgor, 0.0, 1.0);
    p.waterStress = 1.0 - p.turgor;

    // ---- photosynthesis, respiration and leaf cell updates
    double tempResp = std::exp(-std::pow((T - tOpt) / 14.0, 2.0)) * (0.15 + 0.85 * cold * heat);
    double netCarbon = 0.0;
    double leafAreaSeen = std::max(totalLeafAreaAlive, 1e-4);
    double areaAbove = 0.0;
    // iterate leaves sorted by approximate height (top leaves first) for shading
    std::vector<size_t> order(p.leaves.size());
    for(size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b){
        double ha = p.nodes[p.leaves[a].node].worldPos[1];
        double hb = p.nodes[p.leaves[b].node].worldPos[1];
        return ha > hb;
    });
    for(size_t oi = 0; oi < order.size(); ++oi){
        Leaf& lf = p.leaves[order[oi]];
        if(lf.abscised || !lf.alive){ lf.light = 0.0; continue; }
        double shade = std::exp(-0.28 * areaAbove);
        areaAbove += lf.area;
        const SkeletonNode& n = p.nodes[(size_t)lf.node];
        Q wq = qFromNode(n.worldQuat);
        V3d ln = qrot(wq, V3d{0.0, 0.0, 1.0}); // leaf blade normal (+Z local)
        double ndl = std::abs(dot(ln, sunDir)); // two-sided leaf
        double light = sunPower * (0.30 + 0.70 * ndl) * shade;
        lf.light = light;
        double stomata = clampd(0.25 + 0.75 * lf.turgor, 0.0, 1.0) * (0.30 + 0.70 * (1.0 - 0.35 * env.humidity));
        double photo = light * lf.area * 5.5e-6 * lf.chlorophyll * (0.35 + 0.65 * lf.health) * tempResp
                     * stomata * (1.0 - 0.80 * lf.saltBurn) * (1.0 - 0.60 * lf.senescence);
        double resp = lf.area * 5.0e-7 * (0.5 + 0.5 * std::exp(0.06 * (T - 20.0))) * (0.25 + 0.75 * tempResp);
        double net = photo - resp;
        lf.carbon = std::max(-0.2, lf.carbon + net * dt * 30.0); // sugar pool normalized per area
        netCarbon += net;
        // cell-level carbon/chlorophyll/health
        double cellPhoto = 0.0;
        for(uint32_t c = 0; c < lf.cellCount; ++c){
            uint32_t ci = lf.firstCell + c;
            if(ci >= p.cells.size()) break;
            PlantCell& cell = p.cells[ci];
            if(!cell.alive) continue;
            if(cell.type == CellType::Palisade || cell.type == CellType::Spongy){
                double pc = photo * (cell.volume / std::max(1e-12, lf.area * lf.thickness)) * dt * 2.0;
                cellPhoto += pc;
                cell.carbon = std::max(0.0, cell.carbon + pc);
                cell.chlorophyll = lf.chlorophyll;
                // light inhibition in full sun + drought
                if(light > 0.9 && lf.turgor < 0.45) lf.damage += dt * 0.00012;
            }
            cell.water = clampd(lf.turgor * 0.95 + lf.wetness * 0.04, 0.0, 1.0);
            cell.turgorPa = 5.0e5 * cell.water * (0.5 + 0.5 * cell.wall);
            cell.age += dt;
            cell.health = lf.health;
        }
        (void)cellPhoto;

        // senescence / damage processes
        double stress = 0.0;
        stress += p.waterStress * 0.55;
        stress += lf.saltBurn * 0.25;
        stress += tempStress * (sp == Species::CoconutPalm ? 1.3 : 0.8) * 0.5;
        stress += burialStress * 0.55;
        if(lf.light < 0.06 && sunPower > 0.15) stress += 0.22; // deep shade starvation
        if(p.dead) stress = 1.0;
        double senRate = 0.000020 * stress + (net < 0.0 ? 0.000060 * (-net / std::max(1e-12, resp)) : 0.0);
        double senRecover = (net > 0.0 && stress < 0.22) ? 0.000008 : 0.0;
        lf.senescence = clampd(lf.senescence + (senRate - senRecover) * dt, 0.0, 1.0);
        lf.damage = clampd(lf.damage + (tempStress * 0.000035 + (env.airTempC < 0.0 && sp == Species::CoconutPalm ? 0.00020 : 0.0)) * dt, 0.0, 1.0);
        lf.health = clampd(1.0 - 0.62 * lf.senescence - 0.38 * lf.saltBurn - 0.50 * lf.damage, 0.0, 1.0);
        lf.turgor = clampd(p.turgor * (0.85 + 0.15 * lf.health), 0.0, 1.0);
        if(lf.health < 0.08){
            // abscission: leaf cells die; geometry disappears through node scale 0 in snapshot
            lf.abscised = true; lf.alive = false;
            for(uint32_t c = 0; c < lf.cellCount; ++c){
                if(lf.firstCell + c < p.cells.size()){ p.cells[lf.firstCell + c].alive = 0; p.cells[lf.firstCell + c].chlorophyll = 0.0; }
            }
            p.deadLeaves++;
        }
        lf.wetness = clampd(lf.wetness + (clampd(env.rainRate * 90.0, 0.0, 1.0) - lf.wetness) * clampd(dt / 20.0, 0.0, 0.5)
                            - dt * (0.00025 + 0.00040 * (1.0 - env.humidity) + 0.00010 * env.windSpeed) * (0.5 + 0.5 * sunPower), 0.0, 1.0);
        meanChl += lf.chlorophyll * lf.area; meanSen += lf.senescence * lf.area;
        meanWet += lf.wetness * lf.area; meanSalt += lf.saltBurn * lf.area;
        aliveLeaves++;
    }

    {
        double hsum = 0.0; int hcnt = 0;
        for(const auto& lf : p.leaves) if(lf.alive && !lf.abscised){ hsum += lf.health; hcnt++; }
        p.health = hcnt > 0 ? hsum / (double)hcnt : 0.0;
    }
    // ---- plant carbon budget and meristem growth
    double plantResp = p.biomassKg * 1.2e-7 * std::exp(0.05 * (T - 20.0)) * std::max(0.15, cold);
    double netPlant = netCarbon - plantResp;
    p.carbonFixedKg += std::max(0.0, netCarbon) * dt;
    p.respiredKg += std::max(0.0, plantResp) * dt;
    if(netPlant >= 0.0){
        p.sugarKg += netPlant * dt;
        p.carbonKg = p.sugarKg;
    } else {
        double use = -netPlant * dt;
        double take = std::min(p.sugarKg + p.carbonKg, use);
        p.sugarKg = std::max(0.0, p.sugarKg - take);
        p.carbonKg = p.sugarKg;
        if(take < use - 1e-12){
            // starvation: mobilize leaf carbon -> senescence
            double starve = (use - take) / std::max(1e-9, plantResp * dt + 1e-9);
            for(auto& lf : p.leaves) if(lf.alive && !lf.abscised) lf.senescence = clampd(lf.senescence + 0.00004 * starve * dt, 0.0, 1.0);
        }
    }
    // Growth: meristem cells divide when sugar exceeds tissue construction cost.
    // Live growth is slow; growScale allows sandbox acceleration. Topology changes bump structureVersion.
    double growthSugar = (netPlant > 0.0 ? netPlant * dt : 0.0) * 6.0 * growthScale * (0.25 + 0.75 * p.turgor) * tempGrowth;
    // guard against tiny leak loops; carbon consumed per growth step matched to cell division
    p.growthBudget += growthSugar / std::max(1e-6, p.biomassKg * 0.0025);
    if(p.growthBudget >= 1.0){
        // divide a meristem cell; place a small amount of new leaf/root tissue using species rule
        uint32_t merIdx = 0xFFFFFFFFu;
        for(uint32_t ci = 0; ci < p.cells.size(); ++ci){
            if(p.cells[ci].alive && p.cells[ci].type == CellType::Meristem){ merIdx = ci; break; }
        }
        if(merIdx != 0xFFFFFFFFu){
            int nEv = std::min(3, (int)p.growthBudget);
            p.growthBudget -= (double)nEv;
            for(int e = 0; e < nEv; ++e){
                p.cells[merIdx].divisions++;
                p.meristemDivisions++;
                // small cell division increases meristem volume/cells
                p.cells[merIdx].volume *= 1.004;
                p.cells[merIdx].targetVolume = std::max(p.cells[merIdx].targetVolume, p.cells[merIdx].volume);
                // carbon cost -> biomass
                p.biomassGrowthKg += p.cells[merIdx].volume * 900.0 * 0.02;
            }
            // limited live structural growth: occasional new blade/leaf/root hair if plant is healthy and not full
            if(p.turgor > 0.45 && p.health > 0.0){
                // add root-hair cells at active root tips occasionally
                for(auto& c : p.cells){
                    if(c.alive && c.type == CellType::RootHair && (p.meristemDivisions % 37 == 0)){
                        c.volume *= 1.006; c.targetVolume = std::max(c.targetVolume, c.volume);
                    }
                }
            }
        }
    }
    if(p.growthBudget > 8.0) p.growthBudget = 8.0;

    // ---- phototropism + wind biomechanics
    // aggregate leaf lighting for plant health
    if(sunPower > 0.01){
        for(auto& lf : p.leaves){
            if(!lf.alive || lf.abscised) continue;
            int nodeIdx = lf.node;
            if(nodeIdx < 0 || nodeIdx >= (int)p.nodes.size()) continue;
            SkeletonNode& n = p.nodes[(size_t)nodeIdx];
            Q pq = (n.parent >= 0) ? qFromNode(p.nodes[(size_t)n.parent].worldQuat) : Q{0,0,0,1};
            Q invPq = qconj(pq);
            V3d sunLocal = qrot(invPq, sunDir);
            V3d gravLocal = qrot(invPq, V3d{0.0, -1.0, 0.0});
            Q restQ = qFromNode(n.restQuat);
            V3d curFwd = qrot(restQ, V3d{0.0, 1.0, 0.0});
            V3d curNrm = qrot(restQ, V3d{0.0, 0.0, 1.0});
            // blade forward wilts toward gravity as turgor is lost; phototropic normal tracks sun
            double droop = clampd(lf.droop, 0.0, 1.0);
            V3d fwd = norm(curFwd * (1.0 - 0.55 * droop) + gravLocal * (0.06 + 0.75 * droop));
            V3d targetN = sunLocal + V3d{0.0, 0.30, 0.0};
            V3d z = targetN - fwd * dot(targetN, fwd);
            if(len(z) < 0.08) z = curNrm - fwd * dot(curNrm, fwd);
            if(len(z) < 0.02){
                V3d alt{1.0, 0.0, 0.0}; if(std::fabs(fwd.x) > 0.8) alt = V3d{0.0, 1.0, 0.0};
                z = alt - fwd * dot(alt, fwd);
            }
            Q targetQ = qFromZY(z, fwd);
            double turn = clampd(dt * 0.00045 * (0.35 + 0.65 * p.turgor) * (1.0 - 0.5 * droop), 0.0, 0.06);
            Q newQ = qslerp(restQ, targetQ, turn);
            qToNode(newQ, n.restQuat);
            lf.restPitch = std::acos(clampd(fwd.y, -1.0, 1.0));
            lf.restYaw = std::atan2(fwd.z, fwd.x);
        }
    }
    // Subtree drag uses local areas. The first wind step computes the pose.
    for(auto& n : p.nodes){ n.effectiveDrag = 0.0; }
    for(int i = (int)p.nodes.size() - 1; i >= 0; --i){
        SkeletonNode& n = p.nodes[(size_t)i];
        double add = 0.0;
        if(n.kind == NodeKind::Leaf){
            if(n.leafIndex < p.leaves.size() && p.leaves[n.leafIndex].alive && !p.leaves[n.leafIndex].abscised)
                add = p.leaves[n.leafIndex].area * 0.55;
        } else {
            add = n.dragArea;
        }
        n.effectiveDrag += add;
        if(n.parent >= 0) p.nodes[(size_t)n.parent].effectiveDrag += n.effectiveDrag * 0.85;
    }
    // gusty wind vector (time varying)
    const double windAtTenMetres = canopyWind(p,env);
    V3d wdir{std::sin(env.windDirRad), 0.0, std::cos(env.windDirRad)};
    double rhoAir = 1.225;
    double windStressAcc = 0.0; int stressN = 0;
    bool anyBreak = false;
    int nsubW = (dt > 0.02) ? 2 : 1;
    double dtS = dt / (double)nsubW;
    for(int sub = 0; sub < nsubW; ++sub){
        computeTransforms(p);
        for(size_t i = 0; i < p.nodes.size(); ++i){
            SkeletonNode& n = p.nodes[i];
            if(n.kind == NodeKind::Leaf || n.kind == NodeKind::Root) continue;
            V3d wp{n.worldPos[0], n.worldPos[1], n.worldPos[2]};
            double hN = clampd(wp.y / 10.0, 0.25, 1.6);
            double ws = windAtTenMetres * std::pow(hN, 0.14);
            V3d wind = wdir * ws;
            // relative wind: node mid velocity from bend angular velocity approximated
            Q pq = (n.parent >= 0) ? qFromNode(p.nodes[(size_t)n.parent].worldQuat) : Q{0,0,0,1};
            Q nq = qFromNode(n.worldQuat);
            V3d wl = qrot(qconj(nq), wind);
            double wsL = len(wl);
            double A = std::max(0.005, n.effectiveDrag);
            // drag force projected to local X/Z
            V3d F = wl * (0.5 * rhoAir * 1.35 * A * wsL);
            // also player push (forces foliage away from moving body)
            if(env.playerRadius > 0.01 && env.playerPush > 0.0){
                double dx = n.worldPos[0] - env.playerX, dz = n.worldPos[2] - env.playerZ;
                double d2 = dx*dx + dz*dz;
                double R = env.playerRadius + 0.4;
                if(d2 < R * R && d2 > 1e-6){
                    double d = std::sqrt(d2);
                    double push = env.playerPush * (1.0 - d / R) * A * 55.0;
                    V3d pdir = qrot(qconj(nq), V3d{dx / d, 0.0, dz / d});
                    F = F + pdir * push;
                }
            }
            // Effective bending lever: local segment half-length + subtree height above this
            // node (crown drag acting high on the trunk exerts a large moment).
            double heightAbove = std::max(0.0, p.height - (n.worldPos[1] - p.y));
            double lever = clampd(n.length * 0.55 + 0.65 * heightAbove, 0.02, 14.0);
            double torqueX = F.z * lever;   // +bendX tilts +Y toward +Z
            double torqueZ = -F.x * lever;  // +bendZ tilts +Y toward -X
            double I = std::max(1e-7, n.massKg * n.length * n.length / 3.0 + 0.03 * n.effectiveDrag * n.length * n.length);
            double healthK = n.broken ? 0.015 : (0.25 + 0.75 * n.woodFrac) * (0.25 + 0.75 * n.health);
            double k = std::max(1e-5, n.stiffness * healthK * (0.55 + 0.45 * p.turgor));
            // structural damping; broken branches flop
            double c = n.damping * 2.0 * std::sqrt(k * I) + (n.broken ? 0.6 : 0.03) * I;
            // Implicit Euler spring-damper integration: unconditionally stable for stiff stems
            double invI = 1.0 / I;
            double denom = 1.0 + dtS * c * invI + dtS * dtS * k * invI;
            double vx = (n.bendVX + dtS * invI * (torqueX - k * n.bendX)) / denom;
            double vz = (n.bendVZ + dtS * invI * (torqueZ - k * n.bendZ)) / denom;
            if(n.broken){ vx += 0.5 * dtS; }
            n.bendVX = vx; n.bendVZ = vz;
            n.bendX = clampd(n.bendX + dtS * n.bendVX, -1.35, 1.35);
            n.bendZ = clampd(n.bendZ + dtS * n.bendVZ, -1.35, 1.35);
            // bending stress from moment demand
            n.stress = (std::fabs(n.bendX) + std::fabs(n.bendZ)) * 0.5 * k / std::max(1e-6, n.maxStress);
            if(!n.broken && n.stress > 1.15 && env.windSpeed > 7.0){
                n.broken = true; n.health *= 0.4; anyBreak = true;
                for(auto& lf : p.leaves){
                    if(lf.node >= 0 && p.nodes[(size_t)lf.node].parent == (int)i){ lf.health *= 0.45; lf.damage += 0.25; }
                }
            }
            windStressAcc += n.stress; stressN++;
        }
    }
    p.windStress = stressN > 0 ? windStressAcc / (double)stressN : 0.0;
    if(anyBreak) p.growthBudget = 0.0;

    // ---- update cell/tissue turgor & health from plant state
    // Preserve the previous 5% relaxation per 50 ms when combining slow ticks.
    const double rootExchange = -std::expm1(std::log(0.95)*dt/0.05);
    for(auto& c : p.cells){
        if(!c.alive) continue;
        if(c.type == CellType::Palisade || c.type == CellType::Spongy || c.type == CellType::Epidermis) continue; // updated per leaf
        c.turgorPa = 4.2e5 * clampd(p.turgor * (0.75 + 0.25 * c.wall), 0.0, 1.0);
        c.water = (c.type == CellType::Root || c.type == CellType::RootHair) ? (c.water + (p.soilMoistureLocal - c.water) * rootExchange) : clampd(0.55 + 0.45 * p.turgor, 0.0, 1.0);
        c.health = clampd(p.turgor * 0.4 + 0.6 - 0.3 * p.temperatureStress, 0.0, 1.0);
        if(c.type == CellType::Xylem) c.wall = std::min(0.98, c.wall + 0.000002 * dt * std::max(0.0, p.turgor));
    }

    // ---- plant death: no living leaves and depleted reserves under sustained stress
    int aliveLeavesNow = 0;
    for(const auto& lf : p.leaves) if(lf.alive && !lf.abscised) aliveLeavesNow++;
    if(aliveLeavesNow == 0 && p.sugarKg <= 1e-7) p.dead = true;
    p.dead = p.dead || (p.turgor < 0.03 && p.waterKg <= 0.03 * cap);
    if(p.dead){
        for(auto& lf : p.leaves){ lf.alive = false; lf.abscised = true; }
        for(auto& c : p.cells){ c.alive = 0; }
    }

    // summary moisture/chlorophyll for snapshot
    double invArea = 1.0 / std::max(1e-6, totalLeafAreaAlive + 1e-6);
    if(meanChl > 0.0){ (void)meanChl; (void)meanSen; (void)meanWet; (void)meanSalt; (void)invArea; (void)aliveLeaves; }
    updateLeafColors(p, env);
    computeTransforms(p);
}

void FoliageSystem::stepDetached(double dt, const FoliageWeather& env, std::span<RoundBody> debris){
    std::vector<RoundBody*> objects;
    objects.reserve(detached.size()+debris.size());
    for (auto& p : detached) objects.push_back(&p);
    for (auto& p : debris) objects.push_back(&p);
    rd::Vec3 wind{std::sin(env.windDirRad),0,std::cos(env.windDirRad)};
    motion.advance(dt,objects,env,wind*env.windSpeed);
    for (auto& part : detached) if (part.servingKg()>0 && dt>0) {
        const double temp = std::clamp(env.airTempC,-10.0,50.0);
        const double decay = std::exp2((temp-20)/10)*(1+env.humidity+part.inWater);
        part.spoilage = std::min(1.0,part.spoilage+decay*dt/(36*3600));
    }
}

static int detachOrgan(FoliageSystem& system, size_t bestPlant, size_t bestLeaf,
                       double x, double z, double vx, double vz, bool picked){
    Plant& p = system.plants[bestPlant];
    Leaf& lf = p.leaves[(size_t)bestLeaf];
    SkeletonNode& nd = p.nodes[(size_t)lf.node];
    DetachedPart part;
    part.plant = (uint32_t)bestPlant; part.node = (uint32_t)lf.node; part.leaf = (uint32_t)bestLeaf;
    part.shape = (uint8_t)lf.shape;
    part.length = lf.length;
    part.width = lf.width;
    double L = lf.length, W = lf.width;
    double cyLocal = 0.0, r = 0.09;
    if(lf.shape == LeafShape::CoconutCluster){
        cyLocal = -L * 0.56; r = std::max(0.16, W * 0.50);
        part.massKg = 3.2; part.dragArea = 0.09;
    } else if(lf.shape == LeafShape::FlowerCluster){
        cyLocal = L * 0.68; r = std::max(0.07, W * 0.55);
        part.massKg = 0.03; part.dragArea = 0.008;
    } else if(lf.shape == LeafShape::SeedHead){
        cyLocal = L * 0.68; r = std::max(0.08, W * 1.6);
        part.massKg = 0.045; part.dragArea = 0.014;
    } else { // PineCone
        cyLocal = L * 0.35; r = std::max(0.07, W * 0.55);
        part.massKg = 0.12; part.dragArea = 0.012;
    }
    part.centerLocal[0] = 0.0; part.centerLocal[1] = cyLocal; part.centerLocal[2] = 0.0;
    part.radius = r;
    Q nq = qFromNode(nd.worldQuat);
    V3d off = qrot(nq, V3d{part.centerLocal[0], part.centerLocal[1], part.centerLocal[2]});
    part.pos[0] = nd.worldPos[0] + off.x;
    part.pos[1] = nd.worldPos[1] + off.y;
    part.pos[2] = nd.worldPos[2] + off.z;
    double dx = part.pos[0] - x, dz = part.pos[2] - z;
    double dl = std::hypot(dx, dz);
    if(dl < 1e-4){ dx = 1.0; dz = 0.0; dl = 1.0; }
    double up = (lf.shape == LeafShape::CoconutCluster) ? 0.25 : 0.55;
    part.vel[0] = dx / dl * 0.8 + vx * 0.4;
    part.vel[1] = up;
    part.vel[2] = dz / dl * 0.8 + vz * 0.4;
    part.quat[0] = nd.worldQuat[0]; part.quat[1] = nd.worldQuat[1];
    part.quat[2] = nd.worldQuat[2]; part.quat[3] = nd.worldQuat[3];
    uint32_t hsh = p.seed * 747796405u + (uint32_t)bestLeaf * 2891336453u + 12345u;
    auto hf = [&](int k){ hsh ^= hsh >> 15; hsh *= 2246822519u; hsh ^= hsh >> 13; return ((double)(hsh & 0xFFFFu) / 32768.0 - 1.0); };
    part.angVel[0] = hf(1) * 2.4; part.angVel[1] = hf(2) * 1.6; part.angVel[2] = hf(3) * 2.4;
    part.groundY = p.y;
    // Estimate accessible storage mass from tissue fractions at detachment.
    // Cell volumes are relative samples. Scale to the body's ballistic mass.
    part.originalMassKg = part.massKg;
    double volume = 0.0;
    size_t samples = lf.firstCell < p.cells.size() ? std::min<size_t>(lf.cellCount,p.cells.size()-lf.firstCell) : 0;
    for(size_t i = 0; i < samples; ++i) volume += p.cells[lf.firstCell+i].volume;
    for(size_t i = 0; i < samples && volume > 0; ++i){
        const PlantCell& cell = p.cells[lf.firstCell+i];
        if(cell.type != CellType::Fruit || !cell.alive) continue;
        double pulp = part.massKg * (cell.volume / volume) * sat(1-cell.wall) * sat(cell.health);
        double water = pulp * (0.80 * sat(cell.water));
        double starch = (pulp-water) * sat(0.75 + cell.carbon / std::max(pulp, 1e-9));
        part.waterKg += water;
        part.dryFoodKg += starch;
    }
    part.saltKg = 0.035 * sat(lf.saltLoad) * part.waterKg;
    // detach from plant: cells die, physiology stops investing in it, geometry is reposed in snapshot
    lf.abscised = true; lf.alive = false; lf.health = 0.0;
    for(uint32_t c = 0; c < lf.cellCount; ++c){
        uint32_t ci = lf.firstCell + c;
        if(ci < p.cells.size()){ p.cells[ci].alive = 0; p.cells[ci].chlorophyll = 0.0; }
    }
    p.deadLeaves++;
    if(!picked) part.vel[0] = part.vel[1] = part.vel[2] = 0.0;
    system.detached.push_back(part);
    return (int)lf.shape;
}

int FoliageSystem::harvestNearest(double x, double z, double vx, double vz){
    int bestPlant = -1, bestLeaf = -1;
    double bestScore = 1e30;
    for(size_t pi = 0; pi < plants.size(); ++pi){
        Plant& p = plants[pi];
        for(size_t li = 0; li < p.leaves.size(); ++li){
            Leaf& lf = p.leaves[li];
            if(lf.shape < LeafShape::FlowerCluster || !lf.alive || lf.abscised) continue;
            if(lf.node < 0 || lf.node >= (int)p.nodes.size()) continue;
            const SkeletonNode& nd = p.nodes[(size_t)lf.node];
            double cx = nd.worldPos[0], cy = nd.worldPos[1], cz = nd.worldPos[2];
            double dh = std::hypot(cx - x, cz - z);
            double reachH = (lf.shape == LeafShape::CoconutCluster) ? 2.9 : 2.4;
            double reachY = (lf.shape == LeafShape::CoconutCluster) ? 8.5 : 2.8;
            if(dh > reachH) continue;
            if(std::fabs(cy - (p.y + 1.4)) > reachY && p.y > cy - 0.5) continue;
            double score = dh + 0.15 * std::max(0.0, cy - p.y);
            if(score < bestScore){ bestScore = score; bestPlant = (int)pi; bestLeaf = (int)li; }
        }
    }
    if(bestPlant < 0) return -1;
    int shape = detachOrgan(*this,bestPlant,bestLeaf,x,z,vx,vz,true);
    updateSnapshot();
    return shape;
}

void FoliageSystem::clear(){
    work.clear(); plantTick=0; advancedPlants=deferredPlants=0;
    plants.clear(); crabs.clear(); detached.clear(); motion = {}; snapshot = FoliageSnapshot{};
    structureVersion = 1;
}

void FoliageSystem::initialize(const std::vector<PlantPlacement>& placements, const FoliageWeather& env){
    clear();
    plants.reserve(placements.size());
    for(const auto& pl : placements){
        Plant p;
        if(initPlant(p, pl, env)) plants.push_back(std::move(p));
    }
    updateSnapshot();
    structureVersion++;
}

void FoliageSystem::step(double dt, const FoliageWeather& env, double growthScale, const std::vector<FoliageLocalEnv>* locals){
    stepPlants(dt,env,growthScale,locals);
    stepDetached(dt,env);
    updateSnapshot();
}

void FoliageSystem::stepPlants(double dt, const FoliageWeather& env, double growthScale,
                              const std::vector<FoliageLocalEnv>* locals, const detail::View* view){
    if(!(dt>0) || !std::isfinite(dt)) return;
    ++plantTick;
    advancedPlants=deferredPlants=0;
    work.resize(plants.size());
    bool structureChanged = false;
    for(size_t pi = 0; pi < plants.size(); ++pi){
        Plant& p = plants[pi];
        if(p.animal || p.construction || p.looseOrgan || p.fallAngle>0) continue;
        uint32_t beforeNodes = (uint32_t)p.nodes.size();
        uint32_t beforeLeaves = (uint32_t)p.leaves.size();
        const FoliageLocalEnv* le = (locals && pi < locals->size()) ? &(*locals)[pi] : nullptr;
        auto& w=work[pi];
        int stride=1;
        if(view && view->enabled && dt<=0.051 && growthScale<=8){
            const double reach=std::max(1.0,p.height);
            const double dx=p.x-env.playerX, dz=p.z-env.playerZ;
            const double range=env.playerRadius+reach+0.5;
            const bool reacting=(env.playerPush>0 && dx*dx+dz*dz<range*range) ||
                env.windSpeed>=5 || p.windStress>0.5 || p.growthBudget>=0.95 ||
                std::abs(p.y-env.seaLevel)<0.4 || p.turgor<0.25;
            const auto sample=view->sample({float(p.x),float(p.y+0.5*reach),float(p.z)},
                                            float(reach),reacting);
            float sweep=float(dt*(0.01+env.windSpeed*(0.015+0.025*reach)));
            stride=sample.stride(sweep,w.clock.stride);
        }
        FoliageLocalEnv local=le ? *le : FoliageLocalEnv{};
        if(w.clock.pending>0 && (stride<w.clock.stride || w.growth!=growthScale ||
            (w.ground.soilMoisture<0)!=(local.soilMoisture<0) ||
            std::abs(w.mean.windDirRad-env.windDirRad)>0.25 ||
            std::abs(w.mean.airTempC-env.airTempC)>2 ||
            std::abs(w.mean.rainRate-env.rainRate)>0.001)){
            // Keep the old forcing on its own side of a discontinuity.
            stepPlant(p,w.clock.pending,w.mean,w.growth,&w.ground);
            w.clock={};
            stride=1;
        }
        const double pending=w.clock.pending;
        const double elapsed=w.clock.advance(dt,stride,plantTick,p.seed);
        if(!pending && elapsed){
            stepPlant(p,elapsed,env,growthScale,le);
        } else {
            if(!pending){
                w.mean=env;
                w.growth=growthScale;
                w.ground=local;
            } else {
                auto mix=[t=dt/(dt+pending)](double& accum, double next){ accum+=t*(next-accum); };
                mix(w.mean.rainRate,env.rainRate);
                mix(w.mean.windSpeed,env.windSpeed);
                mix(w.mean.windDirRad,env.windDirRad);
                mix(w.mean.humidity,env.humidity);
                mix(w.mean.airTempC,env.airTempC);
                mix(w.mean.cloudCover,env.cloudCover);
                mix(w.mean.sunIntensity,env.sunIntensity);
                mix(w.mean.sunElevationRad,env.sunElevationRad);
                mix(w.mean.saltSpray,env.saltSpray);
                mix(w.mean.soilMoisture,env.soilMoisture);
                mix(w.mean.seaLevel,env.seaLevel);
                mix(w.mean.time,env.time);
                mix(w.ground.soilMoisture,local.soilMoisture);
                mix(w.ground.saltMul,local.saltMul);
                mix(w.ground.wetness,local.wetness);
                mix(w.ground.burialDelta,local.burialDelta);
            }
            if(!elapsed){ ++deferredPlants; continue; }
            stepPlant(p,elapsed,w.mean,growthScale,&w.ground);
        }
        ++advancedPlants;
        // Gust drag can tear storage organs free. Estimate stalk strength from
        // tissue section, projected area, turgor and damage. Detached bodies
        // then follow the exact same contact and consumption path as harvests.
        if(dt > 0 && env.windSpeed > 0 && !p.dead){
            double speed = canopyWind(p,env);
            double pressure = 0.5*1.225*speed*speed;
            // Skip leaf scans when pressure is below the minimum attachment strength.
            if(pressure > 130*0.25*0.65) for(size_t li = 0; li < p.leaves.size(); ++li){
                const auto& lf = p.leaves[li];
                if(lf.shape < LeafShape::FlowerCluster || !lf.alive || lf.abscised) continue;
                if(lf.node < 0 || size_t(lf.node) >= p.nodes.size()) continue;
                double strength = (130*lf.area + 11000*lf.width*lf.thickness)
                                * (0.25+0.75*lf.health) * (0.65+0.35*lf.turgor);
                if(pressure*lf.area > strength) detachOrgan(*this,pi,li,0,0,0,0,false);
            }
        }
        if(p.nodes.size() != beforeNodes || p.leaves.size() != beforeLeaves) structureChanged = true;
    }
    if(!crabs.empty()) stepWildlife(dt,env);
    if(structureChanged) structureVersion++;
}

void FoliageSystem::updateSnapshot(){
    snapshot.nodes.clear(); snapshot.plants.clear(); snapshot.nodePlant.clear();
    uint64_t totalNodes = 0, totalPlants = 0;
    for(const auto& p : plants){ totalNodes += p.nodes.size(); totalPlants++; }
    snapshot.nodes.reserve((size_t)totalNodes);
    snapshot.plants.reserve((size_t)totalPlants);
    snapshot.nodePlant.reserve((size_t)totalNodes);
    snapshot.plantNodeBase.resize(plants.size());
    for(size_t pi = 0; pi < plants.size(); ++pi){
        const Plant& p = plants[pi];
        snapshot.plantNodeBase[pi] = uint32_t(snapshot.nodes.size());
        // aggregate leaf optics
        double area = 0.0, chl = 0.0, sen = 0.0, wet = 0.0, salt = 0.0, health = 0.0, back = 0.0;
        for(const auto& lf : p.leaves){
            if(!lf.alive || lf.abscised) continue;
            double a = std::max(lf.area, 1e-6);
            area += a; chl += lf.chlorophyll * a; sen += lf.senescence * a; wet += lf.wetness * a;
            salt += lf.saltBurn * a; health += lf.health * a; back += lf.turgor * a;
        }
        double inv = area > 1e-9 ? 1.0 / area : 0.0;
        FoliageGpuPlant gp{};
        gp.a[0] = (float)(chl * inv);
        gp.a[1] = (float)(sen * inv);
        gp.a[2] = (float)(wet * inv);
        gp.a[3] = (float)(clampd(salt * inv, 0.0, 1.0));
        gp.b[0] = (float)(area > 1e-9 ? clampd(health * inv, 0.0, 1.0) : 0.0);
        gp.b[1] = (float)clampd(p.turgor, 0.0, 1.0);
        gp.b[2] = (float)clampd(back * inv, 0.0, 1.0);
        // species tint & seed variation
        gp.b[3] = (float)(p.species == Species::CoconutPalm ? 1.0 : (p.species == Species::CoastalPine ? 2.0 :
                         (p.species == Species::DuneGrass ? 3.0 : 4.0)));
        if (p.construction) gp.b[0] = -p.ember;
        if (p.animal) {
            gp.a[3]=float(snapshot.plantNodeBase[pi]);
            gp.b[3]=-1.0f;
        }
        snapshot.plants.push_back(gp);
        for(uint32_t ni = 0; ni < (uint32_t)p.nodes.size(); ++ni){
            const auto& n = p.nodes[ni];
            FoliageGpuNode gn{};
            gn.pos[0] = (float)n.worldPos[0]; gn.pos[1] = (float)n.worldPos[1]; gn.pos[2] = (float)n.worldPos[2];
            gn.scale = p.animal && p.dead ? 0.0f : 1.0f;
            if(n.kind == NodeKind::Leaf && n.leafIndex < p.leaves.size()){
                const Leaf& lf = p.leaves[n.leafIndex];
                if(lf.abscised || !lf.alive) gn.scale = 0.0f;
                auto pack=[](double a,double b,double c,double d){
                    auto byte=[](double x){return uint32_t(clampd(x,0,1)*255+0.5);};
                    return byte(a) | byte(b)<<8 | byte(c)<<16 | byte(d)<<24;
                };
                gn.optics[0]=pack(lf.chlorophyll,lf.senescence,lf.wetness,lf.saltBurn);
                gn.optics[1]=pack(lf.health,lf.turgor,lf.damage,lf.droop);
                gn.sizeM[0]=float(lf.length);
                gn.sizeM[1]=float(lf.width);
            }
            gn.quat[0] = (float)n.worldQuat[0]; gn.quat[1] = (float)n.worldQuat[1];
            gn.quat[2] = (float)n.worldQuat[2]; gn.quat[3] = (float)n.worldQuat[3];
            snapshot.nodes.push_back(gn);
            snapshot.nodePlant.push_back((uint32_t)pi);
        }
    }
    snapshot.structureVersion = structureVersion;
    updateDetachedTransforms();
}

// One indexed pass over loose parts instead of a search per plant node. The
// renderer can refresh a carried item between the slower plant simulation ticks.
void FoliageSystem::updateDetachedTransforms(){
    for(const auto& part : detached){
        if(part.plant >= snapshot.plantNodeBase.size()) continue;
        size_t index = snapshot.plantNodeBase[part.plant] + size_t(part.node);
        if(index >= snapshot.nodes.size() || snapshot.nodePlant[index] != part.plant) continue;
        FoliageGpuNode& node = snapshot.nodes[index];
        node.scale = part.originalMassKg > part.massKg ? (float)std::cbrt(part.massKg/part.originalMassKg) : 1.0f;
        Q q = qFromNode(part.quat);
        V3d off = qrot(q, V3d{part.centerLocal[0],part.centerLocal[1],part.centerLocal[2]}) * node.scale;
        // Negative scale tells the vertex shader to skip plant bending and
        // heightfield clamping. The rigid solver owns the whole transform.
        node.scale = part.stowed ? 0 : -node.scale;
        node.pos[0] = float(part.pos[0]-off.x);
        node.pos[1] = float(part.pos[1]-off.y);
        node.pos[2] = float(part.pos[2]-off.z);
        for(int k=0;k<4;++k) node.quat[k] = float(part.quat[k]);
    }
}

uint32_t FoliageSystem::totalCells() const {
    uint32_t n = 0; for(const auto& p : plants) n += (uint32_t)p.cells.size(); return n;
}
uint32_t FoliageSystem::totalLeaves() const {
    uint32_t n = 0; for(const auto& p : plants) n += (uint32_t)p.leaves.size(); return n;
}
uint32_t FoliageSystem::totalNodes() const {
    uint32_t n = 0; for(const auto& p : plants) n += (uint32_t)p.nodes.size(); return n;
}

} // namespace fol
} // namespace tl::phys
