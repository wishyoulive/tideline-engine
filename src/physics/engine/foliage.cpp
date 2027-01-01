// Engine-owned procedural foliage: cellular tissue growth, physiology, biomechanics and weather response.
#include "physics/engine/foliage.h"
#include "physics/engine/range_workers.h"
#include "physics/engine/tree_form.h"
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
    double r=p.nodes[node].radiusTip;
    double vol=PI*length*(radius*radius+radius*r+r*r)/3;
    uint32_t first = (uint32_t)p.cells.size();
    addCell(p, CellType::Root, node, 0xFFFFFFFFu, vol * 0.40, 0.30, 0.90, 0.0);
    addCell(p, CellType::Root, node, 0xFFFFFFFFu, vol * 0.23, 0.25, 0.90, 0.0);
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
    if(shape >= LeafShape::SeedHead){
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
    tree::Scale scale{};
    tree::Habit habit{};
};

// The meristem can stop at different internode counts. Fit the completed
// axis once, before computing mass, strength or the first contact pose.
// Keep the generated internode ratios, node IDs and fruit indices.
void finishTree(Plant& p,const GrowthState& gs){
    const bool palm=p.species==Species::CoconutPalm;
    double length=0;
    for(size_t i=2;i<p.nodes.size();++i)
        if(p.nodes[i].kind==NodeKind::Stem) length+=p.nodes[i].length;
    if(!(length>0)) return;
    const auto& habit=gs.habit;
    const V3d out{std::cos(habit.heading),0,std::sin(habit.heading)};
    const auto axis=[&](double t){
        return V3d{0,(palm?tree::palmStem:tree::pineStem)*gs.scale.height*t,0}+
            (out*(habit.lean*t*(.62+.38*t))+cross(out,{0,1,0})*(habit.bow*4*t*(1-t)))*gs.scale.radius;
    };
    const auto radius=[&](double t){
        double r=palm?.20-.084*t+.056*smooth(.84,1,t):.17-.136*t;
        return r*(.5+.5*gs.scale.radius);
    };
    Q previous;
    double t=0,ratio=1;
    unsigned leaders=0;
    int branch=-1;
    for(size_t id=2;id<p.nodes.size();++id){
        auto& n=p.nodes[id];
        if(n.kind==NodeKind::Stem){
            double end=t+n.length/length;
            V3d segment=axis(end)-axis(t);
            Q pose=qFromYTo(segment);
            double volume=n.length*std::pow(n.radiusBase+n.radiusTip,2);
            ratio=len(segment)/n.length;
            n.length*=ratio;
            n.radiusBase=radius(t);
            n.radiusTip=radius(end);
            n.attach[1]=n.parent<0?0:p.nodes[n.parent].length;
            qToNode(qmul(qconj(previous),pose),n.restQuat);
            // Same mean-radius cylinder used by addStemTissueCells.
            double change=n.length*std::pow(n.radiusBase+n.radiusTip,2)/volume;
            for(uint32_t i=0;i<n.cellCount;++i) p.cells[n.firstCell+i].volume*=change;
            previous=pose;
            t=end;
        } else if(n.parent>=0 && p.nodes[n.parent].kind==NodeKind::Stem){
            // The builder emits each whorl before the following internode.
            n.attach[1]*=ratio;
            qToNode(qmul(qconj(previous),qFromNode(n.restQuat)),n.restQuat);
        } else if(!palm && n.kind==NodeKind::Leaf && n.parent>=0 && n.parent!=branch &&
                  p.nodes[n.parent].parent==gs.stemCursor && p.leaves[n.leafIndex].shape==LeafShape::PineCluster){
            // Lateral needles usually fill the entire cluster budget. Give
            // the first spray of each upper bough to the terminal shoot.
            branch=n.parent;
            n.parent=gs.stemCursor;
            auto& leaf=p.leaves[n.leafIndex];
            leaf.restPitch=leaders?.76:.06;
            leaf.restYaw=habit.phase+tree::goldenAngle*leaders;
            leaf.length=n.length=gs.scale.height*(leaders?.45:.53);
            leaf.width=leaf.length*.72;
            leaf.area=leaf.length*leaf.width*.68;
            n.dragArea=n.effectiveDrag=leaf.area*.34;
            n.attach[1]=p.nodes[n.parent].length*(leaders?.85:1.);
            const double s=std::sin(leaf.restPitch);
            qToNode(qFromYTo({s*std::cos(leaf.restYaw),std::cos(leaf.restPitch),
                              s*std::sin(leaf.restYaw)}),n.restQuat);
            ++leaders;
        }
    }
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
            double age=tree::frondAge(fronds);
            double yaw=gs.habit.phase+fronds*tree::goldenAngle+rng.range(-.14,.14);
            double pitch=tree::frondPitch(age)+rng.range(-.09,.09);
            if(fronds<2) pitch+=rng.range(-.045,.045);
            double spread=fronds<3?gs.scale.height:gs.scale.radius;
            double len=(fronds==0?rng.range(3.47,3.66):rng.range(3.72,4.36))*(1.-.075*age)*spread;
            double wid=len*rng.range(.30,.37);
            addLeaf(p,parent,LeafShape::PalmFrond,len,wid,.0022,pitch,yaw,.99-.54*age,rng);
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
                const int whorl=stems-2;
                const double high=sat(whorl/6.);
                const double reach=tree::reach(high);
                int nb = 3 + (int)(rng.unit() * 2.0);
                for(int b = 0; b < nb; ++b){
                    double yaw=gs.habit.phase+whorl*tree::goldenAngle+2*PI*b/nb+rng.range(-.22,.22);
                    double tilt=1.56-.52*high*high+rng.range(-.19,.19);
                    V3d dir{std::sin(tilt) * std::cos(yaw), std::cos(tilt), std::sin(tilt) * std::sin(yaw)};
                    double bl=(reach-.57*std::sqrt(reach*.51))*rng.range(.86,1.09)*gs.scale.radius;
                    double br=.041*(1.-.46*high)*(.5+.5*gs.scale.radius);
                    const Q frame=qFromYTo(dir);
                    int bn=addNode(p,n,NodeKind::Branch,bl,br,br*.45,
                                   {0,p.nodes[n].length*rng.range(.22,.96),0},frame,.04);
                    addStemTissueCells(p, (uint32_t)bn, bl, br, br * 0.45, 0.80);
                    gs.branchTips.push_back(bn);
                    // Stagger short shoots along both sides and point the
                    // terminal one outwards. Upper shoots turn towards sky.
                    int clusters = 3 + (int)(rng.unit() * 3.0);
                    for(int c = 0; c < clusters; ++c){
                        bool terminal=c+1==clusters;
                        double side=terminal?0.:((c+b)%2?1.:-1.);
                        double az=yaw+side*(1.16-.28*c/clusters)+rng.range(-.17,.17);
                        double lift=(terminal?.44:(c+b)%2?-.15:.47)+.28*high+rng.range(-.24,.27);
                        V3d shoot=norm({std::cos(az),lift,std::sin(az)});
                        V3d local=qrot(qconj(frame),shoot);
                        double cl=rng.range(.72,.94)*(1.-.27*high*high)*gs.scale.radius;
                        double attach=(c+rng.range(.58,.96))/clusters;
                        // A long shoot has more gaps between its sprays
                        // than the compact leader. Account for those in
                        // one-sided needle area, drag and light extinction.
                        int leaf=addLeaf(p,bn,LeafShape::PineCluster,cl,cl*.50,.0014,
                                         std::acos(clampd(local.y,-1,1)),std::atan2(local.z,local.x),attach,rng);
                        // Roll the lateral fan about its shoot, keeping the
                        // upper face on the sky side of the tilted bough.
                        qToNode(qmul(qconj(frame),qFromZY(V3d{0,1,0}-shoot*shoot.y,shoot)),
                                p.nodes[p.leaves[leaf].node].restQuat);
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

// A wetland tussock has short basal shoots, each with three ranks of
// sheathing blades. Older outer leaves arch out of the way of the centre.
// The seed spike and supporting culm form one harvestable organ.
void buildSedgeStep(Plant& p,GrowthState& gs,Rng& rng){
    if(!gs.stage){
        addRootBase(p,rng,5,.18,.39,.006);
        gs.stemCursor=addNode(p,-1,NodeKind::Stem,.065,.021,.015,{},{0,0,0,1},.003);
        addStemTissueCells(p,gs.stemCursor,.065,.021,.015,.32);
        gs.stage=1;
        return;
    }
    unsigned clump=unsigned(gs.branchTips.size());
    if(clump<5+p.seed%3){
        double az=clump*2.39996323+rng.range(-.3,.3);
        double pitch=clump?rng.range(.24,.58):.05;
        Q q=qFromYTo({std::sin(pitch)*std::cos(az),std::cos(pitch),std::sin(pitch)*std::sin(az)});
        double height=rng.range(.095,.18);
        int shoot=addNode(p,gs.stemCursor,NodeKind::Stem,height,.010,.007,
                          {0,rng.range(.012,.05),0},q,.017*height);
        addStemTissueCells(p,shoot,height,.010,.007,.29);
        gs.branchTips.push_back(shoot);
        double size=rng.range(.74,1.12)*(.80+.36*((p.seed>>16)&255)/255.);
        for(unsigned b=0;b<6;++b){
            double length=size*rng.range(.77,1.06);
            double yaw=az+b*(2*PI/3)+rng.range(-.26,.26);
            int index=addLeaf(p,shoot,LeafShape::GrassBlade,length,rng.range(.017,.029),.00062,
                    rng.range(.12,.28)+(5-b)*.081,yaw,.11+.15*b,rng);
            p.leaves[index].senescence=.033*(5-b);
        }
        return;
    }
    unsigned k=unsigned(countShape(p,LeafShape::SedgeSpike));
    addLeaf(p,gs.branchTips[k],LeafShape::SedgeSpike,rng.range(.84,1.25),.041,.0011,
            rng.range(.025,.24),rng.range(0,2*PI),.86,rng,.010);
    if(k+1>=2+(p.seed>>4)%3) gs.stage=2;
}

// Sedge and dune grass share green blade tissue. Their reproductive
// organs are distinct even when detached from the original plant.
constexpr LeafShape bladeShape(Species s){
    return herbaceous(s)?LeafShape::GrassBlade:LeafShape(int(s));
}

void ensureInitialCells(Plant& p, const FoliageWeather& env){
    if(!p.cells.empty()) return;
    // seed: one root meristem and one shoot meristem cell (cell-built plant starts here)
    uint32_t seedNode = addNode(p, -1, NodeKind::Stem, 0.03, 0.008, 0.007, V3d{0,0,0}, qFromYTo(V3d{0,1,0}), 0.001);
    addStemTissueCells(p, seedNode, 0.03, 0.008, 0.007, 0.35);
    uint32_t rn = addNode(p, -1, NodeKind::Root, 0.08, 0.006, 0.004, V3d{0,0,0}, qFromYTo(V3d{0,-1,0}), 0.0);
    addRootCells(p, rn, 0.08, 0.006);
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

// The accessible pulp of a detached organ comes from these same reserves.
double fruitMass(LeafShape shape){
    switch(shape){
        case LeafShape::CoconutCluster: return 3.2;
        case LeafShape::PineCone: return 0.12;
        case LeafShape::SeedHead: return 0.045;
        case LeafShape::SedgeSpike: return 0.030;
        case LeafShape::FlowerCluster: return 0.03;
        default: return 0;
    }
}

constexpr double structuralC=0.45;
constexpr double cotyledonLength=.033;
constexpr double latentHeat=2.45e6; // J/kg evaporated

double organHeight(const Plant& p,const SkeletonNode& n){
    const double base=n.worldPos[1]-p.y;
    if(n.kind!=NodeKind::Leaf || p.leaves[n.leafIndex].shape!=LeafShape::PalmFrond)
        return base+n.length;
    // The long, low fronds are not vertical rods. Integrate two half
    // lengths of the same curved midrib used for the visual crown.
    const auto& q=n.worldQuat;
    const double y=1-2*(q[0]*q[0]+q[2]*q[2]), z=2*(q[1]*q[2]-q[0]*q[3]);
    const double age=tree::frondAge(n.leafIndex);
    double height=base,top=base;
    for(double t:{.25,.75}){
        const double angle=tree::frondRise(age)-tree::frondArc(age)*tree::frondBend(t);
        height+=.5*n.length*(y*std::cos(angle)+z*std::sin(angle));
        top=std::max(top,height);
    }
    return top;
}

// Rebuild storage and conductance only for new organs. Leaf water, stem
// capacitance and root hair area depend on the actual local cell volumes.
void buildTissue(Plant& p,size_t i,double tempC){
    auto& t=p.tissues[i];
    auto& n=p.nodes[i];
    Leaf* leaf=n.kind==NodeKind::Leaf?&p.leaves[n.leafIndex]:nullptr;
    const double organ=leaf?fruitMass(leaf->shape):0;
    const double h=std::max(0.0,n.worldPos[1]-p.y+0.5*n.length);
    // A linear pressure-volume curve with a 1.5 MPa working range.
    t.head=clampd(1-9810*h/1.5e6,0.25,1);
    double volume=0, hairs=0, weights=0, walls=0, xylem=0, phloem=0;
    for(uint32_t j=0;j<n.cellCount;++j){
        const auto& c=p.cells[n.firstCell+j];
        volume+=c.volume;
        if(c.type==CellType::RootHair) hairs+=c.volume;
        if(c.type==CellType::Xylem){ xylem+=c.volume; walls+=c.wall*c.volume; }
        if(c.type==CellType::Phloem) phloem+=c.volume;
    }
    for(uint32_t j=0;j<n.cellCount;++j){
        auto& c=p.cells[n.firstCell+j];
        // Tissue-scale dry mass and water storage densities in kg/m³.
        double dry=520, capacity=230, share=1;
        switch(c.type){
            case CellType::Root: case CellType::RootHair: dry=225; capacity=560; break;
            case CellType::Spongy: case CellType::Palisade: dry=175; capacity=470; break;
            case CellType::Meristem: dry=160; capacity=660; share=2; break;
            case CellType::Phloem: dry=250; capacity=530; share=8; break;
            case CellType::Epidermis: dry=250; capacity=380; break;
            default: break;
        }
        c.waterCapKg=c.volume*capacity*t.head;
        double mass=c.volume*dry;
        if(organ>0){
            const double part=organ*c.volume/volume;
            c.waterCapKg=part*(1-c.wall)*0.8*t.head;
            mass=part-0.86*c.waterCapKg;
        }
        c.sugarShare=share*mass;
        weights+=c.sugarShare;
        t.biomassKg+=mass;
        t.waterCapKg+=c.waterCapKg;
    }
    for(uint32_t j=0;j<n.cellCount;++j)
        p.cells[n.firstCell+j].sugarShare/=weights;
    if(n.kind==NodeKind::Root){
        double side=PI*(n.radiusBase+n.radiusTip)*std::hypot(n.length,n.radiusBase-n.radiusTip);
        t.rootArea=side*(1+90*hairs/volume);
        t.xylem=t.waterCapKg/(10+38*n.length);
        p.rootArea+=t.rootArea;
    } else if(leaf){
        t.xylem=t.waterCapKg/(18+25*n.length);
        leaf->temperatureC=tempC;
        p.leafArea+=leaf->area;
    } else {
        // Axial conductance scales as sapwood area divided by length.
        t.xylem=3.8*xylem/(n.length*n.length);
        n.woodFrac=sat(walls/std::max(xylem,1e-20));
        // Effective bending modulus includes the amount of lignified tissue.
        // E I/L in N m per radian. Rupture uses the section modulus in m³.
        const bool grass=herbaceous(p.species);
        const double modulus=grass?6.0e7:(p.species==Species::CoconutPalm?5.0e8:
                             p.species==Species::BeachShrub?2.6e9:6.2e9);
        const double strength=grass?6e6:(p.species==Species::CoconutPalm?16e6:23e6);
        const double r2=n.radiusBase*n.radiusTip;
        const double lignin=0.22+0.78*n.woodFrac;
        n.stiffness=modulus*lignin*PI*r2*r2/(4*n.length);
        n.maxStress=strength*lignin*PI*r2*std::sqrt(r2)/4;
        n.damping=grass?0.36:0.24;
    }
    t.phloem=t.biomassKg/(28+210*n.length);
    if(xylem>0) t.phloem*=phloem/(0.12*volume);
    t.waterKg=t.waterCapKg*0.86;
    t.sugarKg=t.biomassKg*(leaf?0.015:0.007);
    p.sugarKg+=t.sugarKg;
    p.biomassKg+=t.biomassKg;
    p.waterCapKg+=t.waterCapKg;
    p.waterKg+=t.waterKg;
    n.massKg=t.biomassKg+t.waterKg;
    if(n.kind!=NodeKind::Root)
        p.height=std::max(p.height,organHeight(p,n));
}

void updateCrown(Plant& p){
    // The second moment of the spread sets a one-sided reference footprint
    // for optical depth. Use the rest pose so wind does not pump irradiance.
    double spread=0;
    for(const auto& l:p.leaves) if(l.alive && !l.abscised){
        const auto& n=p.nodes[l.node];
        V3d tip=qrot(qFromNode(n.worldQuat),{0,n.length,0});
        double x=n.worldPos[0]-p.x+tip.x,z=n.worldPos[2]-p.z+tip.z;
        spread+=l.area*(x*x+z*z);
    }
    p.crownArea=std::max(0.002,PI*spread/std::max(p.leafArea,1e-8));
}

void syncCells(Plant& p,size_t i,double dt){
    const auto& t=p.tissues[i];
    auto& n=p.nodes[i];
    if(t.waterCapKg<=0) return;
    const bool blade=n.kind==NodeKind::Leaf;
    const Leaf* l=blade?&p.leaves[n.leafIndex]:nullptr;
    const double saturation=sat(t.waterKg/t.waterCapKg);
    const double pressure=5e5*n.turgor;
    for(uint32_t j=0;j<n.cellCount;++j){
        auto& c=p.cells[n.firstCell+j];
        c.carbon=t.sugarKg*c.sugarShare;
        c.water=saturation;
        // A damaged cell can still retain sap in its wall and lumen.
        if(!c.alive){
            c.chlorophyll=c.turgorPa=c.health=0;
            continue;
        }
        c.age+=dt;
        c.turgorPa=pressure*(0.5+0.5*c.wall);
        c.health=blade?l->health:n.health*(0.65+0.35*n.turgor)*(1-0.3*p.temperatureStress);
        if(c.type==CellType::Palisade || c.type==CellType::Spongy)
            c.chlorophyll=sat(l->chlorophyll*(c.type==CellType::Palisade?1.08:0.72));
        else if(c.type==CellType::Petal || c.type==CellType::Fruit)
            c.chlorophyll=l->chlorophyll;
    }
}

// Remove the whole tissue exactly once, including hydraulic capacity.
void shedTissue(Plant& p,size_t index){
    auto& n=p.nodes[index];
    if(index<p.tissues.size()){
        auto& t=p.tissues[index];
        if(t.waterCapKg>0){
            p.exchange.shedWaterKg+=t.waterKg;
            p.exchange.shedCarbonKg+=t.sugarKg+structuralC*t.biomassKg;
            p.waterKg=std::max(0.,p.waterKg-t.waterKg);
            p.waterCapKg=std::max(0.,p.waterCapKg-t.waterCapKg);
            p.biomassKg=std::max(0.,p.biomassKg-t.biomassKg);
            p.carbonKg=p.sugarKg=std::max(0.,p.sugarKg-t.sugarKg);
            if(n.kind==NodeKind::Leaf){
                p.leafArea=std::max(0.,p.leafArea-p.leaves[n.leafIndex].area);
                ++p.deadLeaves;
            }
            t={};
        }
    }
    n.health=n.massKg=n.turgor=0;
    for(uint32_t j=0;j<n.cellCount;++j){
        auto& c=p.cells[n.firstCell+j];
        c.alive=0;
        c.health=c.chlorophyll=c.water=c.carbon=c.turgorPa=0;
    }
}

void shedLeaf(Plant& p,Leaf& l){
    shedTissue(p,l.node);
    l.abscised=true;
    l.alive=false;
    l.health=l.light=l.carbon=l.stomata=0;
}

rd::Vec3 position(const double* v){ return {v[0],v[1],v[2]}; }
void store(double* out,rd::Vec3 v){ out[0]=v.x; out[1]=v.y; out[2]=v.z; }
rd::Quat orientation(const double* q){ return {q[3],q[0],q[1],q[2]}; }

// The centre and principal moments of a tapered circular section follow
// from integrating r(y)^2, y r(y)^2, y^2 r(y)^2 and r(y)^4. Planar blades
// use a thin lamina. Storage organs keep their harvest attachment offsets.
struct Section {
    double center, volume, area, contact;
    rd::Vec3 inertiaPerKg;
};
Section section(const Plant& p,const SkeletonNode& n){
    const double L=n.length;
    if(n.kind==NodeKind::Leaf){
        const auto& l=p.leaves[n.leafIndex];
        double W=l.width,T=l.thickness;
        if(l.shape>=LeafShape::FlowerCluster){
            double center=l.shape==LeafShape::CoconutCluster?-0.56*L:
                          l.shape==LeafShape::PineCone?0.35*L:0.68*L;
            double volume=fruitMass(l.shape)/720.0;
            double r=std::cbrt(0.75*volume/PI);
            double I=0.4*r*r;
            return {center,volume,PI*r*r,r,{I,I,I}};
        }
        return {0.5*L,l.area*T,0.44*l.area,0,
                rd::Vec3{L*L+T*T,W*W+T*T,L*L+W*W}/12};
    }
    double a=n.radiusBase,b=n.radiusTip;
    double S=a*a+a*b+b*b;
    double f=(a*a+2*a*b+3*b*b)/(4*S);
    double m2=(a*a+3*a*b+6*b*b)/(10*S);
    double r2=3*(a*a*a*a+a*a*a*b+a*a*b*b+a*b*b*b+b*b*b*b)/(5*S);
    double I=L*L*(m2-f*f)+0.25*r2;
    return {f*L,PI*L*S/3,0.7853981633974483*(a+b)*L,a,{I,0.5*r2,I}};
}

rd::Mat3 intrinsic(const BranchPiece& part,const Section& s){
    const auto R=part.rotation.toMat3();
    return R*rd::Mat3::diagonal(s.inertiaPerKg*part.massKg)*R.transpose();
}

} // namespace

bool ShedBranch::rebuildGeometry(const Plant& p){
    if(pieces.empty() || root>=p.nodes.size() || pieces.front().node!=root ||
       p.nodes[root].kind==NodeKind::Leaf || p.nodes[root].kind==NodeKind::Root) return false;
    const auto pivot=position(p.nodes[root].worldPos);
    origin={}; inertia={}; supports.clear();
    double volume=0;
    massKg=extent=dragArea=0;
    std::vector<bool> included(p.nodes.size());
    uint32_t last=0;
    for(auto& part:pieces){
        if(part.node>=p.nodes.size() || !(part.massKg>0 && part.massKg<1e9)) return false;
        const auto& n=p.nodes[part.node];
        if(n.kind==NodeKind::Root || (n.kind==NodeKind::Leaf && n.leafIndex>=p.leaves.size())) return false;
        if(part.node!=root && (part.node<=last || size_t(n.parent)>=p.nodes.size() || !included[n.parent]))
            return false;
        if(included[part.node]) return false;
        included[part.node]=true;
        last=part.node;
        part.rotation=orientation(n.worldQuat);
        part.offset=position(n.worldPos)-pivot;
        const auto s=section(p,n);
        origin+=(part.offset+part.rotation.rotate({0,s.center,0}))*part.massKg;
        massKg+=part.massKg;
        volume+=s.volume;
        dragArea+=s.area;
    }
    origin=origin/massKg;
    for(auto& part:pieces){
        part.offset-=origin;
        const auto& n=p.nodes[part.node];
        const auto s=section(p,n);
        auto center=part.offset+part.rotation.rotate({0,s.center,0});
        inertia=inertia+intrinsic(part,s)+
            (rd::Mat3::identity()*rd::lengthSq(center)-rd::Mat3::outer(center,center))*part.massKg;
        if(n.kind==NodeKind::Leaf){
            extent=std::max(extent,rd::length(part.offset)+n.length+p.leaves[n.leafIndex].width);
            if(s.contact>0) supports.push_back({center,s.contact});
        } else {
            auto tip=part.offset+part.rotation.rotate({0,n.length,0});
            extent=std::max({extent,rd::length(part.offset)+n.radiusBase,rd::length(tip)+n.radiusTip});
            supports.push_back({part.offset,n.radiusBase});
            if(n.length>6*n.radiusBase)
                supports.push_back({(part.offset+tip)*0.5,0.5*(n.radiusBase+n.radiusTip)});
            supports.push_back({tip,n.radiusTip});
        }
    }
    origin+=pivot;
    radius=std::cbrt(0.75*volume/PI);
    inertia=inertia.symmetrized();
    return radius>0 && radius<100 && massKg<=1e9 && inertia.det()>1e-30;
}

double speciesDefaultHeight(Species s){
    switch(s){
        case Species::DuneGrass: return 0.55;
        case Species::BeachShrub: return 1.45;
        case Species::CoconutPalm: return 6.8;
        case Species::CoastalPine: return 7.6;
        case Species::RiverSedge: return 1.15;
    }
    return 1.0;
}

bool initPlant(Plant& p, const PlantPlacement& place, const FoliageWeather& envIn){
    p = Plant{};
    if(place.species>Species::RiverSedge) return false;
    p.species = place.species; p.seed = place.seed;
    p.x = place.x; p.y = place.y; p.z = place.z; p.yaw = place.yaw;
    Rng rng(place.seed * 2654435761u + 97u);
    FoliageWeather env = effectiveInitEnv(envIn);
    p.soilMoistureLocal = env.soilMoisture;
    ensureInitialCells(p, env);
    GrowthState gs;
    Species sp = p.species;
    const bool treePlant=sp==Species::CoconutPalm || sp==Species::CoastalPine;
    if(treePlant){
        gs.scale=tree::scale(place.seed,place.ageDays,envIn.soilMoisture);
        gs.habit=tree::habit(sp==Species::CoconutPalm,place.seed>>16);
    }
    // Generate an age-specific initial condition. The initial tissue and
    // soluble reserves are accounted for separately from all live fluxes.
    int days = (place.ageDays > 0.0) ? (int)clampd(place.ageDays,1.0,1e7) :
               (herbaceous(sp) ? 240 : (sp == Species::BeachShrub ? 340 : (sp == Species::CoconutPalm ? 1800 : 2200)));
    int steps = std::min(days, 600);
    double lightBaseline = clampd(env.sunIntensity * std::max(0.25, std::sin(env.sunElevationRad)) * (1.0 - 0.45 * env.cloudCover), 0.08, 1.2);
    double tempFactor = smooth(1.0, 8.0, env.airTempC) * (1.0 - 0.8 * smooth(35.0, 45.0, env.airTempC));
    if(sp == Species::CoconutPalm) tempFactor *= smooth(6.0, 15.0, env.airTempC);
    double growthPerDay = 0.34 * lightBaseline * tempFactor * (0.55 + 0.45 * env.soilMoisture) * env.humidity;
    bool mature=false;
    for(int day = 0; day < steps && !mature; ++day){
        double gain = growthPerDay * (0.45 + 0.55 * env.soilMoisture) * 3.2;
        size_t existing=p.cells.size();
        p.growthBudget += gain;
        int guard = 0;
        while(p.growthBudget >= 1.0 && guard++ < 8){
            // The embryonic meristem is transferred at germination.
            ++p.cells[p.nodes[0].firstCell+p.nodes[0].cellCount-1].divisions;
            ++p.meristemDivisions;
            p.growthBudget -= 1.0;
            size_t beforeNodes = p.nodes.size(), beforeLeaves = p.leaves.size();
            switch(sp){
                case Species::RiverSedge: buildSedgeStep(p,gs,rng); break;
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
            }
            switch(sp){
                case Species::DuneGrass: mature = gs.stage >= 3; break;
                case Species::RiverSedge: mature = gs.stage >= 2; break;
                case Species::BeachShrub: mature = gs.stage >= 5; break;
                case Species::CoconutPalm: mature = gs.stage >= 4; break;
                case Species::CoastalPine: mature = gs.stage >= 4; break;
            }
            if(mature){
                p.growthBudget=std::min(p.growthBudget,0.5);
                // Grass heads retain their original per-day stochastic count
                // and order so older harvested-organ indices remain stable.
                if(sp==Species::DuneGrass && countShape(p,LeafShape::SeedHead)<5) mature=false;
                break;
            }
        }
        for(size_t j=existing;j<p.cells.size();++j)
            p.cells[j].age=(steps-day)*86400.;
    }
    if(treePlant && gs.stage>=2){
        // The two embryonic nodes remain in the list until tissue transfer.
        // Exclude their lengths and volumes from the permanent axis.
        finishTree(p,gs);
    }
    // Apply bounded maturation once per cell. Advancing the target every
    // day made xylem and stored fruit expand exponentially even after maturity.
    for(auto& c:p.cells){
        if(c.age==0) c.age=steps*86400.;
        const double d=c.age/86400.;
        if(c.type==CellType::Xylem){
            c.wall=std::min(0.98,c.wall+0.0006*d);
            c.volume*=1+0.25*sat(d/85.);
        } else c.volume*=1+0.15*sat(d/75.);
        c.targetVolume=c.volume;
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
    // Newly planted shoots without mature foliage start with a cotyledon.
    if(p.leaves.empty()){
        int shoot=0;
        for(size_t i=0;i<p.nodes.size();++i)
            if(p.nodes[i].kind==NodeKind::Stem || p.nodes[i].kind==NodeKind::Branch) shoot=int(i);
        addLeaf(p,shoot,herbaceous(sp)?LeafShape::GrassBlade:LeafShape::BroadLeaf,
                cotyledonLength,0.015,0.0005,0.85,0.0,1.0,rng);
    }
    // Final expansion uses the actual blade area.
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
        else if(lf.shape >= LeafShape::SeedHead) lf.chlorophyll = 0.16;
        else lf.chlorophyll = 0.78;
        lf.turgor = 1.0; lf.health = 1.0;
    }
    p.ageS = (double)days * 86400.0;
    computeTransforms(p);
    p.tissues.resize(p.nodes.size());
    for(size_t i=0;i<p.nodes.size();++i) buildTissue(p,i,env.airTempC);
    updateCrown(p);
    p.carbonKg=p.sugarKg;
    p.biomassGrowthKg=p.biomassKg;
    updateLeafColors(p,env);
    return !p.nodes.empty() && p.biomassKg > 0.0;
}

void computeTransforms(Plant& p){
    // parent indices are always earlier than child indices
    for(size_t i = 0; i < p.nodes.size(); ++i){
        SkeletonNode& n = p.nodes[i];
        if(n.separated()) continue; // retain its exact pose at separation
        Q local{n.restQuat[0],n.restQuat[1],n.restQuat[2],n.restQuat[3]};
        // Bending moments are resolved along branch axes, not parent axes.
        if(n.bendX!=0 || n.bendZ!=0)
            local=qmul(local,qmul(qaxis(1,0,0,n.bendX),qaxis(0,0,1,n.bendZ)));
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
            Q pq{par.worldQuat[0],par.worldQuat[1],par.worldQuat[2],par.worldQuat[3]};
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

static void leafColors(Leaf& l,const FoliageWeather& env,double dt){
    const bool reproductive=l.shape>=LeafShape::FlowerCluster;
    double target=(reproductive?0.14:0.8)*l.health*(1-0.75*l.saltBurn)*(1-0.65*l.senescence);
    double rate=(target>l.chlorophyll?0.000035:0.00010)*(1+20*std::max(0.,env.rainRate));
    // Chlorophyll kinetics use seconds, independent of canopy update stride.
    double change=std::min(1.,dt*rate);
    l.chlorophyll=sat(l.chlorophyll+(target-l.chlorophyll)*change);
    l.droop=sat((1-l.turgor)*1.15+0.18*l.saltBurn+0.20*l.senescence+0.005*env.windSpeed);
}

void updateLeafColors(Plant& p,const FoliageWeather& env){
    for(auto& l:p.leaves) if(l.alive && !l.abscised){
        if(size_t(l.node)<p.tissues.size()) l.carbon=p.tissues[l.node].sugarKg;
        leafColors(l,env,0);
    }
    for(size_t i=0;i<p.tissues.size();++i) syncCells(p,i,0);
}

static double canopyWind(const Plant& p, const FoliageWeather& env){
    double gust = 1.0 + 0.34 * std::sin(env.time * 1.3 + p.seed * 0.01) + 0.17 * std::sin(env.time * 3.3 + p.x * 0.21)
                + 0.09 * std::sin(env.time * 7.7 + p.z * 0.37 + p.seed * 0.013);
    return env.windSpeed * gust;
}

namespace {

// Scalar backward-Euler storage equation on a tree. Eliminate a child's
// unknown into its parent, then recover it during a forward walk. Each edge
// appears with opposite signs in its two compartments. The matrix is an
// M-matrix for nonnegative conductances, including arbitrarily stiff links.
struct Equation {
    double diagonal=0, source=0, link=0;

    void eliminate(Equation& parent,double conductanceDt){
        const double inv=1/(diagonal+conductanceDt);
        link=conductanceDt*inv;
        parent.diagonal+=diagonal*link;
        parent.source+=source*link;
        source*=inv;
    }
    void solve(double parent){ source+=link*parent; }
};

struct BranchWork {
    Equation sap,sugar;
    double transpiration=0;
    double respiration=0;
    double thermalJ=0, heatCapacity=0;
    double layer=0;
    V3d lever{}, weightLever{};
    double mass=0, inertia=0;
};

struct Canopy {
    static constexpr int layers=14;
    double cover[layers]{};
    void build(const Plant& p,std::vector<BranchWork>& work){
        const double heightScale=(layers-1.001)/std::max(p.height,0.01);
        for(auto& l:p.leaves) if(l.alive && !l.abscised){
            const auto& n=p.nodes[l.node];
            double up=1-2*(n.worldQuat[0]*n.worldQuat[0]+n.worldQuat[2]*n.worldQuat[2]);
            double h=(n.worldPos[1]-p.y+0.5*n.length*up)*heightScale;
            double z=work[l.node].layer=clampd(h,0,layers-1.001);
            int k=int(z);
            cover[k]+=l.area*(1-(z-k));
            cover[k+1]+=l.area*(z-k);
        }
        double above=0;
        const double extinction=0.54/std::max(0.002,p.crownArea);
        for(int k=layers-1;k>=0;--k){
            double area=cover[k];
            cover[k]=std::exp(-extinction*(above+0.5*area));
            above+=area;
        }
    }
    double light(double z) const {
        int k=int(z);
        return cover[k]+(z-k)*(cover[k+1]-cover[k]);
    }
};

// Pressure differences between living tissues move water. Soluble reserves
// move along phloem concentration gradients between the very same nodes.
// A zero-storage collar joins the otherwise separate root and shoot axes.
void transport(Plant& p,double dt,std::vector<BranchWork>& work){
    BranchWork collar;
    for(size_t i=p.nodes.size();i-->0;){
        auto& t=p.tissues[i];
        if(t.waterCapKg<=0) continue;
        const auto& n=p.nodes[i];
        auto& a=work[i];
        auto& b=n.parent>=0?work[n.parent]:collar;
        double conductance=n.broken?0.0:n.health;
        a.sap.eliminate(b.sap,dt*t.xylem*conductance);
        a.sugar.eliminate(b.sugar,dt*t.phloem*conductance);
    }
    if(collar.sap.diagonal>0) collar.sap.source/=collar.sap.diagonal;
    if(collar.sugar.diagonal>0) collar.sugar.source/=collar.sugar.diagonal;
    p.waterKg=0;
    p.sugarKg=0;
    for(size_t i=0;i<p.nodes.size();++i){
        auto& t=p.tissues[i];
        if(t.waterCapKg<=0) continue;
        auto& n=p.nodes[i];
        auto& a=work[i];
        const auto& b=n.parent>=0?work[n.parent]:collar;
        a.sap.solve(b.sap.source);
        a.sugar.solve(b.sugar.source);
        t.waterKg=a.sap.source*t.waterCapKg;
        t.sugarKg=a.sugar.source*t.biomassKg;
        const double spent=std::min(t.sugarKg,a.respiration);
        t.sugarKg-=spent;
        p.exchange.respiredCarbonKg+=spent;
        a.respiration-=spent;
        n.massKg=t.waterKg+t.biomassKg;
        p.waterKg+=t.waterKg;
        p.sugarKg+=t.sugarKg;
    }
    p.carbonKg=p.sugarKg;
}

struct LeafClimate {
    double temp,humidity,airDeficit,slope,convective,thermalLoss,darkResp;
    explicit LeafClimate(const FoliageWeather& e){
        temp=clampd(e.airTempC,-80,80);
        humidity=sat(e.humidity);
        double q=237.3+temp;
        double esat=0.6108*std::exp(17.27*temp/q); // kPa
        airDeficit=esat*(1-humidity);
        slope=esat*(17.27*237.3)/(q*q);
        // Net longwave loss to the sky and linearized two-sided emission.
        thermalLoss=58*(1-0.75*humidity)*(1-0.8*sat(e.cloudCover));
        double k=temp+273.15;
        convective=5+8*0.97*5.670374419e-8*k*k*k;
        darkResp=std::exp(0.069314718*(temp-20));
    }
};

// A thermal storage term, sensible heat and latent loss share one linearized
// leaf energy balance. The actual vapour flux is limited by the hydraulic
// solve. Its latent energy is subtracted only after that solve.
void demand(Plant& p,Leaf& l,BranchWork& a,const LeafClimate& air,
            double dt,double wind,double rain,double opt){
    const auto& t=p.tissues[l.node];
    const double area=l.area;
    // Only living palisade and spongy cells can capture carbon. Removing
    // mesophyll changes uptake even if the organ is still attached.
    double volume=0, pigments=0;
    if(l.shape<LeafShape::FlowerCluster) for(uint32_t i=0;i<l.cellCount;++i){
        const auto& c=p.cells[l.firstCell+i];
        if(c.type!=CellType::Palisade && c.type!=CellType::Spongy) continue;
        volume+=c.volume;
        if(c.alive) pigments+=c.chlorophyll*c.volume;
    }
    const double chlorophyll=volume>0?pigments/volume:0;
    double light=l.light/(l.light+0.19);
    double open=chlorophyll>0?light*l.turgor*l.health*(1-l.saltBurn)/(1+0.34*air.airDeficit):0;
    l.stomata=sat(open);
    double convection=5.9*std::sqrt((0.08+wind)/std::max(0.018,l.width));
    double conductance=(1.5e-6+5.2e-5*l.stomata)*(1-0.82*std::max(l.wetness,rain));
    double boundary=5.5e-6*(convection+4);
    double g=conductance*boundary/(conductance+boundary);
    double heat=4180*t.waterKg+1380*t.biomassKg;
    double areaDt=area*dt;
    double radiation=930*(0.42+0.19*chlorophyll)*l.light-air.thermalLoss;
    a.thermalJ=heat*(l.temperatureC-air.temp)+areaDt*radiation;
    a.heatCapacity=heat+(air.convective+convection)*areaDt;
    double delta=(a.thermalJ-areaDt*latentHeat*g*air.airDeficit)/
                 (a.heatCapacity+areaDt*latentHeat*g*air.slope);
    a.transpiration=areaDt*g*std::max(0.,air.airDeficit+air.slope*delta);
    a.sap.diagonal+=a.transpiration;
    // Photosynthesis is paid into the illuminated mesophyll compartment.
    // At saturation, 30 micromoles of fixed carbon / m² / s.
    const double theta=(air.temp+delta-opt)/13.;
    double fixed=areaDt*(3.6e-7*open*chlorophyll*(1-l.senescence))/
                 (1+theta*theta*(1+0.5*theta*theta));
    a.sugar.source+=fixed;
    p.exchange.fixedCarbonKg+=fixed;
    a.respiration+=areaDt*1.25e-8*air.darkResp;
}

namespace juvenile {
// Live shoots retain their original collar, root and cotyledon. New, scaled
// internodes carry the crown as it opens. Heights, radii and blade lengths
// are in metres and refer to the last juvenile division of a healthy plant.
struct Form {
    unsigned divisions,segments,roots,branches,blades;
    double height,radius,rootLength,rootRadius,firstBlade,blade,widthRatio,thickness;
};
constexpr Form forms[]={
    {52,1,3,6,52, .065,.016,.35,.008,.034,.64,.041,.0007},
    {74,3,3,12,150, .85,.045,.38,.020,.010,.168,.64,.0011},
    {96,9,4,0,16, 4.85,.175,.54,.030,.023,3.46,.27,.0022},
    {96,9,4,23,90, 5.42,.155,.62,.029,.011,.53,.72,.0014},
    {58,1,5,6,36, .065,.021,.30,.006,.040,.89,.022,.00062}
};
constexpr double yield=.8,reserveFloor=.002,rootAdvance=.55;
struct Fruit {
    LeafShape shape;
    double length,width,thickness,area,pigment;
};
constexpr Fruit fruits[]={
    {LeafShape::SeedHead,.48,.030,.0012,.010,.20},
    {LeafShape::FlowerCluster,.09,.085,.0015,.009,.10},
    {LeafShape::CoconutCluster,.45,.30,.004,.035,.16},
    {LeafShape::PineCone,.16,.095,.002,.010,.16},
    {LeafShape::SedgeSpike,1.08,.041,.0011,.010,.16}
};
struct Size {
    double height,radius,rootLength,rootRadius,blade;
    Size(const Form& form,unsigned division){
        const double t=double(division-1)/(form.divisions-1);
        auto scale=[t](double from,double to){return from*std::pow(to/from,t);};
        height=scale(.023,form.height);
        radius=scale(.00090,form.radius);
        // Lateral roots establish ahead of the canopy. Earlier investment
        // in conductive area supports the subsequent flush of larger leaves.
        const double rootTime=t+rootAdvance*t*(1-t);
        rootLength=.012*std::pow(form.rootLength/.012,rootTime);
        rootRadius=.00038*std::pow(form.rootRadius/.00038,rootTime);
        blade=scale(form.firstBlade,form.blade);
    }
};

void volume(Plant& p,const SkeletonNode& n,double ratio){
    for(uint32_t j=0;j<n.cellCount;++j){
        auto& c=p.cells[n.firstCell+j];
        c.volume*=ratio;
        c.targetVolume*=ratio;
    }
}

int shoot(Plant& p,int parent,NodeKind kind,double length,double base,double tip,
          double attachment,Q rest,double lignin){
    auto i=addNode(p,parent,kind,length,base,tip,
                   {0,p.nodes[parent].length*attachment,0},rest,length*(base+tip));
    addStemTissueCells(p,i,length,base,tip,lignin);
    // The mature generator uses a 2 cm lower bound for shoot volume.
    // Unfolding buds can be smaller and must pay for their actual size.
    if(length<.02) volume(p,p.nodes[i],length/.02);
    return i;
}

void axis(Plant& p,Rng& rng,const Form& form,const Size& s){
    int parent=0;
    const bool palm=p.species==Species::CoconutPalm;
    for(unsigned j=0;j<form.segments;++j){
        double lean=palm?.023:.012;
        Q q=qFromYTo({rng.range(-lean,lean),1,rng.range(-lean,lean)});
        double taper=herbaceous(p.species)?.25:(palm?.35:.66);
        double base=s.radius*(1-taper*j/form.segments);
        double tip=s.radius*(1-taper*(j+1)/form.segments);
        double lignin=herbaceous(p.species)?.35:(palm?.53:.75);
        parent=shoot(p,parent,NodeKind::Stem,s.height/form.segments,base,tip,1,q,lignin);
    }
    addRootBase(p,rng,int(form.roots),s.rootLength*.76,s.rootLength*1.2,s.rootRadius);
}

// Expand existing cells and their actual geometry together. Radial growth
// of the collar keeps its top connected to the widening first internode.
void expand(Plant& p,size_t start,const Size& from,const Size& to){
    auto& base=p.nodes[0];
    double old=base.radiusBase+base.radiusTip;
    base.radiusTip=std::max(base.radiusTip,to.radius);
    base.radiusBase=std::max(base.radiusBase,1.06*to.radius);
    base.dragArea=(base.radiusBase+base.radiusTip)*base.length;
    double ratio=(base.radiusBase+base.radiusTip)/old;
    volume(p,base,ratio*ratio);
    const double axial=to.height/from.height;
    for(size_t i=start;i<p.nodes.size();++i){
        auto& n=p.nodes[i];
        if(n.parent>=int(start)) n.attach[1]*=axial;
        if(n.kind==NodeKind::Leaf){
            auto& l=p.leaves[n.leafIndex];
            if(l.abscised) continue;
            double blade=to.blade/from.blade;
            l.length*=blade;
            n.length=l.length;
            l.width*=blade;
            l.area*=blade*blade;
            n.dragArea=l.area*.34;
            volume(p,n,blade*blade);
            continue;
        }
        bool root=n.kind==NodeKind::Root;
        double length=root?to.rootLength/from.rootLength:axial;
        double radius=root?to.rootRadius/from.rootRadius:to.radius/from.radius;
        n.length*=length;
        n.radiusBase*=radius;
        n.radiusTip*=radius;
        if(root){
            n.attach[0]*=radius;
            n.attach[2]*=radius;
        } else n.dragArea=n.length*(n.radiusBase+n.radiusTip);
        volume(p,n,length*radius*radius);
    }
}

// New leaves use the same geometry and tissue builders as initial plants.
// Successive azimuths follow the golden angle. Pines taper toward the top,
// grass opens basal tillers, shrubs fan outward and palms crown the axis.
void flush(Plant& p,Rng& rng,size_t first,const Form& form,const Size& size,unsigned phase){
    const auto sp=p.species;
    std::vector<int> branches;
    unsigned blades=0;
    for(size_t i=first;i<p.nodes.size();++i){
        if(p.nodes[i].kind==NodeKind::Branch) branches.push_back(int(i));
        if(p.nodes[i].kind==NodeKind::Leaf) ++blades;
    }
    auto target=1+(phase-1)*(form.blades-1)/(form.divisions-1);
    for(;blades<target;++blades){
        double az=blades*2.39996323+rng.range(-.23,.23);
        int parent=int(first+form.segments-1);
        if(form.branches){
            if(blades<form.branches){
                double pitch=rng.range(.40,.85),reach=1.2,base=.62;
                if(sp==Species::CoastalPine){
                    unsigned level=2+blades%7;
                    parent=int(first)+int(level);
                    pitch=1.38-.064*level;
                    reach=.44-.034*level;
                    base=.25-.009*level;
                } else if(sp==Species::RiverSedge){
                    pitch=rng.range(.22,.54);
                    reach=rng.range(1.4,2.35);
                    base=.47;
                } else if(sp==Species::BeachShrub){
                    parent=int(first+blades%form.segments);
                    pitch=rng.range(.52,1.18);
                    reach=rng.range(.65,1.10);
                    base=.29;
                }
                Q q=qFromYTo({std::cos(az)*std::sin(pitch),std::cos(pitch),std::sin(az)*std::sin(pitch)});
                double radius=size.radius*base;
                bool grass=herbaceous(sp);
                branches.push_back(shoot(p,parent,NodeKind::Branch,size.height*reach,radius,
                                        (grass?.78:.52)*radius,rng.range(.36,.91),q,
                                        grass?.32:(sp==Species::CoastalPine?.80:.59)));
            }
            parent=branches[blades%form.branches];
        }
        const bool palm=sp==Species::CoconutPalm;
        double pitch=palm?.48+.86*blades/form.blades:rng.range(.34,1.29);
        if(sp==Species::RiverSedge){
            az=(blades%form.branches)*2.39996323+(blades/form.branches)*(2*PI/3)+rng.range(-.22,.22);
            pitch=rng.range(.12,.28)+(5-blades/form.branches)*.081;
        }
        double length=size.blade*rng.range(.76,1.15);
        addLeaf(p,parent,bladeShape(sp),length,length*form.widthRatio,form.thickness,pitch,az,
                palm?.95:rng.range(.48,1),rng);
    }
}

// Build an isolated proposal so organ creation, hydraulics and structural
// costs either all fit or none of the edits reach the live plant. Reuse
// existing cell ages, damage and tissue shares. Growth has no water source.
bool settle(Plant& next,const Plant& old,double tempC){
    computeTransforms(next);
    next.tissues.assign(next.nodes.size(),{});
    next.biomassKg=next.waterKg=next.waterCapKg=next.sugarKg=0;
    next.height=next.rootArea=next.leafArea=0;
    for(size_t i=0;i<next.nodes.size();++i){
        const auto& n=next.nodes[i];
        if(n.kind==NodeKind::Leaf && next.leaves[n.leafIndex].abscised) continue;
        double temperature=i<old.nodes.size() && n.kind==NodeKind::Leaf?
                           old.leaves[n.leafIndex].temperatureC:tempC;
        buildTissue(next,i,temperature);
    }
    const double mass=next.biomassKg-old.biomassKg;
    const double cost=mass*structuralC/yield;
    const double reserve=old.sugarKg-cost;
    if(!(mass>0 && reserve>=reserveFloor*next.biomassKg && old.waterKg>=.55*next.waterCapKg &&
         old.waterKg<=next.waterCapKg)) return false;

    // Pay pro rata from all connected compartments. Use existing stores
    // to wet new capacity, keeping established gradients between organs.
    double kept=0;
    const double keepWater=std::min(1.,old.waterCapKg/next.waterCapKg);
    const double keepSugar=reserve/old.sugarKg*(old.biomassKg/next.biomassKg);
    for(size_t i=0;i<next.tissues.size();++i){
        auto& t=next.tissues[i];
        const Tissue source=i<old.tissues.size()?old.tissues[i]:Tissue{};
        t.waterKg=std::min(source.waterKg,t.waterCapKg)*keepWater;
        kept+=t.waterKg;
        t.sugarKg=source.sugarKg*keepSugar+(t.biomassKg-source.biomassKg)*reserve/next.biomassKg;
        if(!(t.sugarKg>=0)) return false;
    }
    double fill=(old.waterKg-kept)/std::max(1e-16,next.waterCapKg-kept);
    for(size_t i=0;i<next.tissues.size();++i){
        auto& t=next.tissues[i];
        auto& n=next.nodes[i];
        t.waterKg+=(t.waterCapKg-t.waterKg)*fill;
        n.massKg=t.biomassKg+t.waterKg;
        if(n.kind==NodeKind::Leaf) next.leaves[n.leafIndex].carbon=t.sugarKg;
    }
    next.sugarKg=next.carbonKg=reserve;
    next.waterKg=old.waterKg;
    next.biomassGrowthKg+=mass;
    next.exchange.growthCarbonKg+=mass*structuralC;
    next.exchange.respiredCarbonKg+=cost*(1-yield);
    ++next.growthEvents;
    ++next.meristemDivisions;
    updateCrown(next);
    return true;
}

// A legacy or externally authored skeleton can have independent meristem
// counts. Require this growth program's actual layout before using offsets.
bool growingAxis(const Plant& p,const Form& form,size_t first,unsigned phase){
    const unsigned blades=1+(phase-1)*(form.blades-1)/(form.divisions-1);
    const unsigned branches=std::min(form.branches,blades);
    if(first+form.segments+form.roots+branches+blades!=p.nodes.size()) return false;
    size_t j=first;
    for(unsigned k=0;k<form.segments;++k,++j){
        auto& n=p.nodes[j];
        if(n.kind!=NodeKind::Stem || n.parent!=(k?int(j)-1:0)) return false;
    }
    for(unsigned k=0;k<form.roots;++k,++j)
        if(p.nodes[j].kind!=NodeKind::Root) return false;
    for(unsigned k=0;k<blades;++k){
        if(k<branches && p.nodes[j++].kind!=NodeKind::Branch) return false;
        const auto& n=p.nodes[j++];
        if(n.kind!=NodeKind::Leaf || p.leaves[n.leafIndex].shape!=bladeShape(p.species)) return false;
    }
    return true;
}

double minimumCost(const Form& f){
    const double ratio=std::min({f.height/.023*std::pow(f.radius/.00090,2),
                                 std::pow(f.rootLength/.012*std::pow(f.rootRadius/.00038,2),1-rootAdvance),
                                 std::pow(f.blade/f.firstBlade,2)});
    return (std::pow(ratio,1./(f.divisions-1))-1)*(structuralC/yield+reserveFloor);
}

bool recruited(const Plant& p){
    // A generated mature canopy begins with permanent roots. One-day
    // seedlings and their older saves retain the three embryonic organs.
    return p.nodes.size()>=3 && p.nodes[0].kind==NodeKind::Stem && p.nodes[1].kind==NodeKind::Root &&
           p.nodes[2].kind==NodeKind::Leaf && !p.leaves.empty() && p.leaves[0].node==2 &&
           p.leaves[0].length==cotyledonLength;
}

// When a recruit has filled its reserve, decline the surplus carbon
// before the phloem solve. A water-limited sapling can wait for rain
// without storing years of photosynthate in a few grams of tissue.
void storageLimit(Plant& p,std::vector<BranchWork>& work,double incoming){
    if(p.nodes.front().kind!=NodeKind::Stem) return;
    const double room=std::max(0.,.25*p.biomassKg-p.sugarKg);
    if(incoming<=room || !recruited(p)) return;
    const double fraction=room/incoming;
    for(const auto& l:p.leaves){
        auto& source=work[l.node].sugar.source;
        double old=p.tissues[l.node].sugarKg;
        source=old+(source-old)*fraction;
    }
    p.exchange.fixedCarbonKg-=incoming-room;
}

bool develop(Plant& p,double tempC){
    if(!recruited(p)) return false;
    const auto& form=forms[int(p.species)];
    // A legacy cotyledon can already have additional blades on its collar.
    size_t first=3;
    while(first<p.nodes.size() && p.nodes[first].kind==NodeKind::Leaf) ++first;
    unsigned previous=0;
    if(first<p.nodes.size()){
        const auto& shoot=p.nodes[first];
        if(shoot.kind!=NodeKind::Stem || shoot.parent!=0) return false;
        previous=p.cells[shoot.firstCell+shoot.cellCount-1].divisions;
        if(!previous || previous>form.divisions) return false;
    }
    const bool flowering=previous==form.divisions;
    const auto& fruit=fruits[int(p.species)];
    const double available=p.sugarKg-reserveFloor*p.biomassKg;
    if(p.stand.suppression>=1 || available<=0 || p.waterKg<.58*p.waterCapKg) return true;
    // Avoid constructing a proposal when even stretching the existing
    // tissues at the slowest of the three growth ratios is unaffordable.
    if(previous){
        if(flowering){
            if(available<.15*fruitMass(fruit.shape)) return true;
        } else {
            static const double lower[]={minimumCost(forms[0]),minimumCost(forms[1]),
                                         minimumCost(forms[2]),minimumCost(forms[3]),minimumCost(forms[4])};
            double expanding=p.biomassKg;
            for(size_t i=0;i<first;++i) expanding-=p.tissues[i].biomassKg;
            if(available<expanding*lower[int(p.species)]) return true;
        }
        if(!growingAxis(p,form,first,previous)) return false;
    }
    if(std::any_of(p.nodes.begin(),p.nodes.end(),[](const auto& n){return n.broken || n.separated();}))
        return false;
    p.growthBudget-=1;
    Plant next=p;
    Rng rng(p.seed^((previous+1)*0x9e3779b9u));
    if(flowering){
        // A mature recruit can eventually produce one seed-bearing organ.
        // The same mass and reserve check applies to this final division.
        int parent=int(first)+int(form.segments)-1;
        int index=addLeaf(next,parent,fruit.shape,fruit.length,fruit.width,fruit.thickness,
                          herbaceous(p.species)?.22:1.14,rng.range(0,2*PI),.87,rng,fruit.area);
        next.leaves[index].chlorophyll=fruit.pigment;
    } else {
        Size size(form,previous+1);
        if(previous) expand(next,first,Size(form,previous),size);
        else axis(next,rng,form,size);
        flush(next,rng,first,form,size,previous+1);
    }
    if(next.nodes.size()>1024 || next.leaves.size()>512) return true;
    const auto& tip=next.nodes[first];
    ++next.cells[tip.firstCell+tip.cellCount-1].divisions;
    if(settle(next,p,tempC)) p=std::move(next);
    return true;
}
} // namespace juvenile

// A growing tip pays for dry matter and growth respiration from its local
// reserve. Scaling the developmental clock never scales available mass.
void grow(Plant& p,double potential,double tempC){
    if(!(potential>0) || p.turgor<0.4 || p.health<0.25) return;
    p.growthBudget=std::min(2.,p.growthBudget+potential/std::max(1e-8,p.leafArea*0.0012));
    if(p.growthBudget<1) return;
    if(juvenile::develop(p,tempC)) return;
    int candidate=-1;
    double best=0;
    for(size_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        if(n.broken || n.turgor<0.4 || n.kind==NodeKind::Leaf || n.kind==NodeKind::Root) continue;
        auto& t=p.tissues[i];
        double supply=std::min(t.sugarKg,t.waterKg*0.25);
        if(supply>best){ candidate=int(i); best=supply; }
    }
    if(candidate<0) return;
    const auto& n=p.nodes[candidate];
    auto& mer=p.cells[n.firstCell+n.cellCount-1];
    if(!mer.alive || mer.type!=CellType::Meristem) return;
    auto& source=p.tissues[candidate];
    // Secondary tissue expansion increases capacity but creates no water.
    double dv=std::max(0.,std::min(mer.volume*0.004,1.5*mer.targetVolume-mer.volume));
    double mass=dv*160;
    const double yield=0.8;
    if(source.sugarKg<mass*structuralC/yield) return;
    double cap=dv*660*source.head;
    mer.volume+=dv;
    mer.waterCapKg+=cap;
    source.waterCapKg+=cap;
    source.biomassKg+=mass;
    p.waterCapKg+=cap;
    p.biomassKg+=mass;
    size_t meristem=n.firstCell+n.cellCount-1;
    p.growthBudget-=1;
    // A sparse crown can invest in an additional blade. Organ indices are
    // append-only so already detached fruit and saved harvests stay valid.
    constexpr int targets[]={52,160,16,90,36};
    int target=targets[int(p.species)];
    if(int(p.leaves.size())-int(p.deadLeaves)<target && int(p.leaves.size())<2*target){
        bool grass=herbaceous(p.species);
        bool sedge=p.species==Species::RiverSedge;
        double width=sedge?.022:grass?0.042:(p.species==Species::CoconutPalm?0.32:0.72);
        double thickness=sedge?.00062:grass?0.0007:0.0014;
        double aspect=(grass?0.62:0.68)*width;
        double supply=std::max(0.,best-mass*structuralC/yield);
        double area=std::min(aspect*(grass?0.7:0.04),0.4*supply/(160*thickness));
        if(area>1e-5){
            double length=std::sqrt(area/aspect);
            LeafShape shape=bladeShape(p.species);
            Rng rng(p.seed^p.meristemDivisions*0x9e3779b9u);
            size_t index=p.nodes.size();
            addLeaf(p,candidate,shape,length,length*width,thickness,rng.range(0.35,1.25),
                    p.leaves.size()*2.39996323,rng.range(0.55,1.0),rng,area);
            computeTransforms(p);
            p.tissues.emplace_back();
            buildTissue(p,index,tempC);
            auto& donor=p.tissues[candidate]; // vectors can reallocate
            const auto& bud=p.tissues[index];
            donor.waterKg-=bud.waterKg;
            donor.sugarKg-=bud.sugarKg;
            p.waterKg-=bud.waterKg;
            p.sugarKg-=bud.sugarKg;
            mass+=bud.biomassKg;
            ++p.growthEvents;
            updateCrown(p);
        }
    }
    if(mass<=0) return;
    ++p.cells[meristem].divisions;
    ++p.meristemDivisions;
    double cost=mass*structuralC/yield;
    p.tissues[candidate].sugarKg-=cost;
    p.sugarKg-=cost;
    p.carbonKg=p.sugarKg;
    p.biomassGrowthKg+=mass;
    p.exchange.growthCarbonKg+=mass*structuralC;
    p.exchange.respiredCarbonKg+=cost*(1-yield);
}

double ruptureMoment(const SkeletonNode& n){
    // The wet section modulus and species strength are baked in maxStress.
    // Loss of turgor weakens a young culm more than a lignified shoot.
    return std::max(1e-9,n.maxStress*(0.25+0.75*n.health)*
                    (1-0.45*(1-n.turgor)*(1-n.woodFrac)));
}

// Joint velocities are expressed about local X then Z. Carry both the
// parent's translation and angular motion to each attachment before
// projecting the moving subtree onto a single free rigid body.
struct JointMotion {
    rd::Vec3 velocity,omega;
    bool member=false;
};

bool release(Plant& p,uint32_t root,std::vector<ShedBranch>* branches,uint32_t plant,
             rd::Vec3 point={},rd::Vec3 strike={}){
    if(root>=p.nodes.size() || p.nodes[root].separated() || p.tissues[root].waterCapKg<=0) return false;
    ShedBranch body;
    body.plant=plant;
    body.root=root;
    body.groundY=p.y;
    std::vector<JointMotion> motion(p.nodes.size());
    for(uint32_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        const auto& t=p.tissues[i];
        if(t.waterCapKg<=0 || n.separated() || n.kind==NodeKind::Root) continue;
        auto& m=motion[i];
        if(n.parent>=0){
            const auto& par=motion[n.parent];
            const auto arm=position(n.worldPos)-position(p.nodes[n.parent].worldPos);
            m.velocity=par.velocity+rd::cross(par.omega,arm);
            m.omega=par.omega;
            m.member=par.member;
        }
        if(n.bendVX!=0 || n.bendVZ!=0)
            m.omega+=orientation(n.worldQuat).rotate(
                {std::cos(n.bendZ)*n.bendVX,-std::sin(n.bendZ)*n.bendVX,n.bendVZ});
        m.member |= i==root;
        if(!m.member) continue;
        body.pieces.push_back({i,t.waterKg+t.biomassKg,{},{}});
        body.waterKg+=t.waterKg;
        body.biomassKg+=t.biomassKg;
        body.sugarKg+=t.sugarKg;
    }
    if(!body.rebuildGeometry(p)) return false;
    body.carbonKg=body.sugarKg+structuralC*body.biomassKg;
    body.impulse=strike;
    body.angularImpulse=rd::cross(point-body.origin,strike);
    for(const auto& part:body.pieces){
        auto& n=p.nodes[part.node];
        const auto& m=motion[part.node];
        const auto s=section(p,n);
        auto offset=part.rotation.rotate({0,s.center,0});
        auto momentum=(m.velocity+rd::cross(m.omega,offset))*part.massKg;
        body.impulse+=momentum;
        body.angularImpulse+=intrinsic(part,s)*m.omega+rd::cross(part.offset+offset,momentum);
        n.broken=true;
        n.bendX=n.bendZ=n.bendVX=n.bendVZ=n.effectiveDrag=0;
        if(n.kind==NodeKind::Leaf){
            auto& l=p.leaves[n.leafIndex];
            // The rigid leaf keeps its last optical state, but cannot
            // exchange sap, photosynthesise, or be harvested a second time.
            l.abscised=true;
            l.alive=false;
            l.light=l.carbon=l.stomata=0;
        }
        shedTissue(p,part.node);
    }
    store(body.pos,body.origin);
    store(body.vel,body.impulse/body.massKg);
    store(body.angVel,body.inertia.inverse()*body.angularImpulse);
    if(branches) branches->push_back(std::move(body));
    p.growthBudget=0;
    p.height=p.leafArea=0;
    double health=0,pressure=0;
    for(const auto& n:p.nodes) if(!n.separated() && n.kind!=NodeKind::Root && n.massKg>0){
        p.height=std::max(p.height,organHeight(p,n));
        if(n.kind!=NodeKind::Leaf) continue;
        const auto& leaf=p.leaves[n.leafIndex];
        p.leafArea+=leaf.area;
        health+=leaf.health*leaf.area;
        pressure+=leaf.turgor*leaf.area;
    }
    p.health=p.leafArea>0?health/p.leafArea:0;
    p.turgor=p.leafArea>0?pressure/p.leafArea:0;
    p.waterStress=1-p.turgor;
    p.dead=p.leafArea==0;
    if(p.dead) for(auto& c:p.cells) c.alive=0;
    updateCrown(p);
    return true;
}

// First moments of projected area include each lever arm exactly once.
// A short twig does not inherit the full crown height as a bending lever.
bool windForces(Plant& p,double dt,const FoliageWeather& env,std::vector<BranchWork>& work,
                double sunPower,V3d sun){
    V3d wind{std::sin(env.windDirRad),0,std::cos(env.windDirRad)};
    const double speed=canopyWind(p,env);
    const double turn=std::min(0.06,0.00045*dt);
    for(auto& n:p.nodes) n.effectiveDrag=0;
    for(size_t i=p.nodes.size();i-->0;){
        auto& n=p.nodes[i];
        if(n.separated()) continue;
        const Q q{n.worldQuat[0],n.worldQuat[1],n.worldQuat[2],n.worldQuat[3]};
        V3d axis=qrot(q,{0,1,0});
        double area=0;
        if(n.kind==NodeKind::Leaf){
            Leaf& l=p.leaves[n.leafIndex];
            if(!l.alive || l.abscised) continue;
            V3d normal=qrot(q,{0,0,1});
            bool blade=l.shape<LeafShape::FlowerCluster;
            double facing=std::abs(dot(normal,wind));
            area=l.area*(blade?0.14+0.64*facing:0.68);
            if(blade && sunPower>0){
                // Rotate around the blade axis toward the illuminated face.
                // Work in the leaf's own frame, with gravity providing wilt.
                V3d localSun=qrot(qconj(q),sun+V3d{0,0.25,0});
                V3d gravity=qrot(qconj(q),{0,-1,0});
                V3d roll=cross({0,1,0},gravity)*(0.35*l.droop);
                roll.y=localSun.x*(0.35+0.65*l.turgor);
                Q rest{n.restQuat[0],n.restQuat[1],n.restQuat[2],n.restQuat[3]};
                qToNode(qmul(rest,{0.5*turn*roll.x,0.5*turn*roll.y,0.5*turn*roll.z,1}),n.restQuat);
            }
        } else if(n.kind!=NodeKind::Root){
            double side=dot(axis,wind);
            area=(n.radiusBase+n.radiusTip)*n.length*std::sqrt(sat(1-side*side));
        }
        n.effectiveDrag+=area;
        auto& row=work[i];
        row.lever=row.lever+axis*(0.5*n.length*area);
        row.mass+=n.massKg;
        row.weightLever=row.weightLever+axis*(0.5*n.length*n.massKg);
        row.inertia+=n.massKg*n.length*n.length/3;
        if(n.parent>=0){
            auto& parent=p.nodes[n.parent];
            V3d delta{n.worldPos[0]-parent.worldPos[0],n.worldPos[1]-parent.worldPos[1],
                      n.worldPos[2]-parent.worldPos[2]};
            parent.effectiveDrag+=n.effectiveDrag;
            auto& pivot=work[n.parent];
            pivot.lever=pivot.lever+row.lever+delta*n.effectiveDrag;
            pivot.mass+=row.mass;
            pivot.weightLever=pivot.weightLever+row.weightLever+delta*row.mass;
            pivot.inertia+=row.inertia+row.mass*dot(delta,delta)+2*dot(delta,row.weightLever);
        }
    }
    double stress=0;
    int count=0;
    bool failure=false;
    for(size_t i=0;i<p.nodes.size();++i){
        auto& n=p.nodes[i];
        if(n.kind==NodeKind::Leaf || n.kind==NodeKind::Root || n.separated()) continue;
        double elevation=n.worldPos[1]-p.y+0.5*n.length;
        double ws=speed*std::pow(clampd(elevation/10,0.08,1.6),0.14);
        V3d moment=cross(work[i].lever,wind)*(0.5*1.225*1.12*ws*std::abs(ws));
        if(env.playerRadius>0.01 && env.playerPush>0){
            V3d d{n.worldPos[0]-env.playerX,0,n.worldPos[2]-env.playerZ};
            const double r=env.playerRadius+0.4;
            double d2=dot(d,d);
            if(d2>1e-6 && d2<r*r){
                double range=std::sqrt(d2);
                moment=moment+cross(work[i].lever,d)*(55*env.playerPush*(1-range/r)/range);
            }
        }
        Q axis=qFromNode(n.restQuat);
        if(n.parent>=0) axis=qmul(qFromNode(p.nodes[n.parent].worldQuat),axis);
        else axis=qmul(qaxis(0,1,0,p.yaw),axis);
        V3d torque=qrot(qconj(axis),moment);
        double areaMoment=dot(work[i].lever,work[i].lever)/std::max(1e-9,n.effectiveDrag);
        double inertia=std::max(1e-8,work[i].inertia);
        double spring=std::max(1e-6,n.stiffness*(0.25+0.75*n.health)*
                              (0.55+0.45*n.turgor));
        double damping=2*n.damping*std::sqrt(spring*inertia)+1.225*std::abs(ws)*areaMoment;
        // Backward Euler for a damped rotational spring, with an extra
        // substep for longer coalesced intervals.
        int steps=dt>0.05?2:1;
        double ds=dt/steps;
        double inv=1/(inertia+ds*damping+ds*ds*spring);
        const double limit=ruptureMoment(n);
        for(int sub=0;sub<steps;++sub){
            n.bendVX=(inertia*n.bendVX+ds*(torque.x-spring*n.bendX))*inv;
            n.bendVZ=(inertia*n.bendVZ+ds*(torque.z-spring*n.bendZ))*inv;
            const double x=n.bendX+ds*n.bendVX,z=n.bendZ+ds*n.bendVZ;
            n.stress=std::hypot(x,z)*spring/limit;
            if(n.stress>=1 || n.broken){
                // Stop at rupture instead of storing the rest of the
                // timestep as elastic strain in an already severed joint.
                const double scale=1/std::max(1.,n.stress);
                n.bendVX=(x*scale-n.bendX)/ds;
                n.bendVZ=(z*scale-n.bendZ)/ds;
                n.bendX=clampd(x*scale,-1.35,1.35);
                n.bendZ=clampd(z*scale,-1.35,1.35);
                n.broken=failure=true;
                break;
            }
            n.bendX=clampd(x,-1.35,1.35);
            n.bendZ=clampd(z,-1.35,1.35);
        }
        stress+=n.stress;
        ++count;
    }
    p.windStress=count?stress/count:0;
    return failure;
}

void integratePlant(Plant& p,double dt,const FoliageWeather& env,
                    double growthScale,const FoliageLocalEnv* local,
                    std::vector<ShedBranch>* branches=nullptr,uint32_t plant=0){
    if(p.dead || !(dt>0) || !std::isfinite(dt) || p.nodes.empty() ||
       p.leaves.empty() || p.tissues.size()!=p.nodes.size()) return;
    dt=std::min(dt,3600.);
    p.ageS+=dt;
    const Species sp=p.species;
    const double wind=clampd(env.windSpeed,0,1000);
    const LeafClimate air(env);
    const double T=air.temp, rain=sat(env.rainRate*90);
    const double scale=clampd(growthScale,0,5000);
    const double burial=local?local->burialDelta:0;
    const bool sedge=sp==Species::RiverSedge;
    const double flood=sedge && local?clampd(local->floodM,0,1e5):0;
    const double brine=sedge && local?smooth(1.5,12,local->salinityGkg):0;
    // A shallow flood leaves air channels connected to the emerged
    // leaves. Deeper water cuts gas exchange and root conductance.
    double drowned=sedge?smooth(.17,.92,flood/std::max(.08,p.height)):0;
    double wetting=sat((env.seaLevel+0.15-p.y)*1.5);
    if(sedge) wetting=std::max(wetting,smooth(0,.04,flood));
    double soil=local && local->soilMoisture>=0?local->soilMoisture:env.soilMoisture;
    // The current root-zone sample is authoritative. Stored moisture
    // relaxes over minutes but cannot supply water from a dry allocation.
    double target=sat(soil+(1-soil)*sat(rain*0.42+wetting*0.35));
    p.soilMoistureLocal+=(target-p.soilMoistureLocal)*-std::expm1(-dt/240);
    p.burialDepth=burial;
    double burialTol=sedge?.15:sp==Species::DuneGrass?0.38:sp==Species::BeachShrub?0.24:
                     sp==Species::CoconutPalm?0.08:0.05;
    double burialStress=smooth(burialTol*0.45,burialTol*1.7,std::max(0.,burial))
                       +0.7*smooth(0.12,0.55,-burial);
    double saltTol=sedge?.32:sp==Species::DuneGrass?0.90:sp==Species::BeachShrub?0.75:
                   sp==Species::CoconutPalm?0.62:0.55;
    double sprayHeight=clampd(1-(p.y-env.seaLevel-0.25)/6,0.12,1);
    double saltExposure=local?clampd(local->saltMul,0,3):1;
    double saltDep=env.saltSpray*sprayHeight*saltExposure*(0.35+0.65*std::min(wind/12,1.5));
    if(sedge) saltDep+=.18*brine;
    double wash=clampd(env.rainRate*160,0,2.5);
    p.saltLoad=clampd(p.saltLoad+dt*(saltDep*0.00022-wash*0.00030),0,2);
    p.saltBurn=sat(p.saltBurn+dt*(saltDep*(1-saltTol)*0.00075-wash*0.0005));
    double osmotic=sat(1-0.45*p.saltLoad-0.2*std::max(0.,saltExposure-1));
    if(sedge) osmotic*=(1-.88*brine)*(1-.78*drowned);
    const double available=smooth(sedge?.16:.08,sedge?.72:.55,std::min(target,p.soilMoistureLocal));
    const double potential=(0.76+0.24*p.soilMoistureLocal)*osmotic;
    const double rootFlux=dt*0.0014*available*osmotic*(1-smooth(0.12,0.55,-burial));
    // A previous deferred interval can be flushed in this same call. The
    // caller's allocation limits the combined exchange across both intervals.
    const double allocation=local && local->availableWaterKg>=0?local->availableWaterKg:
                            p.waterCapKg+p.exchange.uptakeKg;
    double offer=std::max(0.,allocation-p.exchange.uptakeKg);
    double demandKg=0;
    double stored=0, reserve=0;
    for(size_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        auto& t=p.tissues[i];
        if(n.kind==NodeKind::Leaf && t.waterCapKg>0){
            auto& l=p.leaves[n.leafIndex];
            if(l.abscised || !l.alive) shedLeaf(p,l); // restored harvest
        }
        stored+=t.waterKg;
        reserve+=t.sugarKg;
    }
    // The ecology system can withdraw soluble carbon between plant ticks.
    // Redistribute that withdrawal over the existing positive compartments.
    double carbonScale=reserve>0?p.sugarKg/reserve:0;
    double waterScale=stored>0?p.waterKg/stored:0;

    double opt=sp==Species::CoconutPalm?27:sp==Species::CoastalPine?20:23;
    double tMin=sp==Species::CoconutPalm?12:sp==Species::CoastalPine?-8:-3;
    double tMax=sp==Species::CoconutPalm?38:sp==Species::CoastalPine?40:42;
    double cold=smooth(tMin,tMin+7,T), heat=1-smooth(tMax-5,tMax+5,T);
    p.temperatureStress=1-cold*heat;
    // Match the renderer's convention. A sun below the horizon contributes
    // no photosynthetic energy, regardless of sky exposure controls.
    double el=clampd(env.sunElevationRad,-PI/2,PI/2), az=env.sunAzimuthRad;
    V3d sunDir{std::sin(az)*std::cos(el),std::sin(el),-std::cos(az)*std::cos(el)};
    double sunPower=clampd(env.sunIntensity,0,2)*std::sqrt(std::max(0.,sunDir.y))*
                    (1-0.58*sat(env.cloudCover));
    double diffuse=0.19+0.45*sat(env.cloudCover);
    // Temporary rows are reset for every plant. There is no hidden state
    // and no allocation after the largest crown on this worker.
    thread_local std::vector<BranchWork> work;
    work.assign(p.nodes.size(),{});
    Canopy canopy;
    if(sunPower>0) canopy.build(p,work);
    const double fixedBefore=p.exchange.fixedCarbonKg;
    const double respBefore=p.exchange.respiredCarbonKg;
    const double transpBefore=p.exchange.transpiredKg;
    const double uptakeBefore=p.exchange.uptakeKg;
    for(size_t i=0;i<p.nodes.size();++i){
        auto& t=p.tissues[i];
        if(t.waterCapKg<=0) continue;
        const auto& n=p.nodes[i];
        auto& a=work[i];
        t.waterKg=stored>0?std::min(t.waterCapKg,t.waterKg*waterScale):
                  t.waterCapKg*sat(p.waterKg/p.waterCapKg);
        t.sugarKg=reserve>0?std::max(0.,t.sugarKg*carbonScale):t.biomassKg*p.sugarKg/p.biomassKg;
        a.sap.diagonal=t.waterCapKg;
        a.sap.source=t.waterKg;
        a.sugar.diagonal=t.biomassKg;
        a.sugar.source=t.sugarKg;
        a.respiration=dt*t.biomassKg*air.darkResp*(n.kind==NodeKind::Root?9e-9:6e-10);
        if(n.kind==NodeKind::Root){
            double deficit=std::max(0.,potential-t.waterKg/t.waterCapKg);
            // Absorbing hairs contribute their live surface fraction. A bare
            // root retains only the smaller epidermal uptake pathway.
            double hair=0, total=0;
            for(uint32_t j=0;j<n.cellCount;++j){
                const auto& c=p.cells[n.firstCell+j];
                if(c.type!=CellType::RootHair) continue;
                total+=c.volume;
                if(c.alive) hair+=c.volume*sat(c.health);
            }
            double fraction=0.05+0.95*hair/std::max(total,1e-18);
            double uptake=deficit*std::min(t.waterCapKg,rootFlux*t.rootArea*n.health*fraction);
            demandKg+=uptake;
            a.sap.link=uptake;
        } else if(n.kind==NodeKind::Leaf){
            Leaf& l=p.leaves[n.leafIndex];
            V3d normal=qrot({n.worldQuat[0],n.worldQuat[1],n.worldQuat[2],n.worldQuat[3]},{0,0,1});
            double ndl=std::abs(dot(normal,sunDir));
            l.light=sunPower*(diffuse+(1-diffuse)*ndl)*canopy.light(a.layer);
            if(flood>0){
                double immersion=sat((p.y+flood-n.worldPos[1])/std::max(.01,l.length));
                l.light*=1-.96*immersion;
            }
            const auto& s=p.stand;
            if(s.transmission!=1 || s.gradientX || s.gradientZ){
                // Project the half-length point on the local +Y axis.
                // The same loss affects assimilation, heating and stomata.
                const auto* q=n.worldQuat;
                double dx=n.worldPos[0]-p.x+l.length*(q[0]*q[1]-q[3]*q[2]);
                double dz=n.worldPos[2]-p.z+l.length*(q[1]*q[2]+q[3]*q[0]);
                l.light*=sat(s.transmission+s.gradientX*dx+s.gradientZ*dz);
            }
            demand(p,l,a,air,dt,wind,rain,opt);
        }
    }
    if(demandKg>0){
        double fraction=std::min(1.,offer/demandKg);
        for(size_t i=0;i<p.nodes.size();++i) if(p.nodes[i].kind==NodeKind::Root){
            auto& a=work[i];
            double uptake=std::min(offer,a.sap.link*fraction);
            a.sap.source+=uptake;
            p.exchange.uptakeKg=std::min(allocation,p.exchange.uptakeKg+uptake);
            offer=allocation-p.exchange.uptakeKg;
        }
    }
    const double potentialCarbon=p.exchange.fixedCarbonKg-fixedBefore;
    juvenile::storageLimit(p,work,potentialCarbon);
    transport(p,dt,work);
    double health=0, pressure=0, liveArea=0;
    // Stomatal closure follows both the leaf pressure and a delayed drought
    // signal from the root zone. Stored sap remains available after drying.
    double rootSignal=(0.17+0.83*smooth(0.09,0.42,p.soilMoistureLocal))*osmotic;
    if(sedge) rootSignal*=.18+.82*smooth(.18,.68,p.soilMoistureLocal);
    double relax=-std::expm1(-dt/90);
    double wetRelax=-std::expm1(-dt/20);
    double dryRate=(0.00025+0.00040*(1-air.humidity)+0.00010*wind)*(0.5+0.5*sunPower);
    for(size_t i=0;i<p.nodes.size();++i){
        auto& t=p.tissues[i];
        if(t.waterCapKg<=0) continue;
        auto& n=p.nodes[i];
        auto& a=work[i];
        double targetT=smooth(0.2,0.76,a.sap.source*t.head)*rootSignal;
        n.turgor=sat(n.turgor+(targetT-n.turgor)*relax);
        if(n.kind!=NodeKind::Leaf) continue;
        Leaf& l=p.leaves[n.leafIndex];
        double vapor=a.transpiration*a.sap.source;
        p.exchange.transpiredKg+=vapor;
        l.temperatureC=T+(a.thermalJ-vapor*latentHeat)/a.heatCapacity;
        l.saltLoad=clampd(l.saltLoad+dt*(saltDep*0.00018-wash*0.00028),0,2);
        l.saltBurn=sat(p.saltBurn*(0.75+0.5*l.saltLoad));
        double stress=0.55*(1-n.turgor)+l.saltBurn*0.25+burialStress*0.55;
        stress+=p.temperatureStress*(sp==Species::CoconutPalm?0.65:0.40);
        if(l.light<0.055 && sunPower>0.15) stress+=0.22;
        const double starved=sat(a.respiration/std::max(1e-16,l.area*dt*1.25e-8*air.darkResp));
        double sen=0.000018*stress+0.00004*starved+(sunPower<=0.01?0.00000022:0);
        if(l.light>0.09 && stress<0.22) sen-=0.000008;
        l.senescence=sat(l.senescence+sen*dt);
        double injury=0.000035*p.temperatureStress;
        if(sedge) injury+=.000022*drowned+.000014*brine;
        if(l.temperatureC<0 && sp==Species::CoconutPalm) injury+=0.0002;
        injury+=0.00004*smooth(tMax,tMax+8,l.temperatureC);
        if(l.light>0.9 && n.turgor<0.45) injury+=0.00012;
        if(n.turgor<0.15) injury+=0.00002;
        l.damage=sat(l.damage+injury*dt);
        l.health=sat(1-0.62*l.senescence-0.38*l.saltBurn-0.50*l.damage);
        if(l.health<0.08){
            shedLeaf(p,l);
            continue;
        }
        l.turgor=n.turgor*(0.85+0.15*l.health);
        l.wetness=sat(l.wetness+(rain-l.wetness)*wetRelax-dryRate*std::min(dt,20.));
        if(flood>0) l.wetness=std::max(l.wetness,sat((p.y+flood-n.worldPos[1])/l.length));
        l.carbon=t.sugarKg;
        leafColors(l,env,dt);
        health+=l.health*l.area;
        pressure+=l.turgor*l.area;
        liveArea+=l.area;
    }
    p.leafArea=liveArea;
    p.health=liveArea>0?health/liveArea:0;
    p.turgor=liveArea>0?pressure/liveArea:0;
    p.waterStress=1-p.turgor;
    const double fixed=p.exchange.fixedCarbonKg-fixedBefore;
    const double resp=p.exchange.respiredCarbonKg-respBefore;
    // A young shoot has little assimilating area. Its seed reserves
    // sustain the first blades until the photosynthetic balance turns positive.
    double seed=p.leaves.size()<4 && sunPower>0?dt*p.sugarKg/86400:0;
    // Development can still spend stored carbon at reserve saturation.
    double gain=(std::max(0.,potentialCarbon-resp)+seed)*scale*p.turgor*cold*heat;
    grow(p,gain,T);
    p.waterUptakeKg+=p.exchange.uptakeKg-uptakeBefore;
    p.transpiredKg+=p.exchange.transpiredKg-transpBefore;
    p.carbonFixedKg+=fixed;
    p.respiredKg+=p.exchange.respiredCarbonKg-respBefore;
    p.exchange.latentJ=p.exchange.transpiredKg*latentHeat;
    p.dead=liveArea<=0 || (p.turgor<0.03 && p.waterKg<=0.03*p.waterCapKg) ||
           p.stand.suppression>=1;
    if(p.dead){
        double water=p.waterKg,carbon=structuralC*p.biomassKg+p.sugarKg;
        for(auto& l:p.leaves) if(l.alive && !l.abscised) shedLeaf(p,l);
        if(p.stand.suppression>=1){
            p.stand.litterWaterKg+=std::max(0.,water-p.waterKg);
            p.stand.litterCarbonKg+=std::max(0.,carbon-(structuralC*p.biomassKg+p.sugarKg));
        }
        for(size_t i=0;i<p.tissues.size();++i) syncCells(p,i,dt);
        for(auto& c:p.cells) c.alive=0;
        return;
    }
    work.resize(p.nodes.size());
    bool failed=windForces(p,dt,env,work,sunPower,sunDir);
    for(size_t i=0;i<p.nodes.size();++i) syncCells(p,i,dt);
    computeTransforms(p);
    // Parent-first traversal selects disjoint subtrees deterministically.
    if(failed) for(uint32_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        if(n.broken && !n.separated() && (n.kind==NodeKind::Stem || n.kind==NodeKind::Branch))
            release(p,i,branches,plant);
    }
}

} // namespace

void stepPlant(Plant& p,double dt,const FoliageWeather& env,double growthScale,const FoliageLocalEnv* local){
    p.exchange={};
    integratePlant(p,dt,env,growthScale,local);
}

bool FoliageSystem::strikeBranch(uint32_t plant,uint32_t node,rd::Vec3 point,
                                 rd::Vec3 impulseNs,double durationS){
    if(plant>=plants.size() || !(durationS>=1e-6 && durationS<=60) ||
       !(rd::lengthSq(impulseNs)>0 && rd::lengthSq(impulseNs)<=1e12)) return false;
    auto& p=plants[plant];
    if(p.animal || p.looseOrgan || p.construction || p.dead || p.fallAngle>0 ||
       node>=p.nodes.size() || p.nodes.size()!=p.tissues.size() ||
       p.tissues[node].waterCapKg<=0) return false;
    const auto& target=p.nodes[node];
    double reach=target.length+std::max(target.radiusBase,target.radiusTip);
    if(target.kind==NodeKind::Leaf) reach+=p.leaves[target.leafIndex].width;
    if(!(rd::length(point-position(target.worldPos))<=reach+0.05)) return false;

    // Follow the load path to the collar. Circular sections have Z/A = r/4
    // and a polar section modulus of 2Z. Combine bending and axial stress
    // with torsional and transverse shear, using the mean force over contact.
    int critical=-1;
    double highest=0;
    rd::Vec3 angular;
    for(int i=int(node);i>=0;i=p.nodes[i].parent){
        const auto& n=p.nodes[i];
        if(n.kind==NodeKind::Leaf) continue;
        if(n.kind==NodeKind::Root || n.separated()) return false;
        auto q=orientation(n.worldQuat);
        auto arm=point-position(n.worldPos);
        auto J=q.invRotate(rd::cross(arm,impulseNs));
        auto M=J/durationS,F=q.invRotate(impulseNs)/durationS;
        double r=std::sqrt(n.radiusBase*n.radiusTip);
        double normal=std::hypot(M.x,M.z)+std::abs(F.y)*r/4;
        double shear2=0.75*M.y*M.y+(F.x*F.x+F.z*F.z)*(r*r/3);
        double ratio=std::sqrt(normal*normal+shear2)/ruptureMoment(n);
        if(ratio>highest){ critical=i; highest=ratio; angular=J; }
    }
    if(critical<0 || !std::isfinite(highest)) return false;
    auto& joint=p.nodes[critical];
    joint.stress=highest;
    p.windStress=std::max(p.windStress,highest);
    if(highest<1){
        // A subcritical impulse excites the loaded mode. Include downstream
        // mass in its moment of inertia, not just the impacted segment.
        std::vector<bool> carried(p.nodes.size());
        double inertia=0;
        for(size_t i=critical;i<p.nodes.size();++i){
            const auto& n=p.nodes[i];
            if(n.massKg<=0 || (int(i)!=critical && (n.parent<0 || !carried[n.parent]))) continue;
            carried[i]=true;
            auto center=position(n.worldPos)-position(joint.worldPos)+
                        orientation(n.worldQuat).rotate({0,0.5*n.length,0});
            inertia+=n.massKg*(rd::lengthSq(center)+n.length*n.length/12);
        }
        joint.bendVX+=angular.x/std::max(inertia,1e-8);
        joint.bendVZ+=angular.z/std::max(inertia,1e-8);
        return false;
    }
    // Account for soluble reserves withdrawn by ecology since the last
    // physiology step before assigning the branch's share to the body.
    double reserve=0;
    for(const auto& t:p.tissues) reserve+=t.sugarKg;
    if(reserve>0 && reserve!=p.sugarKg){
        for(size_t i=0;i<p.tissues.size();++i){
            auto& t=p.tissues[i];
            t.sugarKg*=p.sugarKg/reserve;
            if(p.nodes[i].kind==NodeKind::Leaf) p.leaves[p.nodes[i].leafIndex].carbon=t.sugarKg;
            syncCells(p,i,0);
        }
    }
    if(!release(p,critical,&branches,plant,point,impulseNs)) return false;
    updateSnapshot();
    return true;
}

void FoliageSystem::stepDetached(double dt, const FoliageWeather& env, std::span<RoundBody> debris){
    std::vector<RoundBody*> objects;
    objects.reserve(detached.size()+debris.size()+branches.size());
    for (auto& p : detached) objects.push_back(&p);
    for (auto& p : debris) objects.push_back(&p);
    std::vector<BodyGeometry> geometry;
    if(!branches.empty()){
        geometry.resize(objects.size()+branches.size());
        for(auto& b:branches){
            geometry[objects.size()]={b.supports,&b.inertia};
            objects.push_back(&b);
        }
    }
    rd::Vec3 wind{std::sin(env.windDirRad),0,std::cos(env.windDirRad)};
    motion.advance(dt,objects,env,wind*env.windSpeed,geometry);
    if(detached.empty() || !(dt>0)) return;
    const double temp = std::clamp(env.airTempC,-10.0,50.0);
    const double decay = std::exp2((temp-20)/10)*dt/(36*3600);
    // A 40 micrometre film covers the skin. This is an external coverage
    // fraction, separate from the edible water and salt in the cells.
    double rain=std::max(env.rainRate,0.)/0.040;
    double dry=(1-sat(env.humidity))*0.009*(1+0.2*std::max(env.windSpeed,0.))*std::exp2((temp-20)/20);
    for (auto& part : detached) {
        if(part.servingKg()>0)
            part.spoilage=std::min(1.0,part.spoilage+decay*(1+sat(env.humidity)+part.inWater));
        double wet=part.stowed?0:part.inWater?7.:rain;
        double rate=wet+dry*(part.stowed?0.18:part.inWater?0:1);
        if(rate>0) part.film=sat(part.film+(wet/rate-part.film)*(-std::expm1(-rate*dt)));
    }
}

static int detachOrgan(Plant& p, std::vector<DetachedPart>& detached, size_t bestPlant, size_t bestLeaf,
                       double x, double z, double vx, double vz, bool picked){
    Leaf& lf = p.leaves[(size_t)bestLeaf];
    SkeletonNode& nd = p.nodes[(size_t)lf.node];
    DetachedPart part;
    part.plant = (uint32_t)bestPlant; part.node = (uint32_t)lf.node; part.leaf = (uint32_t)bestLeaf;
    part.shape = (uint8_t)lf.shape;
    part.surfaceSeed=(p.seed^(part.leaf*0x9e3779b9u))|1u;
    part.film=sat(lf.wetness);
    part.length = lf.length;
    part.width = lf.width;
    double L = lf.length, W = lf.width;
    part.massKg=nd.massKg;
    double cyLocal = 0.0, r = 0.09;
    if(lf.shape == LeafShape::CoconutCluster){
        cyLocal = -L * 0.56; r = std::max(0.16, W * 0.50);
        part.dragArea = 0.09;
    } else if(lf.shape == LeafShape::FlowerCluster){
        cyLocal = L * 0.68; r = std::max(0.07, W * 0.55);
        part.dragArea = 0.008;
    } else if(lf.shape == LeafShape::SedgeSpike){
        cyLocal = L * .68; r = std::max(.065,W*1.5);
        part.dragArea=lf.area;
    } else if(lf.shape == LeafShape::SeedHead){
        cyLocal = L * 0.68; r = std::max(0.08, W * 1.6);
        part.dragArea = 0.014;
    } else { // PineCone
        cyLocal = L * 0.35; r = std::max(0.07, W * 0.55);
        part.dragArea = 0.012;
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
    auto hf = [&](){ hsh ^= hsh >> 15; hsh *= 2246822519u; hsh ^= hsh >> 13; return ((double)(hsh & 0xFFFFu) / 32768.0 - 1.0); };
    part.angVel[0] = hf() * 2.4; part.angVel[1] = hf() * 1.6; part.angVel[2] = hf() * 2.4;
    part.groundY = p.y;
    // The body inherits the tissue's current dry mass plus retained water.
    // A fraction of that total is edible storage tissue.
    part.originalMassKg = part.massKg;
    double volume = 0.0;
    size_t samples = lf.firstCell < p.cells.size() ? std::min<size_t>(lf.cellCount,p.cells.size()-lf.firstCell) : 0;
    for(size_t i = 0; i < samples; ++i) volume += p.cells[lf.firstCell+i].volume;
    for(size_t i = 0; i < samples && volume > 0; ++i){
        const PlantCell& cell = p.cells[lf.firstCell+i];
        if(cell.type != CellType::Fruit || !cell.alive) continue;
        double pulp = part.massKg * (cell.volume / volume) * sat(1-cell.wall) * sat(cell.health);
        double water = std::min(pulp,cell.waterCapKg*sat(cell.water)*sat(cell.health));
        double starch = (pulp-water) * sat(0.75 + cell.carbon / std::max(pulp, 1e-9));
        part.waterKg += water;
        part.dryFoodKg += starch;
    }
    part.saltKg = 0.035 * sat(lf.saltLoad) * part.waterKg;
    shedLeaf(p,lf);
    if(!picked) part.vel[0] = part.vel[1] = part.vel[2] = 0.0;
    detached.push_back(part);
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
    plants[bestPlant].exchange={};
    int shape = detachOrgan(plants[bestPlant],detached,bestPlant,bestLeaf,x,z,vx,vz,true);
    updateSnapshot();
    return shape;
}

void FoliageSystem::clear(){
    work.clear(); plantTick=0; advancedPlants=deferredPlants=0;
    plants.clear(); crabs.clear(); shorebirds.clear(); detached.clear(); branches.clear(); motion = {}; snapshot = FoliageSnapshot{};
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
                              const std::vector<FoliageLocalEnv>* locals, const detail::View* view,
                              RangeWorkers* workers){
    for(auto& p:plants) p.exchange={};
    if(!(dt>0) || !std::isfinite(dt)) return;
    ++plantTick;
    advancedPlants=deferredPlants=0;
    work.resize(plants.size());
    // Each root already has a water quota. Branch failure and abscission
    // produce local events, published in plant order after all jobs finish.
    struct Events {
        std::vector<DetachedPart> organs;
        std::vector<ShedBranch> wood;
        unsigned advanced=0, deferred=0;
        bool changed=false;
    };
    auto integrate=[&](size_t pi,Events& output){
        Plant& p = plants[pi];
        if(p.dead || p.animal || p.construction || p.looseOrgan || p.fallAngle>0) return;
        uint32_t beforeNodes = (uint32_t)p.nodes.size();
        uint32_t beforeLeaves = (uint32_t)p.leaves.size();
        uint32_t beforeGrowth = p.growthEvents;
        const FoliageLocalEnv* le = (locals && pi < locals->size()) ? &(*locals)[pi] : nullptr;
        auto& w=work[pi];
        if(w.seed!=p.seed){ w={}; w.seed=p.seed; }
        int stride=1;
        if(view && view->enabled && dt<=0.051 && growthScale<=8){
            const double reach=std::max(1.0,p.height);
            const double dx=p.x-env.playerX, dz=p.z-env.playerZ;
            const double range=env.playerRadius+reach+0.5;
            const bool reacting=(env.playerPush>0 && dx*dx+dz*dz<range*range) ||
                env.windSpeed>=7 || p.windStress>0.5 ||
                std::abs(p.y-env.seaLevel)<0.4 || p.turgor<0.25 || p.stand.suppression>=1;
            const auto sample=view->sample({float(p.x),float(p.y+0.5*reach),float(p.z)},
                                            float(reach),reacting);
            float sweep=float(dt*(0.01+env.windSpeed*(0.015+0.025*reach)));
            stride=sample.stride(sweep,w.clock.stride);
        }
        FoliageLocalEnv local=le ? *le : FoliageLocalEnv{};
        if(p.species!=Species::RiverSedge) local.floodM=local.salinityGkg=0;
        if(w.clock.pending>0 && (stride<w.clock.stride || w.growth!=growthScale ||
            (w.ground.soilMoisture<0)!=(local.soilMoisture<0) ||
            std::abs(w.mean.windDirRad-env.windDirRad)>0.25 ||
            std::abs(w.ground.soilMoisture-local.soilMoisture)>0.08 ||
            std::abs(w.ground.burialDelta-local.burialDelta)>0.01 ||
            std::abs(w.ground.floodM-local.floodM)>.02 ||
            std::abs(w.ground.salinityGkg-local.salinityGkg)>1 ||
            std::abs(w.mean.sunIntensity-env.sunIntensity)>0.1 ||
            std::abs(w.mean.sunElevationRad-env.sunElevationRad)>0.04 ||
            std::abs(w.mean.airTempC-env.airTempC)>2 ||
            std::abs(w.mean.rainRate-env.rainRate)>0.001)){
            // Keep the old forcing on its own side of a discontinuity.
            w.ground.availableWaterKg=local.availableWaterKg;
            integratePlant(p,w.clock.pending,w.mean,w.growth,&w.ground,&output.wood,uint32_t(pi));
            w.clock={};
            stride=1;
        }
        const double pending=w.clock.pending;
        const double elapsed=w.clock.advance(dt,stride,plantTick,p.seed);
        if(!pending && elapsed){
            integratePlant(p,elapsed,env,growthScale,le,&output.wood,uint32_t(pi));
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
                double azimuth=std::remainder(env.sunAzimuthRad-w.mean.sunAzimuthRad,2*PI);
                mix(w.mean.sunAzimuthRad,w.mean.sunAzimuthRad+azimuth);
                mix(w.mean.saltSpray,env.saltSpray);
                mix(w.mean.soilMoisture,env.soilMoisture);
                mix(w.mean.seaLevel,env.seaLevel);
                mix(w.mean.time,env.time);
                mix(w.ground.soilMoisture,local.soilMoisture);
                mix(w.ground.saltMul,local.saltMul);
                mix(w.ground.floodM,local.floodM);
                mix(w.ground.salinityGkg,local.salinityGkg);
                mix(w.ground.wetness,local.wetness);
                mix(w.ground.burialDelta,local.burialDelta);
            }
            w.ground.availableWaterKg=local.availableWaterKg;
            if(!elapsed){ ++output.deferred; return; }
            integratePlant(p,elapsed,w.mean,growthScale,&w.ground,&output.wood,uint32_t(pi));
        }
        ++output.advanced;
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
                if(pressure*lf.area > strength) detachOrgan(p,output.organs,pi,li,0,0,0,0,false);
            }
        }
        output.changed |= p.nodes.size()!=beforeNodes || p.leaves.size()!=beforeLeaves ||
                          p.growthEvents!=beforeGrowth;
    };
    bool structureChanged=false;
    auto publish=[&](Events& events){
        advancedPlants+=events.advanced;
        deferredPlants+=events.deferred;
        structureChanged |= events.changed;
        for(auto& part:events.organs) detached.push_back(std::move(part));
        for(auto& branch:events.wood) branches.push_back(std::move(branch));
    };
    if(workers && workers->size()>1 && plants.size()>=16){
        constexpr size_t chunk=4;
        std::vector<Events> batches((plants.size()+chunk-1)/chunk);
        workers->chunks(int(batches.size()),[&](size_t k){
            size_t end=std::min(plants.size(),(k+1)*chunk);
            for(size_t i=k*chunk;i<end;++i) integrate(i,batches[k]);
        });
        for(auto& events:batches) publish(events);
    }else{
        Events events;
        for(size_t i=0;i<plants.size();++i) integrate(i,events);
        publish(events);
    }
    if(!crabs.empty() || !shorebirds.empty()) stepWildlife(dt,env);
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
                         (herbaceous(p.species) ? 3.0 : 4.0)));
        if (p.construction) gp.b[0] = -p.ember;
        if (p.animal) {
            gp.a[3]=float(snapshot.plantNodeBase[pi]);
            gp.b[3]=p.isShorebird()?-2.f:-1.f;
        }
        snapshot.plants.push_back(gp);
        for(uint32_t ni = 0; ni < (uint32_t)p.nodes.size(); ++ni){
            const auto& n = p.nodes[ni];
            FoliageGpuNode gn{};
            gn.pos[0] = (float)n.worldPos[0]; gn.pos[1] = (float)n.worldPos[1]; gn.pos[2] = (float)n.worldPos[2];
            gn.scale = (p.animal && p.dead) || n.separated() ? 0.0f : 1.0f;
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
    ++snapshot.revision;
    updateDetachedTransforms();
}

// One indexed pass over loose parts instead of a search per plant node. The
// renderer can refresh a carried item between the slower plant simulation ticks.
void FoliageSystem::updateDetachedTransforms(std::vector<uint32_t>* moved){
    for(const auto& branch:branches){
        if(branch.plant>=snapshot.plantNodeBase.size()) continue;
        const auto q=orientation(branch.quat);
        for(const auto& piece:branch.pieces){
            size_t index=snapshot.plantNodeBase[branch.plant]+size_t(piece.node);
            if(index>=snapshot.nodes.size() || snapshot.nodePlant[index]!=branch.plant) continue;
            if(moved) moved->push_back(uint32_t(index));
            auto& node=snapshot.nodes[index];
            auto pos=position(branch.pos)+q.rotate(piece.offset);
            auto rotation=q*piece.rotation;
            node.scale=-1;
            node.pos[0]=float(pos.x); node.pos[1]=float(pos.y); node.pos[2]=float(pos.z);
            node.quat[0]=float(rotation.x); node.quat[1]=float(rotation.y);
            node.quat[2]=float(rotation.z); node.quat[3]=float(rotation.w);
            if(node.sizeM[1]==0) node.sizeM[0]=float(branch.root+1);
        }
    }
    for(const auto& part : detached){
        if(part.plant >= snapshot.plantNodeBase.size()) continue;
        size_t index = snapshot.plantNodeBase[part.plant] + size_t(part.node);
        if(index >= snapshot.nodes.size() || snapshot.nodePlant[index] != part.plant) continue;
        if(moved) moved->push_back(uint32_t(index));
        FoliageGpuNode& node = snapshot.nodes[index];
        // Pack from the detached state each frame. These channels must
        // not follow changes in the old leaf after abscission.
        const auto unorm=[](double x){return uint32_t(sat(x)*255+0.5);};
        double salt=part.waterKg>0?part.saltKg/(0.035*part.waterKg):0;
        node.optics[0]=(node.optics[0]&255u) | (unorm(part.spoilage)<<8) |
                       (unorm(part.film)<<16) | (unorm(salt)<<24);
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
