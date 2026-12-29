#include "render/renderer.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

namespace tl {

void Renderer::rebuildFoliageMesh(){
    if(!gpu || !world) return;
    auto& g = *gpu;
    if(foliageVB.handle){ g.destroyBuffer(foliageVB); foliageVB = Buf{}; }
    if(foliageIB.handle){ g.destroyBuffer(foliageIB); foliageIB = Buf{}; }
    foliageIndexCount = 0; foliageVertexCount = 0;
    if(foliage.plants.empty()){ foliageMeshVersion = foliage.structureVersion; return; }
    std::vector<float> v; std::vector<uint32_t> idx;
    v.reserve(1 << 18);
    // Group whole plants once by root position, avoiding a map lookup per triangle.
    struct RangeBuild {
        std::vector<uint32_t> tris, coarse, plantIds;
        std::vector<float> tubes[2];
        float minx = 1e9f, maxx = -1e9f, minz = 1e9f, maxz = -1e9f;
    };
    std::map<std::pair<int,int>, RangeBuild> buckets;
    uint32_t nodeBase = 0;
    const double PI2 = 6.283185307179586;
    auto addVert = [&](double px, double py, double pz, double nx, double ny, double nz, float u, float vv,
                       int node, int plant, float tissue, float ao) -> uint32_t {
        uint32_t id = (uint32_t)(v.size() / 12);
        v.push_back((float)px); v.push_back((float)py); v.push_back((float)pz);
        v.push_back((float)nx); v.push_back((float)ny); v.push_back((float)nz);
        v.push_back(u); v.push_back(vv);
        v.push_back((float)node); v.push_back((float)plant); v.push_back(tissue); v.push_back(ao);
        return id;
    };
    auto addQuadIdx = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d){
        idx.push_back(a); idx.push_back(b); idx.push_back(c);
        idx.push_back(b); idx.push_back(d); idx.push_back(c);
    };
    for(size_t pi = 0; pi < foliage.plants.size(); ++pi){
        const auto& p = foliage.plants[pi];
        const float px = (float)p.x, pz = (float)p.z;
        auto& cell = buckets[{(int)std::floor(px / 24.0f), (int)std::floor(pz / 24.0f)}];
        cell.plantIds.push_back(uint32_t(pi));
        cell.minx = std::min(cell.minx, px); cell.maxx = std::max(cell.maxx, px);
        cell.minz = std::min(cell.minz, pz); cell.maxz = std::max(cell.maxz, pz);
        idx.clear();
        size_t copied = 0;
        auto copySolidParts = [&]{
            cell.coarse.insert(cell.coarse.end(), idx.begin() + copied, idx.end());
            copied = idx.size();
        };
        for(size_t ni = 0; ni < p.nodes.size(); ++ni){
            const auto& n = p.nodes[ni];
            uint32_t gn = nodeBase + (uint32_t)ni;
            if(n.kind == phys::fol::NodeKind::Root) continue;
            if(n.kind == phys::fol::NodeKind::Stem || n.kind == phys::fol::NodeKind::Branch){
                auto& stream = cell.tubes[n.kind == phys::fol::NodeKind::Stem ? 0 : 1];
                stream.insert(stream.end(), {float(n.radiusBase), float(n.radiusTip), float(n.length),
                                             float(gn), float(pi)});
            } else if(n.kind == phys::fol::NodeKind::Leaf && n.leafIndex < p.leaves.size()){
                const auto& lf = p.leaves[(size_t)n.leafIndex];
                double L = lf.length, W = lf.width;
                auto addRibbon = [&](const std::vector<double>& lx, const std::vector<double>& ly, const std::vector<double>& lz,
                                     const std::vector<double>& rx, const std::vector<double>& ry, const std::vector<double>& rz,
                                     double nx, double ny, double nz, float tissue, float ao0, float ao1){
                    int ns = (int)lx.size();
                    if(ns < 2) return;
                    uint32_t base = (uint32_t)(v.size() / 12);
                    auto left = [&](int k){ return V3{(float)lx[k], (float)ly[k], (float)lz[k]}; };
                    auto right = [&](int k){ return V3{(float)rx[k], (float)ry[k], (float)rz[k]}; };
                    for(int ss = 0; ss < ns; ++ss){
                        float t = (float)ss / (float)(ns - 1);
                        float ao = ao0 + (ao1 - ao0) * t;
                        // Follow the curved midrib and give the edges a shallow rolled profile.
                        int a = std::max(0, ss - 1), b = std::min(ns - 1, ss + 1);
                        V3 along = left(b) + right(b) - left(a) - right(a);
                        V3 across = right(ss) - left(ss);
                        if(dot(across, across) < 1e-12f) across = right(a) - left(a);
                        V3 normal = cross(across, along);
                        normal = dot(normal, normal) > 1e-18f ? normalize(normal) : V3{(float)nx, (float)ny, (float)nz};
                        V3 roll = normalize(across) * (tissue == 2.0f ? 0.38f : 0.15f);
                        V3 ln = normalize(normal + roll), rn = normalize(normal - roll);
                        addVert(lx[ss], ly[ss], lz[ss], ln.x, ln.y, ln.z, 0.0f, t, (int)gn, (int)pi, tissue, ao);
                        addVert(rx[ss], ry[ss], rz[ss], rn.x, rn.y, rn.z, 1.0f, t, (int)gn, (int)pi, tissue, ao);
                    }
                    // The coarse index stream shares the original vertices, including roots,
                    // tips and their exact simulation node IDs. Keep solid geometry intact.
                    copySolidParts();
                    for(int ss = 0; ss < ns - 1; ss += 2){
                        uint32_t a = base + ss*2, b = base + std::min(ss + 2, ns - 1)*2;
                        cell.coarse.insert(cell.coarse.end(), {a, a+1, b, a+1, b+1, b});
                    }
                    for(int ss = 0; ss < ns - 1; ++ss)
                        addQuadIdx(base + ss*2, base + ss*2 + 1, base + ss*2 + 2, base + ss*2 + 3);
                    copied = idx.size();
                };
                if(lf.shape == phys::fol::LeafShape::GrassBlade){
                    // Bend along a circular arc to preserve blade length, with a stable
                    // twist about the local tangent. The node still drives sway and growth.
                    int ns = 5;
                    double turn = 0.38 + 0.87 * std::fmod((gn + 1) * 0.618033989, 1.0);
                    double twist = 2.0 * std::fmod((gn + 1) * 0.754877666, 1.0) - 1.0;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * W * (0.84 + 0.16 * std::sin(PI * t)) * std::pow(1.0 - t, 0.52);
                        double sn = std::sin(t * turn), cs = std::cos(t * turn);
                        double yy = L * sn / turn, zz = L * (cs - 1.0) / turn;
                        double theta = twist * (0.22 + 1.27 * t);
                        double wx = w * std::cos(theta), wz = w * std::sin(theta);
                        lx[k] = -wx; ly[k] = yy - wz * sn; lz[k] = zz - wz * cs;
                        rx[k] =  wx; ry[k] = yy + wz * sn; rz[k] = zz + wz * cs;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 2.0f, 0.55f, 1.0f);
                } else if(lf.shape == phys::fol::LeafShape::BroadLeaf){
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double prof = std::pow(std::sin(PI * std::max(0.02, std::min(0.98, t))), 0.72);
                        double w = 0.5 * W * prof;
                        double yy = t * L;
                        double zz = -0.10 * L * t * t + 0.025 * L * std::sin(PI * t);
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 1.0f, 0.62f, 1.0f);
                } else if(lf.shape == phys::fol::LeafShape::PalmFrond){
                    int ns = 7;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.030, L * 0.024) * (1.0 - 0.68 * t);
                        double yy = t * L;
                        double zz = -0.16 * L * t * t;
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 3.0f, 0.55f, 1.0f);
                    int nl = 18;
                    for(int k = 0; k < nl; ++k){
                        double t = 0.07 + 0.90 * ((double)k / (double)(nl - 1));
                        double prof = std::pow(std::sin(PI * std::max(0.05, std::min(0.95, t))), 0.52);
                        double ll = W * (0.55 + 0.12 * (k * 0.37 - std::floor(k * 0.37))) * prof;
                        double by = t * L;
                        double bz = -0.16 * L * t * t;
                        for(int side = -1; side <= 1; side += 2){
                            double dx = side * 0.95, dy = 0.38, dz = -0.22 - 0.42 * t;
                            double dl = std::sqrt(dx*dx + dy*dy + dz*dz);
                            dx /= dl; dy /= dl; dz /= dl;
                            double px = -dy, py = dx, pz = 0.0;
                            double pl = std::sqrt(px*px + py*py);
                            if(pl > 1e-5){ px /= pl; py /= pl; }
                            double bw = std::max(0.022, ll * 0.095);
                            std::vector<double> bx0, by0, bz0, bx1, by1, bz1;
                            const double ts[3] = {0.0, 0.45, 1.0};
                            const double ws[3] = {0.85, 0.75, 0.03};
                            for(int q = 0; q < 3; ++q){
                                double u = ts[q];
                                double cx = dx * ll * u;
                                double cy = by + dy * ll * u;
                                double cz = bz + dz * ll * u - 0.16 * ll * u * u;
                                double ww = bw * ws[q];
                                bx0.push_back(cx - px * ww); by0.push_back(cy - py * ww); bz0.push_back(cz);
                                bx1.push_back(cx + px * ww); by1.push_back(cy + py * ww); bz1.push_back(cz);
                            }
                            addRibbon(bx0, by0, bz0, bx1, by1, bz1, 0.0, 0.28, 0.96, 3.0f, 0.58f, 1.0f);
                        }
                    }
                } else if(lf.shape == phys::fol::LeafShape::PineCluster){
                    int nn = 8;
                    for(int k = 0; k < nn; ++k){
                        double ang = -1.35 + 2.70 * ((double)k / (double)(nn - 1));
                        double sx = std::sin(ang), cy = std::cos(ang);
                        double nl = L * (0.72 + 0.28 * std::cos(ang));
                        int ns = 2;
                        std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                        double sideX = cy, sideY = -sx * 0.7;
                        double sl = std::sqrt(sideX*sideX + sideY*sideY); sideX /= sl; sideY /= sl;
                        for(int q = 0; q < ns; ++q){
                            double t = (double)q / (double)(ns - 1);
                            double w = 0.5 * std::max(0.010, L * 0.050) * (1.0 - 0.78 * t);
                            double px = sx * nl * t;
                            double py = cy * nl * t * 0.82;
                            double pz = -0.10 * nl * t * t;
                            lx[q] = px - sideX * w; ly[q] = py - sideY * w; lz[q] = pz;
                            rx[q] = px + sideX * w; ry[q] = py + sideY * w; rz[q] = pz;
                        }
                        addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 4.0f, 0.5f, 1.0f);
                    }
                } else if(lf.shape == phys::fol::LeafShape::FlowerCluster){
                    // small stem + 4-5 open flowers (5 petals + yellow centre disc each)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.004, L * 0.045) * (1.0 - 0.5 * t);
                        lx[k] = -w; ly[k] = t * L; lz[k] = 0.0;
                        rx[k] = w; ry[k] = t * L; rz[k] = 0.0;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 1.0f, 0.7f, 1.0f);
                    int nf = 4;
                    double fr = std::max(0.034, W * 0.50);
                    for(int f = 0; f < nf; ++f){
                        double fa = f * 2.39996323 + L * 17.0;
                        double fx = std::cos(fa) * W * 0.34;
                        double fz = std::sin(fa) * W * 0.30 - 0.004;
                        double fy = L * (0.34 + 0.60 * ((double)f / (double)(nf - 1))) + (f & 1 ? 0.012 : -0.004);
                        double rr = fr * (0.82 + 0.22 * (double)((f * 7) % 5) / 5.0);
                        double phase = fa * 1.7;
                        for(int pidx = 0; pidx < 5; ++pidx){
                            double ang = phase + pidx * 6.283185307 / 5.0;
                            double dx = std::cos(ang), dy = std::sin(ang) * 0.92;
                            double px = -dy, py = dx;
                            double wx = rr * 0.24, wy = wx * 0.72;
                            double bx = fx + dx * rr * 0.13, by = fy + dy * rr * 0.13, bz = fz + 0.008;
                            double tx = fx + dx * rr, ty = fy + dy * rr, tz = fz + 0.012;
                            uint32_t vb0 = addVert(bx - px * wx * 0.55, by - py * wy * 0.55, bz,
                                                   0.0, 0.0, 1.0, 0.0f, 0.0f, (int)gn, (int)pi, 5.0f, 0.82f);
                            uint32_t vb1 = addVert(bx + px * wx * 0.55, by + py * wy * 0.55, bz,
                                                   0.0, 0.0, 1.0, 1.0f, 0.0f, (int)gn, (int)pi, 5.0f, 0.82f);
                            uint32_t vt0 = addVert(tx - px * wx * 0.16, ty - py * wy * 0.16, tz,
                                                   0.0, 0.0, 1.0, 0.25f, 1.0f, (int)gn, (int)pi, 5.0f, 1.0f);
                            uint32_t vt1 = addVert(tx + px * wx * 0.16, ty + py * wy * 0.16, tz,
                                                   0.0, 0.0, 1.0, 0.75f, 1.0f, (int)gn, (int)pi, 5.0f, 1.0f);
                            idx.push_back(vb0); idx.push_back(vb1); idx.push_back(vt0);
                            idx.push_back(vb1); idx.push_back(vt1); idx.push_back(vt0);
                        }
                        // yellow centre
                        double cr = rr * 0.24;
                        double cz = fz + 0.022;
                        uint32_t c0 = addVert(fx - cr, fy - cr, cz, 0,0,1, 0.25f, 0.25f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c1 = addVert(fx + cr, fy - cr, cz, 0,0,1, 0.75f, 0.25f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c2 = addVert(fx + cr, fy + cr, cz, 0,0,1, 0.75f, 0.75f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c3 = addVert(fx - cr, fy + cr, cz, 0,0,1, 0.25f, 0.75f, (int)gn, (int)pi, 9.0f, 1.0f);
                        addQuadIdx(c0, c1, c3, c2);
                    }
                } else if(lf.shape == phys::fol::LeafShape::SeedHead){
                    // culm + alternating grain spikelets (sea-oats panicle)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.004, W * 0.68) * (1.0 - 0.45 * t);
                        double yy = t * L;
                        double zz = -0.10 * L * t * t;
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 6.0f, 0.6f, 1.0f);
                    int nsp = 6;
                    for(int k = 0; k < nsp; ++k){
                        double t = 0.40 + 0.58 * ((double)k / (double)(nsp - 1));
                        double side = (k & 1) ? 1.0 : -1.0;
                        double by = t * L;
                        double bz = -0.10 * L * t * t;
                        double sl = L * 0.20 * (0.75 + 0.25 * std::sin(PI * t));
                        double dx = side * 0.75, dy = 0.45, dz = 0.10;
                        double dl = std::sqrt(dx*dx + dy*dy + dz*dz); dx/=dl; dy/=dl; dz/=dl;
                        double px = -dy * side, py = dx * side;
                        double ww = std::max(0.010, sl * 0.16);
                        double mx = dx * sl * 0.45, my = by + dy * sl * 0.45, mz = bz + dz * sl * 0.45;
                        double tx = dx * sl, ty = by + dy * sl, tz = bz + dz * sl;
                        (void)mx; (void)my; (void)mz;
                        uint32_t a0 = addVert(0 - px*ww*0.5, by - py*ww*0.5, bz, 0,0,1, 0.0f, 0.0f, (int)gn, (int)pi, 6.0f, 0.75f);
                        uint32_t a1 = addVert(0 + px*ww*0.5, by + py*ww*0.5, bz, 0,0,1, 1.0f, 0.0f, (int)gn, (int)pi, 6.0f, 0.75f);
                        uint32_t a2 = addVert(tx - px*ww*0.25, ty - py*ww*0.25, tz, 0,0,1, 0.2f, 1.0f, (int)gn, (int)pi, 6.0f, 1.0f);
                        uint32_t a3 = addVert(tx + px*ww*0.25, ty + py*ww*0.25, tz, 0,0,1, 0.8f, 1.0f, (int)gn, (int)pi, 6.0f, 1.0f);
                        idx.push_back(a0); idx.push_back(a1); idx.push_back(a2);
                        idx.push_back(a1); idx.push_back(a3); idx.push_back(a2);
                    }
                } else if(lf.shape == phys::fol::LeafShape::CoconutCluster){
                    // short stalk + low-poly coconuts (green/brown husk in shader)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.02, L * 0.05) * (1.0 - 0.4 * t);
                        lx[k] = -w; ly[k] = -t * L * 0.25; lz[k] = 0.0;
                        rx[k] = w; ry[k] = -t * L * 0.25; rz[k] = 0.0;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 0.0f, 0.45f, 0.65f);
                    int nnuts = 4;
                    double nutR = std::max(0.11, W * 0.44);
                    for(int n = 0; n < nnuts; ++n){
                        double ang = n * 1.7 + L * 11.0;
                        double rr = nutR * (0.82 + 0.20 * ((n * 3) % 4) / 4.0);
                        double cx = std::cos(ang) * nutR * 0.85;
                        double cz = std::sin(ang) * nutR * 0.70;
                        double cy = -L * (0.24 + 0.26 * (double)n / (double)(nnuts - 1)) - rr * 0.65;
                        int slices = 6, stacks = 4;
                        uint32_t base = (uint32_t)(v.size() / 12);
                        for(int st = 0; st <= stacks; ++st){
                            double th = PI * (double)st / (double)stacks;
                            double sy = std::cos(th), sr = std::sin(th);
                            for(int sl = 0; sl <= slices; ++sl){
                                double ph = 6.283185307 * (double)sl / (double)slices;
                                double nx = sr * std::cos(ph), ny = sy, nz = sr * std::sin(ph);
                                addVert(cx + nx * rr, cy + ny * rr * 1.08, cz + nz * rr * 0.90,
                                        nx, ny, nz, (float)sl / (float)slices, (float)st / (float)stacks,
                                        (int)gn, (int)pi, 7.0f, 0.58f + 0.38f * (float)st / (float)stacks);
                            }
                        }
                        for(int st = 0; st < stacks; ++st) for(int sl = 0; sl < slices; ++sl){
                            uint32_t i0 = base + (uint32_t)(st * (slices + 1) + sl);
                            uint32_t i1 = i0 + 1;
                            uint32_t i2 = base + (uint32_t)((st + 1) * (slices + 1) + sl);
                            uint32_t i3 = i2 + 1;
                            addQuadIdx(i0, i1, i2, i3);
                        }
                    }
                } else if(lf.shape == phys::fol::LeafShape::PineCone){
                    int ncones = 3;
                    for(int c = 0; c < ncones; ++c){
                        double side = (c == 0) ? 0.0 : ((c == 1) ? -1.0 : 1.0);
                        double cx = side * W * 0.36;
                        double cy = L * 0.10;
                        double cz = 0.0;
                        double cl = L * 0.55;
                        double cw = std::max(0.028, W * 0.42);
                        double ph = c * 1.9 + L * 9.0;
                        int slices = 5;
                        uint32_t botI = addVert(cx, cy, cz, 0, -1, 0, 0.5f, 0.0f, (int)gn, (int)pi, 8.0f, 0.55f);
                        uint32_t topI = addVert(cx, cy + cl, cz, 0, 1, 0, 0.5f, 1.0f, (int)gn, (int)pi, 8.0f, 0.95f);
                        uint32_t ringBase = (uint32_t)(v.size() / 12);
                        for(int sl = 0; sl <= slices; ++sl){
                            double ph2 = 6.283185307 * (double)sl / (double)slices + ph;
                            double nx = std::cos(ph2), nz = std::sin(ph2);
                            addVert(cx + nx * cw, cy + cl * 0.45, cz + nz * cw, nx, 0.25, nz,
                                    (float)sl / (float)slices, 0.45f, (int)gn, (int)pi, 8.0f, 0.85f);
                        }
                        for(int sl = 0; sl < slices; ++sl){
                            uint32_t r0 = ringBase + (uint32_t)sl, r1 = r0 + 1;
                            idx.push_back(botI); idx.push_back(r0); idx.push_back(r1);
                            idx.push_back(r0); idx.push_back(topI); idx.push_back(r1);
                        }
                    }
                }
            }
        }
        copySolidParts();
        cell.tris.insert(cell.tris.end(), idx.begin(), idx.end());
        nodeBase += (uint32_t)p.nodes.size();
    }
    // Pack full-detail cells contiguously, followed by coarse cells in the same
    // order, so adjacent visible cells of the same LOD can share one draw.
    foliageRanges.clear();
    foliagePlantRange.resize(foliage.plants.size());
    idx.clear();
    size_t total = 0;
    for(const auto& [key, cell] : buckets) total += cell.tris.size() + cell.coarse.size();
    idx.reserve(total);
    for(const auto& [key, cell] : buckets){
        FoliageDrawRange dr;
        dr.first = (uint32_t)idx.size();
        dr.count = (uint32_t)cell.tris.size();
        idx.insert(idx.end(), cell.tris.begin(), cell.tris.end());
        dr.cx = 0.5f * (cell.minx + cell.maxx);
        dr.cz = 0.5f * (cell.minz + cell.maxz);
        float dx = cell.maxx - cell.minx, dz = cell.maxz - cell.minz;
        dr.radius = 0.5f * std::sqrt(dx*dx + dz*dz) + 11.0f;
        dr.plantRadius = dr.radius;
        for(auto pi : cell.plantIds) foliagePlantRange[pi] = uint32_t(foliageRanges.size());
        foliageRanges.push_back(dr);
    }
    foliageIndexCount = (uint32_t)idx.size();
    size_t range = 0;
    for(const auto& [key, cell] : buckets){
        auto& dr = foliageRanges[range++];
        dr.coarseFirst = (uint32_t)idx.size();
        dr.coarseCount = (uint32_t)cell.coarse.size();
        idx.insert(idx.end(), cell.coarse.begin(), cell.coarse.end());
    }
    // The same two ring meshes cover every tree, fallen limb and constructed
    // part. A 20-byte instance record points to the original animated node.
    for(int kind = 0; kind < 2; ++kind){
        int sides = kind == 0 ? 7 : 5;
        uint32_t base = uint32_t(v.size() / 12);
        for(int ring = 0; ring < 2; ++ring){
            for(int side = 0; side <= sides; ++side){
                double angle = PI2 * side / sides;
                double x = std::cos(angle), z = std::sin(angle);
                addVert(x, ring, z, x, 0, z, float(side)/sides, ring * 1.1f,
                        0, 0, -1.0f, 0.62f + 0.38f * ring);
            }
        }
        tubeIndexFirst[kind] = uint32_t(idx.size());
        for(int side = 0; side < sides; ++side){
            uint32_t a = base + side, b = a + sides + 1;
            addQuadIdx(a, a+1, b, b+1);
        }
        tubeIndexCount[kind] = uint32_t(idx.size()) - tubeIndexFirst[kind];
    }
    foliageVertexCount = uint32_t(v.size() / 12);
    foliageInstanceOffset = v.size() * sizeof(float);
    v.insert(v.end(), 5, 0.0f); // instance zero for ordinary leaf geometry
    uint32_t nextInstance = 1;
    for(int kind = 0; kind < 2; ++kind){
        range = 0;
        for(const auto& [key, cell] : buckets){
            auto& dr = foliageRanges[range++];
            const auto& stream = cell.tubes[kind];
            dr.tubeFirst[kind] = nextInstance;
            dr.tubeCount[kind] = uint32_t(stream.size() / 5);
            nextInstance += dr.tubeCount[kind];
            foliageIndexCount += dr.tubeCount[kind] * tubeIndexCount[kind];
            v.insert(v.end(), stream.begin(), stream.end());
        }
    }
    fprintf(stderr, "[foliage] %u stem and branch instances, %u bytes each\n", nextInstance - 1, 20u);
    size_t vbBytes = v.size() * sizeof(float), ibBytes = idx.size() * sizeof(uint32_t);
    foliageVB = g.createBuffer(vbBytes, VK_BUFFER_USAGE_VERTEX_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    foliageIB = g.createBuffer(ibBytes, VK_BUFFER_USAGE_INDEX_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    g.uploadToBuffer(foliageVB, v.data(), vbBytes);
    g.uploadToBuffer(foliageIB, idx.data(), ibBytes);
    foliageMeshVersion = foliage.structureVersion;
}

} // namespace tl
