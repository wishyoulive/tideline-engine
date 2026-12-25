// Standalone tests for planet-scale procedural terrain / geology / climate / hydrology / streaming.
// Compile: zig c++ -std=c++20 -O2 -Isrc src/physics/engine/planet.cpp tools/physics/planet_test.cpp -o build/planet_test
#include "physics/engine/planet.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <numeric>
#include <tuple>
#include <set>
#include <string>
#include <vector>

using namespace tl::phys;
static constexpr double PI = 3.14159265358979323846;

static int fails = 0;
static void ck(bool ok, const char* name, const char* detail) {
    std::printf("[%s] %-38s | %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (!ok) ++fails;
}
static bool rel(double a, double b, double tol) { return std::fabs(a - b) <= std::fabs(b) * tol + 1e-15; }
static void ckRel(double a, double b, double tol, const char* name, const char* unit = "") {
    char buf[256];
    std::printf("[%s] %-38s | got %.10g, ref %.10g %s (rel %.3g)\n", rel(a, b, tol) ? "PASS" : "FAIL", name, a, b, unit,
                std::fabs(a - b) / std::max(std::fabs(b), 1e-300));
    (void)buf;
    if (!rel(a, b, tol)) ++fails;
}
static Vec3 fibPoint(int i, int n, double phase = 0.0) {
    double z = 1.0 - 2.0 * (i + 0.5) / n;
    double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    double th = 3.14159265358979323846 * (3.0 - std::sqrt(5.0)) * i + phase;
    return Vec3(r * std::cos(th), r * std::sin(th), z);
}

// ---------------------------------------------------------------- synthetic climate summaries for Koppen tests
static KoppenClimate synthKoppen(const double T[12], const double P[12], double lat) {
    double T2[12], P2[12];
    for (int i = 0; i < 12; ++i) { T2[i] = T[i]; P2[i] = P[i]; }
    return classifyKoppen(T2, P2, lat);
}
static void fill12(double a[12], double v) { for (int i = 0; i < 12; ++i) a[i] = v; }
static GeoBounds geoOf(const TileBounds& b) {
    return GeoBounds{b.latMinDeg, b.latMaxDeg, b.lonMinDeg, b.lonMaxDeg};
}

int main() {
    // ================================================================ 1. GEODESY
    std::printf("\n=== 1. WGS84 geodesy ===\n");
    ckRel(meridionalRadiusM(0.0), 6335439.327292, 1e-9, "M(equator)");
    ckRel(normalRadiusM(0.0), 6378137.0, 1e-12, "N(equator)");
    ckRel(normalRadiusM(90.0), 6399593.625758, 1e-8, "N(pole)");
    ckRel(meridionalRadiusM(90.0), normalRadiusM(90.0), 1e-12, "M(pole)==N(pole)");
    ckRel(wgs84SurfaceAreaM2(), 5.10065621724e14, 1e-9, "ellipsoid area", "m^2");
    ckRel(metersPerDegreeLat(0.0), 110574.27582, 1e-8, "1 deg lat at equator", "m");
    ckRel(metersPerDegreeLat(45.0), 111131.77741, 1e-7, "1 deg lat at 45N", "m");
    ckRel(metersPerDegreeLat(60.0), 111412.28746, 1e-7, "1 deg lat at 60N", "m");
    ckRel(metersPerDegreeLon(0.0), 111319.49079, 1e-8, "1 deg lon at equator", "m");
    ckRel(metersPerDegreeLon(60.0), 55800.00157, 1e-7, "1 deg lon at 60N", "m");
    ckRel(gravitySomiglianaMps2(0.0), 9.7803253359, 1e-9, "gravity equator", "m/s^2");
    ckRel(gravitySomiglianaMps2(90.0), 9.8321849378, 1e-9, "gravity pole", "m/s^2");
    ckRel(gravitySomiglianaMps2(45.0), 9.80619777, 1e-7, "gravity 45N", "m/s^2");
    ckRel(gravitySomiglianaMps2(45.0, 1000.0), gravitySomiglianaMps2(45.0) - 0.003086, 2e-5, "free-air 1 km", "m/s^2");
    ckRel(authalicLatitudeRad(45.0) / wgs84::deg, 44.871703, 1e-6, "authalic lat at 45N", "deg");

    // Vincenty (1975) Flinders Peak -> Buninyong benchmark
    const double fl_lat = -(37 + 57 / 60.0 + 3.72030 / 3600.0);
    const double fl_lon = 144 + 25 / 60.0 + 29.52440 / 3600.0;
    const double bu_lat = -(37 + 39 / 60.0 + 10.15610 / 3600.0);
    const double bu_lon = 143 + 55 / 60.0 + 35.38390 / 3600.0;
    GeodesicSolution vs = geodesicInverse(fl_lat, fl_lon, bu_lat, bu_lon);
    ck(vs.converged, "vincenty converged", "Flinders-Buninyong");
    ckRel(vs.distanceM, 54972.271, 2e-7, "vincenty distance (1975 bench)", "m");
    ckRel(vs.azimuth1Deg, 306.868159, 2e-6, "vincenty azimuth1", "deg");
    GeoPoint dp = geodesicDirect(fl_lat, fl_lon, vs.azimuth1Deg, vs.distanceM);
    ck(std::fabs(dp.latDeg - bu_lat) < 2e-7 && std::fabs(dp.lonDeg - bu_lon) < 2e-7, "vincenty direct->Buninyong",
       "endpoint matches within 2e-7 deg");
    ckRel(geodesicInverse(0, 0, 0, 1).distanceM, 111319.4908, 1e-8, "equator 1 deg lon", "m");
    ckRel(geodesicInverse(0, 0, 90, 0).distanceM, 10001965.729, 2e-8, "meridian quadrant", "m");
    ckRel(geodesicInverse(60, 0, 60, 1).distanceM, 55799.1, 3e-4, "60N 1 deg lon geodesic", "m");
    // direct/inverse round trip on a deterministic set of pairs
    double maxRt = 0.0;
    for (int i = 0; i < 200; ++i) {
        double lat1 = -70.0 + 140.0 * (0.5 + 0.5 * std::sin(i * 1.7));
        double lon1 = -180.0 + 360.0 * (0.5 + 0.5 * std::sin(i * 0.31 + 1.0));
        double lat2 = -70.0 + 140.0 * (0.5 + 0.5 * std::sin(i * 2.3 + 2.0));
        double lon2 = -180.0 + 360.0 * (0.5 + 0.5 * std::sin(i * 0.57 + 3.0));
        GeodesicSolution s = geodesicInverse(lat1, lon1, lat2, lon2);
        GeoPoint g = geodesicDirect(lat1, lon1, s.azimuth1Deg, s.distanceM);
        GeodesicSolution s2 = geodesicInverse(g.latDeg, g.lonDeg, lat2, lon2);
        maxRt = std::max(maxRt, s2.distanceM);
    }
    char msg[160];
    std::snprintf(msg, sizeof(msg), "max endpoint error %.3g m over 200 pairs", maxRt);
    ck(maxRt < 0.05, "vincenty direct/inverse roundtrip", msg);
    // local frame + ecef roundtrip
    double maxOrtho = 0.0, maxRound = 0.0;
    for (int i = 0; i < 100; ++i) {
        double lat = -85.0 + 170.0 * (0.5 + 0.5 * std::sin(i * 0.77));
        double lon = -180.0 + 360.0 * (0.5 + 0.5 * std::sin(i * 1.31 + 0.4));
        double h = 5000.0 * std::sin(i * 0.9);
        LocalFrame f = localFrameAt(lat, lon, h);
        maxOrtho = std::max({maxOrtho, std::fabs(length(f.up) - 1.0), std::fabs(length(f.east) - 1.0),
                             std::fabs(length(f.north) - 1.0), std::fabs(dot(f.up, f.east)),
                             std::fabs(dot(f.up, f.north)), std::fabs(dot(f.east, f.north))});
        Vec3 e = geodeticToEcef(lat, lon, h);
        GeoPoint g = ecefToGeodetic(e);
        double dlat = std::fabs(g.latDeg - lat), dlon = std::fabs(g.lonDeg - lon);
        if (dlon > 180.0) dlon = 360.0 - dlon;
        maxRound = std::max({maxRound, dlat, dlon, std::fabs(g.heightM - h) / 1000.0});
        GeoPoint g2 = unitToGeodetic(geodeticToUnit(lat, lon));
        double dlat2 = std::fabs(g2.latDeg - lat), dlon2 = std::fabs(g2.lonDeg - lon);
        if (dlon2 > 180.0) dlon2 = 360.0 - dlon2;
        maxRound = std::max({maxRound, dlat2, dlon2});
    }
    std::snprintf(msg, sizeof(msg), "max orthogonality err %.2g", maxOrtho);
    ck(maxOrtho < 1e-14, "local ENU frame orthonormal", msg);
    std::snprintf(msg, sizeof(msg), "max roundtrip err %.2g (deg / km)", maxRound);
    ck(maxRound < 1e-8, "ecef/unit geodetic roundtrip", msg);

    // areas
    ckRel(geodesicCellAreaM2(0, 1, 0, 1), 1.2308463894e10, 1e-9, "1x1 deg cell at equator", "m^2");
    ckRel(geodesicCellAreaM2(60, 61, 0, 1), 6.1231408787e9, 1e-9, "1x1 deg cell at 60N", "m^2");
    std::vector<GeoPoint> oct = {{0, 0, 0}, {0, 90, 0}, {90, 90, 0}, {90, 0, 0}};
    ckRel(geodesicPolygonAreaM2(oct), wgs84SurfaceAreaM2() / 8.0, 1e-9, "octant polygon area", "m^2");
    auto makeCellPoly = [](double lat0, double lat1, double lon0, double lon1) {
        return std::vector<GeoPoint>{{lat0, lon0, 0}, {lat0, lon1, 0}, {lat1, lon1, 0}, {lat1, lon0, 0}};
    };
    double a10e = geodesicCellAreaM2(0, 5, 0, 5), a10p = geodesicPolygonAreaM2(makeCellPoly(0, 5, 0, 5));
    ckRel(a10p, a10e, 1e-3, "polygon 5deg equatorial cell", "m^2");
    double a2m = geodesicCellAreaM2(44, 46, 20, 22), a2p = geodesicPolygonAreaM2(makeCellPoly(44, 46, 20, 22));
    ckRel(a2p, a2m, 5e-4, "polygon 2deg cell at 45N", "m^2");
    double a1m = geodesicCellAreaM2(-1, 0, -1, 0), a1p = geodesicPolygonAreaM2(makeCellPoly(-1, 0, -1, 0));
    ckRel(a1p, a1m, 2e-4, "polygon 1deg cell at equator", "m^2");
    ckRel(greatCircleDistanceM(0, 0, 0, 1), wgs84::R_mean * wgs84::deg, 1e-12, "haversine 1 deg at equator", "m");
    {
        GeodesicSolution anti = geodesicInverse(0.0, 0.0, 0.0, 180.0);
        std::snprintf(msg, sizeof(msg), "antipodal fallback converged=%d distance=%.0f m (pi*R_auth=%.0f)", anti.converged,
                      anti.distanceM, PI * wgs84::R_authalic);
        ck(!anti.converged && std::fabs(anti.distanceM - PI * wgs84::R_authalic) < 1.0, "near-antipodal authalic fallback", msg);
    }
    ck(geoBoundsContains({10, 20, 30, 40}, 15, 35) && !geoBoundsContains({10, 20, 30, 40}, 25, 35) &&
           geoBoundsContains({-10, 10, 170, -170}, 0, 175) && geoBoundsContains({-10, 10, 170, -170}, 0, -175),
       "GeoBounds contains/wrap", "ok");

    // ================================================================ 2. SPHERICAL HARMONICS + NOISE
    std::printf("\n=== 2. Spherical harmonics & noise ===\n");
    ckRel(realSphericalHarmonic(1, 0, false, Vec3(0, 0, 1)), std::sqrt(3.0 / (4.0 * PI)), 1e-12, "Y10(north pole)");
    ckRel(realSphericalHarmonic(1, 0, false, Vec3(std::sqrt(0.75), 0, 0.5)), 0.5 * std::sqrt(3.0 / (4.0 * PI)), 1e-12,
          "Y10(30N)");
    ckRel(realSphericalHarmonic(1, 1, false, Vec3(1, 0, 0)), std::sqrt(3.0 / (4.0 * PI)), 1e-12, "Y11c(+X)");
    ckRel(realSphericalHarmonic(2, 0, false, Vec3(0, 0, 1)), std::sqrt(5.0 / (4.0 * PI)), 1e-12, "Y20(north pole)");
    ck(std::fabs(realSphericalHarmonic(3, 2, true, Vec3(0, 0, 1))) < 1e-15, "Y_lm m>0 at pole = 0", "exact support");
    // orthonormality by direct quadrature for a selected basis set
    struct LM { int l, m; bool s; };
    const std::vector<LM> basis = {{0, 0, false}, {1, 0, false}, {1, 1, false}, {1, 1, true}, {2, 0, false},
                                   {2, 1, false}, {2, 2, true}, {3, 0, false}, {3, 2, false}, {4, 4, false}};
    const int NT = 900, NP = 360;
    double maxNormErr = 0.0, maxCrossErr = 0.0;
    std::vector<double> norms(basis.size(), 0.0);
    std::vector<std::vector<double>> cross(basis.size(), std::vector<double>(basis.size(), 0.0));
    double dth = PI / NT, dph = 2.0 * PI / NP;
    for (int it = 0; it < NT; ++it) {
        double th = (it + 0.5) * dth;
        double st = std::sin(th), ct = std::cos(th);
        for (int ip = 0; ip < NP; ++ip) {
            double ph = (ip + 0.5) * dph;
            Vec3 u(st * std::cos(ph), st * std::sin(ph), ct);
            double w = st * dth * dph;
            double y[10];
            for (size_t k = 0; k < basis.size(); ++k) y[k] = realSphericalHarmonic(basis[k].l, basis[k].m, basis[k].s, u);
            for (size_t a = 0; a < basis.size(); ++a) {
                norms[a] += y[a] * y[a] * w;
                for (size_t b = 0; b < basis.size(); ++b) cross[a][b] += y[a] * y[b] * w;
            }
        }
    }
    for (size_t a = 0; a < basis.size(); ++a) {
        maxNormErr = std::max(maxNormErr, std::fabs(norms[a] - 1.0));
        for (size_t b = 0; b < basis.size(); ++b) {
            if (a != b) maxCrossErr = std::max(maxCrossErr, std::fabs(cross[a][b]));
        }
    }
    std::snprintf(msg, sizeof(msg), "max norm err %.2g, max cross err %.2g", maxNormErr, maxCrossErr);
    ck(maxNormErr < 5e-5 && maxCrossErr < 5e-5, "real SH orthonormality l<=4", msg);

    auto cA = makeHarmonicCoefficients(7, 0.85, 12345);
    auto cB = makeHarmonicCoefficients(7, 0.85, 12345);
    auto cC = makeHarmonicCoefficients(7, 0.85, 12346);
    bool sameCoeff = cA.size() == cB.size() && cA.size() == 35;
    for (size_t i = 0; sameCoeff && i < cA.size(); ++i) {
        sameCoeff = cA[i].cosCoeff == cB[i].cosCoeff && cA[i].sinCoeff == cB[i].sinCoeff && cA[i].l == cB[i].l;
    }
    bool diffCoeff = cA[5].cosCoeff != cC[5].cosCoeff;
    ck(sameCoeff && diffCoeff && cA.size() == 35, "harmonic coefficients deterministic", "35 coeffs, seed changes");
    double poleSkew = std::fabs(synthesizeSphericalHarmonics(geodeticToUnit(89.9999, 0), cA) -
                                 synthesizeSphericalHarmonics(geodeticToUnit(89.9999, 180), cA));
    std::snprintf(msg, sizeof(msg), "|f(89.9999N,0)-f(89.9999N,180)| = %.2g", poleSkew);
    ck(poleSkew < 2e-4, "SH synthesis continuous at pole", msg);

    // noise determinism/continuity/bounds
    {
        uint64_t hs = 0x1234ULL;
        double maxN = 0.0, maxFbm = 0.0, maxRidgedLo = 1.0, maxRidgedHi = 0.0;
        double maxLip = 0.0;
        for (int i = 0; i < 400; ++i) {
            Vec3 p = fibPoint(i, 400, 0.1) * (3.0 + 20.0 * std::fabs(std::sin(i * 0.7)));
            double n1 = gradientNoise3D(p, hs), n2 = gradientNoise3D(p, hs);
            if (n1 != n2) maxLip = 1e9;
            maxN = std::max(maxN, std::fabs(n1));
            Vec3 d(1e-4, -2e-4, 3e-4);
            double nd = gradientNoise3D(p + d, hs);
            maxLip = std::max(maxLip, std::fabs(nd - n1) / length(d));
            maxFbm = std::max(maxFbm, std::fabs(fbm3D(p, hs, 5)));
            double r = ridgedMultifractal3D(p, hs, 5);
            maxRidgedLo = std::min(maxRidgedLo, r);
            maxRidgedHi = std::max(maxRidgedHi, r);
        }
        std::snprintf(msg, sizeof(msg), "|n|<=%.3f lip<=%.2f fbm<=%.3f ridged [%.3f,%.3f]", maxN, maxLip, maxFbm,
                      maxRidgedLo, maxRidgedHi);
        ck(maxN < 1.1 && maxLip < 12.0 && maxFbm <= 1.0 && maxRidgedLo >= 0.0 && maxRidgedHi <= 1.0 && maxLip < 1e8,
           "3D noise bounds/continuity/determinism", msg);
    }

    // ================================================================ 3. PLANET CONSTRUCTION
    std::printf("\n=== 3. Planet terrain (default Earth-like) ===\n");
    auto t0 = std::chrono::steady_clock::now();
    PlanetParams pp;
    PlanetTerrain planet(pp);
    auto t1 = std::chrono::steady_clock::now();
    double buildMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::snprintf(msg, sizeof(msg), "constructor %.1f ms, sea level datum %.2f m", buildMs, planet.seaLevelRawM());
    ck(buildMs < 5000.0, "PlanetTerrain constructor", msg);

    // ocean/land statistics on independent Fibonacci set
    const int NS = 8192;
    int nOcean = 0;
    double minE = 1e9, maxE = -1e9, sumLand = 0, sumOcean = 0, maxSpeed = 0, maxConv = 0, maxDiv = 0, maxShear = 0;
    double maxCrust = 0, minCrust = 1e9, crustCont = 0, crustOcean = 0;
    int nCont = 0, nOc = 0;
    for (int i = 0; i < NS; ++i) {
        Vec3 u = fibPoint(i, NS, 0.73);
        double e = planet.elevationM(u);
        minE = std::min(minE, e); maxE = std::max(maxE, e);
        if (e < 0.0) { ++nOcean; sumOcean += e; } else { sumLand += e; }
        if (i % 8 == 0) {
            TectonicState ts = planet.tectonicState(u);
            maxSpeed = std::max(maxSpeed, length(ts.velocityMperMyr));
            maxConv = std::max(maxConv, ts.convergencePerMyr);
            maxDiv = std::max(maxDiv, ts.divergencePerMyr);
            maxShear = std::max(maxShear, ts.shearPerMyr);
            double tc = planet.crustThicknessM(u);
            if (tc > maxCrust) maxCrust = tc;
            if (tc < minCrust) minCrust = tc;
            if (tc > 20000.0) { crustCont += tc; ++nCont; } else { crustOcean += tc; ++nOc; }
        }
    }
    double oceanFrac = static_cast<double>(nOcean) / NS;
    double meanLand = sumLand / std::max(1, NS - nOcean);
    double meanOcean = sumOcean / std::max(1, nOcean);
    std::snprintf(msg, sizeof(msg), "ocean frac %.4f (target 0.71), land mean %.0f m, ocean mean %.0f m", oceanFrac, meanLand,
                  meanOcean);
    ck(oceanFrac > 0.67 && oceanFrac < 0.75, "ocean fraction sanity", msg);
    std::snprintf(msg, sizeof(msg), "elev range [%.0f, %.0f] m; land mean %.0f m; ocean mean %.0f m", minE, maxE, meanLand, meanOcean);
    ck(minE < -5000.0 && maxE > 4500.0 && meanLand > 150.0 && meanLand < 1300.0 && meanOcean < -2500.0 && meanOcean > -5500.0,
       "hypsometry (land/ocean elevations)", msg);
    std::snprintf(msg, sizeof(msg), "vmax %.0f km/Myr, max conv %.4f /Myr, max div %.4f /Myr, shear %.4f /Myr",
                  maxSpeed * 1e-3, maxConv, maxDiv, maxShear);
    ck(maxSpeed > 2.0e4 && maxSpeed < 4.0e5 && maxConv > 0.006 && maxDiv > 0.006 && maxShear > 0.004,
       "plate tectonics strain field active", msg);
    std::snprintf(msg, sizeof(msg), "crust thickness [%.1f, %.1f] km; cont mean %.1f km, ocean mean %.1f km", minCrust * 1e-3,
                  maxCrust * 1e-3, nCont ? crustCont / nCont * 1e-3 : 0, nOc ? crustOcean / nOc * 1e-3 : 0);
    ck(nCont > 0 && nOc > 0 && crustCont / std::max(1, nCont) > 30000.0 && crustOcean / std::max(1, nOc) < 12000.0,
       "Airy crust thickness (cont/ocean)", msg);
    // isOcean consistency
    {
        int bad = 0;
        for (int i = 0; i < 500; ++i) {
            Vec3 u = fibPoint(i, 500, 0.21);
            if (planet.isOcean(u) != (planet.elevationM(u) < 0.0)) ++bad;
        }
        ck(bad == 0, "isOcean == (elevation < 0)", "500 samples");
    }
    // determinism + serialization
    PlanetTerrain planet2(pp);
    bool bitwise = true;
    for (int i = 0; i < 64; ++i) {
        Vec3 u = fibPoint(i, 64, 0.33);
        if (planet.elevationM(u) != planet2.elevationM(u)) bitwise = false;
    }
    ck(bitwise && planet.stateHash() == planet2.stateHash() && planet.sampleHash(64) == planet2.sampleHash(64),
       "determinism (two instances)", "bitwise equal elevations & hashes");
    PlanetParams pp2 = pp; pp2.seed = 0xABCDEF12345ULL;
    PlanetTerrain planetAlt(pp2);
    ck(planetAlt.stateHash() != planet.stateHash() && planetAlt.sampleHash(64) != planet.sampleHash(64),
       "seed changes planet", "different state/sample hashes");
    {
        std::vector<uint8_t> bytes = planet.serialize();
        PlanetTerrain restored(PlanetParams{});
        bool ok = PlanetTerrain::deserialize(bytes, restored);
        double maxDiff = 0.0;
        for (int i = 0; i < 128; ++i) {
            Vec3 u = fibPoint(i, 128, 0.55);
            maxDiff = std::max(maxDiff, std::fabs(restored.elevationM(u) - planet.elevationM(u)));
        }
        std::snprintf(msg, sizeof(msg), "%zu bytes, max elev diff %.2g m, hash equal %d", bytes.size(), maxDiff,
                      restored.stateHash() == planet.stateHash());
        ck(ok && maxDiff < 1e-9 && restored.stateHash() == planet.stateHash(), "serialize/deserialize roundtrip", msg);
        std::vector<uint8_t> trunc(bytes.begin(), bytes.begin() + bytes.size() / 2);
        PlanetTerrain bad;
        ck(!PlanetTerrain::deserialize(trunc, bad), "deserialize rejects truncated", "ok");
        std::vector<uint8_t> corrupt = bytes;
        corrupt[0] = 'X';
        ck(!PlanetTerrain::deserialize(corrupt, bad), "deserialize rejects bad magic", "ok");
        // Explicit little-endian wire format (version 2): magic, version, seed, first double
        bool leVer = bytes.size() >= 32 && bytes[4] == 2 && bytes[5] == 0 && bytes[6] == 0 && bytes[7] == 0;
        uint64_t seedVal = planet.params().seed;
        bool leSeed = true;
        for (int i = 0; i < 8; ++i) {
            if (bytes[8 + i] != static_cast<uint8_t>((seedVal >> (8 * i)) & 0xFFu)) leSeed = false;
        }
        // radiusScale (=1.0 default) at offset 24: IEEE-754 binary64 little-endian bytes
        static const uint8_t oneLe[8] = {0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xF0, 0x3F};
        bool leDouble = true;
        for (int i = 0; i < 8; ++i) if (bytes[24 + i] != oneLe[i]) leDouble = false;
        std::snprintf(msg, sizeof(msg), "magic+ver %c%c%c%c v%u.%u, seed LE %d, double 1.0 LE %d",
                      bytes[0], bytes[1], bytes[2], bytes[3], bytes[4], bytes[5], leSeed, leDouble);
        ck(leVer && leSeed && leDouble, "serialization explicit little-endian", msg);
        std::vector<uint8_t> oldVer = bytes;
        oldVer[4] = 1;
        ck(!PlanetTerrain::deserialize(oldVer, bad), "deserialize rejects version 1", "ok");
    }
    // continuity across antimeridian & small perturbations
    {
        double e1 = planet.elevationM(45.0, 179.99999), e2 = planet.elevationM(45.0, -179.99999);
        double e3 = planet.elevationM(45.0, 10.0), e4 = planet.elevationM(45.000001, 10.0);
        std::snprintf(msg, sizeof(msg), "antimeridian diff %.3g m; 1e-6 deg diff %.3g m", std::fabs(e1 - e2), std::fabs(e3 - e4));
        ck(std::fabs(e1 - e2) < 10.0 && std::fabs(e3 - e4) < 0.05, "terrain continuity (antimeridian/tiny)", msg);
    }
    // temperature lapse consistency
    {
        double maxLapseErr = 0.0;
        for (int i = 0; i < 64; ++i) {
            Vec3 u = fibPoint(i, 64, 0.77);
            GeoPoint gp = unitToGeodetic(u);
            double e = planet.elevationM(u);
            double T = planet.surfaceTemperatureK(u, 150);
            double Tex = planet.ebmTemperatureK(gp.latDeg, 150) - pp.lapseRateKPerM * std::max(0.0, e);
            maxLapseErr = std::max(maxLapseErr, std::fabs(T - Tex));
        }
        std::snprintf(msg, sizeof(msg), "max deviation %.2g K", maxLapseErr);
        ck(maxLapseErr < 1e-10, "surface T = EBM - lapse * elev", msg);
    }

    // ================================================================ 4. TILES / STREAMING / DETAIL SIGNAL
    std::printf("\n=== 4. Cube-sphere tiles & detail signal ===\n");
    {
        double sumRootArea = 0.0, sumL3Area = 0.0;
        for (int f = 0; f < 6; ++f) {
            TileKey k; k.face = static_cast<uint8_t>(f); k.level = 0; k.ix = 0; k.iy = 0;
            TileBounds b = computeTileBounds(k);
            sumRootArea += b.areaM2;
            ck(std::fabs(b.angularRadiusRad - 0.9553166181) < 1e-6 && b.latMinDeg >= -90.0 && b.latMaxDeg <= 90.0 &&
                   b.areaM2 > 0.0,
               f == 0 ? "root tile bounds (face +X)" : "root tile bounds", "angular radius 54.7356 deg");
            for (int iy = 0; iy < 8; ++iy) for (int ix = 0; ix < 8; ++ix) {
                TileKey k3; k3.face = k.face; k3.level = 3; k3.ix = ix; k3.iy = iy;
                sumL3Area += tileAreaM2(k3);
            }
        }
        // True tile bounds: corners, centre and poles contained; polar roots reach +/-90 deg.
        {
            bool rootCorners = true, rootCenters = true, polarExact = true;
            for (int f = 0; f < 6; ++f) {
                TileKey k; k.face = static_cast<uint8_t>(f); k.level = 0; k.ix = 0; k.iy = 0;
                TileBounds b = computeTileBounds(k);
                for (int c = 0; c < 4; ++c) {
                    GeoPoint g = unitToGeodetic(b.cornerDirs[c]);
                    if (!geoBoundsContains(geoOf(b), g.latDeg, g.lonDeg)) rootCorners = false;
                }
                GeoPoint gc = unitToGeodetic(b.centerDir);
                if (!geoBoundsContains(geoOf(b), gc.latDeg, gc.lonDeg)) rootCenters = false;
                if (f == 4) {
                    if (std::fabs(b.latMaxDeg - 90.0) > 1e-9 || !geoBoundsContains(geoOf(b), 90.0, 0.0) ||
                        !geoBoundsContains(geoOf(b), 89.0, 0.0) || !geoBoundsContains(geoOf(b), 89.0, 123.0))
                        polarExact = false;
                } else if (f == 5) {
                    if (std::fabs(b.latMinDeg + 90.0) > 1e-9 || !geoBoundsContains(geoOf(b), -90.0, 0.0) ||
                        !geoBoundsContains(geoOf(b), -89.0, 0.0) || !geoBoundsContains(geoOf(b), -89.0, -123.0))
                        polarExact = false;
                }
            }
            std::snprintf(msg, sizeof(msg), "corners %d, centres %d, polar roots +/-90 & pole contained %d",
                          rootCorners, rootCenters, polarExact);
            ck(rootCorners && rootCenters && polarExact, "root tile bounds contain tile & poles", msg);
            // Every level 0..2 tile bounds contain all corners, centre and a 5x5 interior grid.
            bool allContained = true;
            int nTiles = 0, nSamples = 0;
            for (int f = 0; f < 6; ++f) {
                for (int lev = 0; lev <= 2; ++lev) {
                    int N = 1 << lev;
                    for (int iy = 0; iy < N; ++iy) for (int ix = 0; ix < N; ++ix) {
                        TileKey k{static_cast<uint8_t>(f), static_cast<uint8_t>(lev),
                                  static_cast<uint32_t>(ix), static_cast<uint32_t>(iy)};
                        TileBounds b = computeTileBounds(k);
                        ++nTiles;
                        for (int c = 0; c < 4; ++c) {
                            GeoPoint g = unitToGeodetic(b.cornerDirs[c]);
                            if (!geoBoundsContains(geoOf(b), g.latDeg, g.lonDeg)) allContained = false;
                        }
                        GeoPoint gc = unitToGeodetic(b.centerDir);
                        if (!geoBoundsContains(geoOf(b), gc.latDeg, gc.lonDeg)) allContained = false;
                        for (int su = 0; su <= 4; ++su) for (int sv = 0; sv <= 4; ++sv) {
                            Vec3 d = tileLocalToDirection(k, su / 4.0, sv / 4.0);
                            GeoPoint g = unitToGeodetic(d);
                            ++nSamples;
                            if (!geoBoundsContains(geoOf(b), g.latDeg, g.lonDeg)) allContained = false;
                        }
                        if (f == 4 || f == 5) {
                            double N1 = static_cast<double>(N);
                            double s0 = 2.0 * ix / N1 - 1.0, s1 = 2.0 * (ix + 1) / N1 - 1.0;
                            double t0 = 2.0 * iy / N1 - 1.0, t1 = 2.0 * (iy + 1) / N1 - 1.0;
                            if (s0 <= 0.0 && 0.0 <= s1 && t0 <= 0.0 && 0.0 <= t1) {
                                double poleLat = (f == 4) ? 90.0 : -90.0;
                                if (std::fabs((f == 4 ? b.latMaxDeg : b.latMinDeg) - poleLat) > 1e-9)
                                    allContained = false;
                                if (!geoBoundsContains(geoOf(b), poleLat, 37.0)) allContained = false;
                            }
                        }
                    }
                }
            }
            std::snprintf(msg, sizeof(msg), "%d tiles L0-2, %d boundary/interior samples all inside bounds",
                          nTiles, nSamples);
            ck(allContained, "all L0-2 tile bounds contain their tiles", msg);
        }
        double sphere = 4.0 * PI * wgs84::R_mean * wgs84::R_mean;
        std::snprintf(msg, sizeof(msg), "root sum rel err %.2g; L3 sum rel err %.2g", std::fabs(sumRootArea - sphere) / sphere,
                      std::fabs(sumL3Area - sphere) / sphere);
        ck(std::fabs(sumRootArea - sphere) / sphere < 1e-6 && std::fabs(sumL3Area - sphere) / sphere < 1e-7,
           "tile areas partition sphere", msg);
        // seam equality: shared edge directions across faces & adjacent tiles
        Vec3 a = tileLocalToDirection({0, 1, 1, 0}, 1.0, 0.37);
        Vec3 b = cubeFaceDirection(5, -1.0, 0.37 - 1.0);
        ck(std::fabs(dot(a, b) - 1.0) < 1e-15, "cube face seam (+X/-Z) direction", "identical direction");
        TileKey tA{0, 4, 5, 6}, tB{0, 4, 6, 6};
        double maxSeam = 0.0;
        for (int k = 0; k <= 32; ++k) {
            double v = k / 32.0;
            maxSeam = std::max(maxSeam, std::fabs(planet.elevationOnTile(tA, 1.0, v) - planet.elevationOnTile(tB, 0.0, v)));
        }
        std::snprintf(msg, sizeof(msg), "max |dElev| across adjacent tile edge = %.2g m", maxSeam);
        ck(maxSeam < 1e-8, "tile seam continuity (same face)", msg);
        // cross-face seam: face 0 right edge s=+1 (ix=N-1,u=1) <-> face 5 left edge s=-1 (ix=0,u=0), same t
        TileKey cA{0, 3, 7, 2}, cBface5{5, 3, 0, 2};
        double maxSeamCF = 0.0;
        for (int k = 0; k <= 32; ++k) {
            double v = k / 32.0;
            maxSeamCF = std::max(maxSeamCF, std::fabs(planet.elevationOnTile(cA, 1.0, v) - planet.elevationOnTile(cBface5, 0.0, v)));
        }
        std::snprintf(msg, sizeof(msg), "max |dElev| across +X/-Z face seam = %.2g m", maxSeamCF);
        ck(maxSeamCF < 1e-8, "tile seam continuity (cross-face)", msg);
        // tile edges shrink by ~2 per level
        TileKey l0{2, 0, 0, 0}, l1{2, 1, 0, 0}, l2{2, 2, 0, 0};
        double e0 = computeTileBounds(l0).edgeLengthM, e1 = computeTileBounds(l1).edgeLengthM,
               e2 = computeTileBounds(l2).edgeLengthM;
        std::snprintf(msg, sizeof(msg), "edge L0 %.0f km, L1 %.0f km, L2 %.0f km", e0 * 1e-3, e1 * 1e-3, e2 * 1e-3);
        ck(e0 > e1 && e1 > e2 && e1 < 0.80 * e0 && e1 > 0.42 * e0 && e2 < 0.6 * e1, "tile edge length vs LOD", msg);
        // detail signal: monotonic with camera distance, deterministic
        DetailParams dp;
        CameraView cam;
        cam.forward = Vec3(-1, 0, 0);
        cam.viewportHeightPx = dp.viewportHeightPx;
        TileKey probe{4, 0, 0, 0}; // +Z face centre, camera along +Z above it
        int prevBase = -1;
        bool mono = true;
        std::vector<int> distLevels;
        for (double dist : {3.0e7, 1.0e7, 3.0e6, 1.0e6, 3.0e5}) {
            cam.posEcef = Vec3(0, 0, wgs84::R_mean + dist);
            cam.forward = Vec3(0, 0, -1);
            DetailSignal s1 = planet.detailSignal(probe, cam, dp);
            DetailSignal s2 = planet.detailSignal(probe, cam, dp);
            if (!(s1.level == s2.level && s1.hash01 == s2.hash01 && s1.baseLevel == s2.baseLevel)) mono = false;
            if (s1.baseLevel < prevBase) mono = false;
            prevBase = s1.baseLevel;
            distLevels.push_back(s1.level);
        }
        std::snprintf(msg, sizeof(msg), "levels at 3e7..3e5 m: %d,%d,%d,%d,%d", distLevels[0], distLevels[1], distLevels[2],
                      distLevels[3], distLevels[4]);
        ck(mono && distLevels.back() > distLevels.front(), "detail signal monotonic + deterministic", msg);
        ck(planet.detailSignal(probe, cam, dp).hash01 >= 0.0 && planet.detailSignal(probe, cam, dp).hash01 < 1.0 &&
               planet.detailSignal(probe, cam, dp).geographicScale > 0.1,
           "detail signal fields valid", "hash01 in [0,1), geographicScale");
        // CameraView optics (fovYRad, viewportHeightPx, targetPixelError, nearM) drive LOD
        {
            CameraView c;
            c.posEcef = Vec3(0, 0, wgs84::R_mean + 3.0e7);
            c.forward = Vec3(0, 0, -1);
            c.fovYRad = dp.fovYRad;
            c.viewportHeightPx = dp.viewportHeightPx;
            DetailSignal base = planet.detailSignal(probe, c, dp);
            CameraView narrow = c; narrow.fovYRad = 0.5 * c.fovYRad;
            DetailSignal sn = planet.detailSignal(probe, narrow, dp);
            CameraView tall = c; tall.viewportHeightPx = 2.0 * c.viewportHeightPx;
            DetailSignal st = planet.detailSignal(probe, tall, dp);
            CameraView fine = c; fine.targetPixelError = 1.0;
            CameraView coarse = c; coarse.targetPixelError = 4.0;
            DetailSignal sf = planet.detailSignal(probe, fine, dp);
            DetailSignal sc = planet.detailSignal(probe, coarse, dp);
            CameraView farNear = c; farNear.nearM = 5.0e7;
            DetailSignal snear = planet.detailSignal(probe, farNear, dp);
            double expFovRatio = std::tan(0.5 * c.fovYRad) / std::tan(0.25 * c.fovYRad);
            double fovRatio = sn.projectedPixels / base.projectedPixels;
            double vhRatio = st.projectedPixels / base.projectedPixels;
            double nearRatio = snear.projectedPixels / base.projectedPixels;
            std::snprintf(msg, sizeof(msg),
                          "fov ratio %.4f (exp %.4f), viewport ratio %.4f, targetError levels fine/base/coarse %d/%d/%d, near ratio %.3f",
                          fovRatio, expFovRatio, vhRatio, sf.baseLevel, base.baseLevel, sc.baseLevel, nearRatio);
            ck(std::fabs(fovRatio - expFovRatio) < 1e-9 && std::fabs(vhRatio - 2.0) < 1e-9 &&
                   sf.baseLevel > base.baseLevel && base.baseLevel > sc.baseLevel &&
                   nearRatio > 0.3 && nearRatio < 0.55,
               "CameraView optics used by detail/LOD", msg);
        }
        // procedural detail is continuous & bounded
        {
            double pmin = 1.0, pmax = 0.0;
            for (int i = 0; i < 500; ++i) {
                double d = proceduralDetailWeight(fibPoint(i, 500, 0.4), planet.params().detailSeed);
                pmin = std::min(pmin, d); pmax = std::max(pmax, d);
            }
            double d1 = proceduralDetailWeight(geodeticToUnit(10, 20), 77), d2 = proceduralDetailWeight(geodeticToUnit(10, 20), 77);
            ck(pmin >= 0.0 && pmax <= 1.0 && d1 == d2 && pmax - pmin > 0.2, "procedural detail weight", "bounded [0,1], varies");
        }
        // buildVisibleTiles: full-sphere coverage when backface culling disabled
        {
            CameraView fc;
            fc.posEcef = Vec3(0, 0, 3.0e7);
            fc.forward = Vec3(0, 0, -1);
            DetailParams dpCov = dp;
            dpCov.cullBackfaces = false;
            dpCov.maxViewDistanceM = 1.0e9;
            dpCov.targetPixels = 1.0e9; // no refinement -> 6 root faces
            dpCov.maxTiles = 64;
            auto roots = planet.buildVisibleTiles(fc, dpCov);
            double areaSum = 0.0;
            for (const auto& k : roots) areaSum += computeTileBounds(k).areaM2;
            double sphere = 4.0 * PI * wgs84::R_mean * wgs84::R_mean;
            std::snprintf(msg, sizeof(msg), "%zu root tiles, area rel err %.2g", roots.size(), std::fabs(areaSum - sphere) / sphere);
            ck(roots.size() == 6 && std::fabs(areaSum - sphere) / sphere < 1e-6, "visible tiles cover sphere (L0)", msg);
            dpCov.targetPixels = 100.0; // refine to ~level 2-3
            dpCov.maxTiles = 4096;
            auto leaves = planet.buildVisibleTiles(fc, dpCov);
            auto leaves2 = planet.buildVisibleTiles(fc, dpCov);
            bool same = leaves.size() == leaves2.size();
            for (size_t i = 0; same && i < leaves.size(); ++i) same = leaves[i] == leaves2[i];
            double leafArea = 0.0;
            int maxLev = 0;
            std::set<std::tuple<int, int, int, int>> uniq;
            for (const auto& k : leaves) {
                leafArea += computeTileBounds(k).areaM2;
                maxLev = std::max<int>(maxLev, k.level);
                uniq.insert({k.face, k.level, k.ix, k.iy});
            }
            // no tile is an ancestor of another
            bool disjoint = true;
            for (const auto& k : leaves) {
                TileKey p = k;
                while (p.level > 1) {
                    p = tileParent(p);
                    if (uniq.count({p.face, p.level, p.ix, p.iy})) { disjoint = false; break; }
                }
            }
            std::snprintf(msg, sizeof(msg), "%zu leaf tiles, %zu unique, maxLevel %d, area rel err %.2g, det %d, disjoint %d",
                          leaves.size(), uniq.size(), maxLev, std::fabs(leafArea - sphere) / sphere, same, disjoint);
            ck(same && uniq.size() == leaves.size() && disjoint && maxLev >= 2 && maxLev <= dp.maxLevel &&
                   std::fabs(leafArea - sphere) / sphere < 1e-6,
               "adaptive visible tiles (partition+det)", msg);
            // closer camera refines further
            CameraView nearCam = fc;
            nearCam.posEcef = Vec3(0, 0, wgs84::R_mean + 2.0e6);
            nearCam.forward = Vec3(0, 0, -1);
            auto nearLeaves = planet.buildVisibleTiles(nearCam, dpCov);
            int nearMax = 0;
            for (const auto& k : nearLeaves) nearMax = std::max<int>(nearMax, k.level);
            std::snprintf(msg, sizeof(msg), "far maxLevel %d -> near maxLevel %d", maxLev, nearMax);
            ck(nearMax > maxLev, "closer camera refines LOD", msg);
        }
        // region tile selection
        {
            GeoRegion reg = makeGeoRegion(30.0, 40.0, 300000.0);
            CameraView rc;
            rc.posEcef = Vec3(0, 0, 3.0e7);
            rc.forward = Vec3(0, 0, -1);
            DetailParams rdp = dp;
            rdp.maxLevel = 12;
            auto ts = planet.selectTilesForRegion(reg, rc, rdp);
            auto ts2 = planet.selectTilesForRegion(reg, rc, rdp);
            bool same = ts.size() == ts2.size();
            for (size_t i = 0; same && i < ts.size(); ++i) same = ts[i] == ts2[i];
            double regAng = reg.radiusM / wgs84::R_mean;
            bool allCover = !ts.empty();
            int lev = ts.empty() ? -1 : ts[0].level;
            bool centerCovered = false;
            for (const auto& k : ts) {
                TileBounds tb = computeTileBounds(k);
                double ang = std::acos(std::max(-1.0, std::min(1.0, dot(tb.centerDir, reg.centerDir))));
                if (ang > tb.angularRadiusRad * 1.06 + regAng) allCover = false;
                if (k.level != lev) allCover = false;
                if (ang <= tb.angularRadiusRad + 1e-9) centerCovered = true;
            }
            std::snprintf(msg, sizeof(msg), "%zu tiles at level %d, region 300 km, center covered %d", ts.size(), lev,
                          centerCovered);
            ck(same && allCover && centerCovered && lev >= 3 && lev <= 12, "selectTilesForRegion", msg);
        }
    }

    // ================================================================ 5. INSOLATION / EBM / CLIMATE
    std::printf("\n=== 5. Insolation, EBM temperature, precipitation, biomes ===\n");
    {
        double decEq = planet.solarDeclinationRad(80) / wgs84::deg;
        double decSol = planet.solarDeclinationRad(172) / wgs84::deg;
        std::snprintf(msg, sizeof(msg), "dec(day80)=%.3f deg, dec(day172)=%.3f deg", decEq, decSol);
        ck(std::fabs(decEq) < 0.6 && std::fabs(decSol - 23.44) < 0.4, "solar declination (equinox/solstice)", msg);
        double raEq = planet.dailyMeanInsolationWm2(0, 80);
        ckRel(raEq, 436.8, 0.02, "TOA daily mean equator equinox", "W/m^2");
        // exact geometric symmetry on a circular orbit (eccentricity = 0); real orbital eccentricity breaks it by ~2%
        PlanetParams pcirc = pp;
        pcirc.eccentricity = 0.0;
        PlanetTerrain circ(pcirc);
        double maxAsym = 0.0, maxSeasonAsym = 0.0, maxAnnualAsym = 0.0;
        for (double lat = 0.0; lat <= 90.0; lat += 5.0) {
            maxAsym = std::max(maxAsym, std::fabs(circ.dailyMeanInsolationWm2(lat, 80) - circ.dailyMeanInsolationWm2(-lat, 80)));
            maxSeasonAsym = std::max(maxSeasonAsym,
                                     std::fabs(circ.dailyMeanInsolationWm2(lat, 172) - circ.dailyMeanInsolationWm2(-lat, 355)));
            double a1 = 0.0, a2 = 0.0;
            for (int d = 1; d <= 365; ++d) {
                a1 += circ.dailyMeanInsolationWm2(lat, d);
                a2 += circ.dailyMeanInsolationWm2(-lat, d);
            }
            maxAnnualAsym = std::max(maxAnnualAsym, std::fabs(a1 - a2) / 365.0);
        }
        // with real eccentricity the annual-mean inter-hemispheric difference is the physical orbital asymmetry (~2%)
        double orbAsym = 0.0;
        for (double lat = 0.0; lat <= 60.0; lat += 10.0) {
            double a1 = 0.0, a2 = 0.0;
            for (int d = 1; d <= 365; ++d) {
                a1 += planet.dailyMeanInsolationWm2(lat, d);
                a2 += planet.dailyMeanInsolationWm2(-lat, d);
            }
            orbAsym = std::max(orbAsym, std::fabs(a1 - a2) / 365.0);
        }
        std::snprintf(msg, sizeof(msg), "circular asym: eq %.2g, solstice %.2g, annual %.2g; real ecc annual asym %.2f W/m^2",
                      maxAsym, maxSeasonAsym, maxAnnualAsym, orbAsym);
        ck(maxAsym < 1e-9 && maxSeasonAsym < 0.3 && maxAnnualAsym < 1.0 && orbAsym > 1.0 && orbAsym < 15.0,
           "insolation latitude symmetry", msg);
        double polarNight = planet.dailyMeanInsolationWm2(85, 355);
        double polarDay = planet.dailyMeanInsolationWm2(85, 172);
        double globalMeanIns = 0.0, wIns = 0.0;
        for (double lat = -87.5; lat < 90; lat += 5.0) {
            for (int d = 1; d <= 365; d += 5) {
                double w = std::cos(lat * wgs84::deg);
                globalMeanIns += planet.dailyMeanInsolationWm2(lat, d) * w;
                wIns += w;
            }
        }
        globalMeanIns /= wIns;
        std::snprintf(msg, sizeof(msg), "85N Dec %.1f, Jun %.1f W/m^2; global annual mean %.1f W/m^2", polarNight, polarDay,
                      globalMeanIns);
        ck(polarNight == 0.0 && polarDay > 400.0 && globalMeanIns > 330.0 && globalMeanIns < 350.0, "polar day/night & global mean", msg);
        // EBM
        double gm = 0.0, wsum = 0.0;
        for (double lat = -87.5; lat < 90; lat += 5.0) {
            double w = std::cos(lat * wgs84::deg);
            gm += w * planet.ebmTemperatureK(lat, 180);
            wsum += w;
        }
        gm /= wsum;
        double Teq = planet.ebmTemperatureK(0, 90), Tpole = planet.ebmTemperatureK(88, 90);
        double amp60 = 0.0, ampEq = 0.0;
        for (int d = 1; d <= 365; ++d) {
            amp60 = std::max(amp60, planet.ebmTemperatureK(60, d));
            ampEq = std::max(ampEq, planet.ebmTemperatureK(0, d));
        }
        double min60 = 1e9, minEq = 1e9;
        for (int d = 1; d <= 365; ++d) {
            min60 = std::min(min60, planet.ebmTemperatureK(60, d));
            minEq = std::min(minEq, planet.ebmTemperatureK(0, d));
        }
        amp60 -= min60; ampEq -= minEq;
        std::snprintf(msg, sizeof(msg), "global mean %.2f C; eq %.2f C, 88N %.2f C; seasonal amp 60N %.1f K, eq %.1f K",
                      gm - 273.15, Teq - 273.15, Tpole - 273.15, amp60, ampEq);
        ck(gm > 287.0 && gm < 293.0 && Teq - Tpole > 18.0 && amp60 > 8.0 && amp60 > 2.0 * ampEq && ampEq < 6.0,
           "Budyko-Sellers EBM climate", msg);
        {
            int peakDay = 1, troughDay = 1;
            double peakT = -1e9, troughT = 1e9;
            for (int d = 1; d <= 365; ++d) {
                double t = planet.ebmTemperatureK(60, d);
                if (t > peakT) { peakT = t; peakDay = d; }
                if (t < troughT) { troughT = t; troughDay = d; }
            }
            std::snprintf(msg, sizeof(msg), "60N peak %.2f K at day %d (lag %d d), trough %.2f K at day %d", peakT, peakDay,
                          peakDay - 172, troughT, troughDay);
            ck(peakDay > 172 && peakDay < 275 && troughT < 273.15 && troughDay < 95 && peakT - troughT > 8.0,
               "EBM seasonal phase & thermal lag", msg);
        }
        // precipitation zonal structure
        auto zonalMeanPrecip = [&](double lat) {
            double s = 0.0;
            int n = 0;
            for (double lon = -180.0; lon < 180.0; lon += 15.0) {
                s += planet.annualPrecipitationMPerYr(geodeticToUnit(lat, lon));
                ++n;
            }
            return s / n;
        };
        double pEq = zonalMeanPrecip(0.0), pSub = zonalMeanPrecip(24.0), pMid = zonalMeanPrecip(48.0), pPol = zonalMeanPrecip(80.0);
        double pGlobal = 0.0, pwsum = 0.0;

        for (double lat = -82.5; lat < 90; lat += 15.0) {
            for (double lon = -172.5; lon < 180; lon += 15.0) {
                double w = std::cos(lat * wgs84::deg);
                pGlobal += w * planet.annualPrecipitationMPerYr(geodeticToUnit(lat, lon));
                pwsum += w;

            }
        }
        pGlobal /= pwsum;
        std::snprintf(msg, sizeof(msg), "P eq %.2f, 24deg %.2f, 48deg %.2f, 80deg %.2f; global %.2f m/yr", pEq, pSub, pMid, pPol,
                      pGlobal);
        ck(pEq > 2.0 * pSub && pMid > pSub && pEq > pMid && pGlobal > 0.75 && pGlobal < 1.5 && pPol < pMid,
           "zonal precipitation structure (ITCZ/storm tracks)", msg);
        // open-water evaporation (Priestley-Taylor) zonal sanity
        {
            double eEq = 0.0, eMid = 0.0, ePol = 0.0;
            for (double lon = -180.0; lon < 180.0; lon += 30.0) {
                eEq += planet.openWaterEvaporationMPerYr(geodeticToUnit(0.0, lon));
                eMid += planet.openWaterEvaporationMPerYr(geodeticToUnit(45.0, lon));
                ePol += planet.openWaterEvaporationMPerYr(geodeticToUnit(75.0, lon));
            }
            eEq /= 12.0; eMid /= 12.0; ePol /= 12.0;
            std::snprintf(msg, sizeof(msg), "evaporation: eq %.2f, 45N %.2f, 75N %.2f m/yr", eEq, eMid, ePol);
            ck(eEq > 1.2 && eEq < 3.2 && eEq > eMid && eMid > ePol && ePol > 0.0, "open-water evaporation (Priestley-Taylor)", msg);
        }
        // monthly consistency
        bool monthlyOk = true;
        double maxMonthlyErr = 0.0;
        for (int i = 0; i < 12; ++i) {
            Vec3 u = fibPoint(i + 3, 20, 0.2);
            ClimateSummary cs = planet.climateSummary(u);
            double sumP = 0.0, sumT = 0.0;
            for (int m = 0; m < 12; ++m) { sumP += cs.monthlyPrecipMm[m]; sumT += cs.monthlyTempC[m]; }
            maxMonthlyErr = std::max(maxMonthlyErr, std::fabs(sumP - cs.annualPrecipM * 1000.0));
            if (std::fabs(sumT / 12.0 + 273.15 - cs.annualTempK) > 1e-9) monthlyOk = false;
            if (cs.petAnnualM <= 0.0 || cs.aridityIndex <= 0.0) monthlyOk = false;
        }
        std::snprintf(msg, sizeof(msg), "max monthly precip sum err %.2g mm", maxMonthlyErr);
        ck(monthlyOk && maxMonthlyErr < 1e-6, "climateSummary monthly consistency", msg);
        // Koppen synthetic unit cases
        double T[12], P[12];
        fill12(T, 26.0); fill12(P, 8.0);
        ck(synthKoppen(T, P, 25.0) == KoppenClimate::BWh, "Koppen hot desert (BWh)", "T=26C, P=96mm");
        fill12(T, 26.0); fill12(P, 200.0);
        ck(synthKoppen(T, P, 0.0) == KoppenClimate::Af, "Koppen tropical rainforest (Af)", "T=26C, P=2400mm");
        double Taw[12] = {24, 25, 26, 27, 28, 29, 29, 28, 27, 26, 25, 24};
        double Paw[12] = {250, 240, 200, 100, 40, 15, 10, 12, 30, 120, 220, 260};
        ck(synthKoppen(Taw, Paw, 10.0) == KoppenClimate::Aw, "Koppen tropical savanna (Aw)", "dry winter");
        double Pam[12] = {300, 300, 280, 200, 120, 60, 50, 60, 120, 250, 300, 310};
        ck(synthKoppen(Taw, Pam, 10.0) == KoppenClimate::Am, "Koppen tropical monsoon (Am)", "Pmin=50, Pann=2350");
        double Tet[12] = {-30, -28, -22, -12, -2, 4, 8, 6, 1, -8, -18, -26};
        fill12(P, 40.0);
        ck(synthKoppen(Tet, P, 70.0) == KoppenClimate::ET, "Koppen tundra (ET)", "Tmax=8C");
        double Tef[12]; fill12(Tef, -18.0);
        ck(synthKoppen(Tef, P, 80.0) == KoppenClimate::EF, "Koppen ice cap (EF)", "Tmax=-18C");
        double Tcfb[12] = {4, 5, 7, 9, 12, 15, 17, 16, 13, 10, 7, 5};
        fill12(P, 75.0);
        ck(synthKoppen(Tcfb, P, 50.0) == KoppenClimate::Cfb, "Koppen oceanic (Cfb)", "T 4..17C, P 900mm");
        double Tcsa[12] = {9, 10, 12, 15, 19, 24, 27, 27, 23, 18, 13, 10};
        double Pcsa[12] = {90, 80, 70, 25, 15, 10, 5, 8, 20, 60, 90, 95};
        ck(synthKoppen(Tcsa, Pcsa, 35.0) == KoppenClimate::Csa, "Koppen Mediterranean (Csa)", "dry summer, wet winter");
        double Tdfc[12] = {-25, -22, -15, -5, 3, 10, 14, 12, 6, -2, -12, -20};
        fill12(P, 50.0);
        ck(synthKoppen(Tdfc, P, 60.0) == KoppenClimate::Dfc, "Koppen subarctic (Dfc)", "Tmin=-25C, Tmax=14C");
        double Tdfb[12] = {-20, -16, -8, 1, 9, 15, 19, 17, 11, 4, -6, -15};
        fill12(P, 60.0);
        ck(synthKoppen(Tdfb, P, 55.0) == KoppenClimate::Dfb, "Koppen humid continental (Dfb)", "4 months >=10C");
        double Tbsk[12]; fill12(Tbsk, 12.0); fill12(P, 25.0);
        ck(synthKoppen(Tbsk, P, 40.0) == KoppenClimate::BSk, "Koppen cold steppe (BSk)", "P=300mm, T=12C");
        // Peel et al. (2007) Table 1 regression tests (exact dry-month & d-letter rules)
        {
            // Csa counterexample: precip {80,70,60,35,10,45,15,20,50,90,100,95} mm at 35N with Tcsa
            // (driest summer month = 10 mm < 40 mm and < 100/3 mm wettest winter => s, not f)
            double Pcsa2[12] = {80, 70, 60, 35, 10, 45, 15, 20, 50, 90, 100, 95};
            KoppenClimate k = synthKoppen(Tcsa, Pcsa2, 35.0);
            std::snprintf(msg, sizeof(msg), "driest summer 10 mm vs wettest winter 100 mm -> %s", koppenCode(k));
            ck(k == KoppenClimate::Csa, "Koppen Csa wet-June counterexample", msg);
            // Dw case (winter dry): Tdfb at 55N with dry winter, wet summer -> Dwb
            double Pdwb[12] = {5, 5, 5, 30, 80, 100, 120, 100, 60, 10, 5, 5};
            k = synthKoppen(Tdfb, Pdwb, 55.0);
            std::snprintf(msg, sizeof(msg), "driest winter 5 mm < 1/10 wettest summer 120 mm -> %s", koppenCode(k));
            ck(k == KoppenClimate::Dwb, "Koppen Dwb winter-dry", msg);
            // D climates with T_cold = -45 C: d replaces a/b/c (old code returned Dsa/Dwa/Dfa)
            double Tdfd[12] = {-45, -42, -35, -20, -5, 5, 15, 24, 23, 10, -12, -30}; // Tmax 24 (a)
            double Tdfdb[12] = {-45, -42, -35, -20, -5, 11, 13, 19, 15, 10, -10, -30}; // Tmax 19, 5 warm months (b)
            double Pdsd[12] = {60, 70, 50, 30, 10, 15, 5, 8, 20, 60, 80, 70};
            double Pdwd[12] = {2, 2, 2, 100, 100, 100, 100, 100, 100, 2, 2, 2};
            double Pdfd[12]; fill12(Pdfd, 50.0);
            KoppenClimate ksd = synthKoppen(Tdfd, Pdsd, 60.0);
            KoppenClimate kwd = synthKoppen(Tdfd, Pdwd, 60.0);
            KoppenClimate kfd = synthKoppen(Tdfd, Pdfd, 60.0);
            KoppenClimate kdb = synthKoppen(Tdfdb, Pdfd, 60.0);
            KoppenClimate ksdb = synthKoppen(Tdfdb, Pdsd, 60.0);
            KoppenClimate kwdb = synthKoppen(Tdfdb, Pdwd, 60.0);
            // Same seasonality with T_cold = -30 C (> -38) must use a/b/c, not d.
            double TdnoD[12] = {-30, -27, -20, -8, 0, 6, 13, 19, 21, 6, -8, -20};
            KoppenClimate ksc = synthKoppen(TdnoD, Pdsd, 60.0);
            std::snprintf(msg, sizeof(msg),
                          "Tmin -45: Dsd=%s Dwd=%s Dfd=%s Dsd_b=%s Dwd_b=%s Dfd_b=%s; Tmin -30 -> %s",
                          koppenCode(ksd), koppenCode(kwd), koppenCode(kfd), koppenCode(ksdb),
                          koppenCode(kwdb), koppenCode(kdb), koppenCode(ksc));
            ck(ksd == KoppenClimate::Dsd && kwd == KoppenClimate::Dwd && kfd == KoppenClimate::Dfd &&
                   ksdb == KoppenClimate::Dsd && kwdb == KoppenClimate::Dwd && kdb == KoppenClimate::Dfd &&
                   ksc == KoppenClimate::Dsc,
               "Koppen D d-letter (Dsd/Dwd/Dfd)", msg);
        }
        // Peel et al. (2007) round-2 regressions: C/D 0 C boundary, both-dry tie-break, B before E
        {
            // Peel C: T_hot > 10 C & 0 < T_cold < 18 C; D: T_hot > 10 C & T_cold <= 0 C.
            // (The -3 C / 18 C C/D boundary is Kottek et al. 2006, not Peel 2007.)
            double P60[12]; fill12(P60, 60.0);
            double Td_m1[12] = {-1, 1, 4, 8, 12, 15, 17, 16, 13, 9, 4, 0}; // Tmin = -1 -> Dfb
            double Td_0[12]  = {0, 1, 4, 8, 12, 15, 17, 16, 13, 9, 4, 0};  // Tmin = 0 (Peel D: <= 0)
            double Tc_p05[12] = {0.5, 1, 4, 8, 12, 15, 17, 16, 13, 9, 4, 1}; // Tmin = +0.5 -> Cfb
            KoppenClimate kd_m1 = synthKoppen(Td_m1, P60, 50.0);
            KoppenClimate kd_0 = synthKoppen(Td_0, P60, 50.0);
            KoppenClimate kc_p05 = synthKoppen(Tc_p05, P60, 50.0);
            double T10[12]; fill12(T10, 10.0);
            double P100[12]; fill12(P100, 100.0);
            KoppenClimate k10 = synthKoppen(T10, P100, 50.0); // T_hot = 10 -> E (ET)
            std::snprintf(msg, sizeof(msg), "Tmin -1 -> %s, Tmin 0 -> %s, Tmin +0.5 -> %s, Thot 10 -> %s",
                          koppenCode(kd_m1), koppenCode(kd_0), koppenCode(kc_p05), koppenCode(k10));
            ck(kd_m1 == KoppenClimate::Dfb && kd_0 == KoppenClimate::Dfb && kc_p05 == KoppenClimate::Cfb &&
                   k10 == KoppenClimate::ET,
               "Koppen Peel C/D 0C boundary", msg);

            // Both-dry-season tie-break (Peel sec. 2 p. 1638): w if pSummer > pWinter, else s.
            double Pboth[12] = {60, 30, 20, 40, 10, 20, 100, 80, 60, 5, 40, 50}; // sum 515, summer 310 > winter 205
            KoppenClimate kcw = synthKoppen(Tcfb, Pboth, 50.0);
            double Tsh[12], Psh[12];
            for (int m = 0; m < 12; ++m) {
                Tsh[m] = Tcfb[(m + 6) % 12];
                Psh[m] = Pboth[(m + 6) % 12];
            }
            KoppenClimate kcw_sh = synthKoppen(Tsh, Psh, -50.0); // SH mirror -> Cwb
            double Ps[12] = {90, 90, 60, 40, 10, 20, 60, 50, 30, 5, 60, 70}; // both dry, summer 210 <= winter 375
            KoppenClimate kcs = synthKoppen(Tcfb, Ps, 50.0);
            double Td_both[12] = {-10, -8, -4, 0, 5, 10, 14, 13, 9, 4, -2, -8}; // D, 3 warm months -> c
            KoppenClimate kdw = synthKoppen(Td_both, Pboth, 50.0); // both dry, summer > winter -> Dwc
            std::snprintf(msg, sizeof(msg), "both-dry: NH summer>winter -> %s, SH mirror -> %s, summer<=winter -> %s, D -> %s",
                          koppenCode(kcw), koppenCode(kcw_sh), koppenCode(kcs), koppenCode(kdw));
            ck(kcw == KoppenClimate::Cwb && kcw_sh == KoppenClimate::Cwb && kcs == KoppenClimate::Csb &&
                   kdw == KoppenClimate::Dwc,
               "Koppen both-dry tie-break", msg);

            // B climates must be identified before E (Peel p. 1638): this ET-looking climate is BSk.
            double TbskE[12] = {-12, -11, -8, -2, 3, 8, 7, 5, 1, -4, -9, -11};
            double PbskE[12] = {10, 10, 10, 10, 20, 30, 40, 30, 10, 10, 10, 10};
            KoppenClimate kb = synthKoppen(TbskE, PbskE, 45.0);
            // control: same temperature, much wetter -> not B, T_hot 8 -> ET
            double Pwet[12]; fill12(Pwet, 200.0);
            KoppenClimate kE = synthKoppen(TbskE, Pwet, 45.0);
            std::snprintf(msg, sizeof(msg), "Thot=8, MAT=-2.75, MAP=200, summer 70%% -> %s; MAP=2400 -> %s",
                          koppenCode(kb), koppenCode(kE));
            ck(kb == KoppenClimate::BSk && kE == KoppenClimate::ET, "Koppen B tested before E", msg);
        }
        // global biome distribution
        {
            std::map<std::string, int> codeCount;
            std::map<std::string, int> biomeCount;
            int oceanCells = 0, totalCells = 0;
            int eqWet = 0, eqTotal = 0, aridTot = 0, aridMid = 0, polarCold = 0, polarTotal = 0;
            for (double lat = -82.5; lat < 90; lat += 15.0) {
                for (double lon = -172.5; lon < 180; lon += 15.0) {
                    Vec3 u = geodeticToUnit(lat, lon);
                    ClimateSummary cs = planet.climateSummary(u);
                    codeCount[koppenCode(cs.koppen)]++;
                    biomeCount[biomeName(cs.biome)]++;
                    ++totalCells;
                    if (cs.biome == Biome::Ocean || cs.biome == Biome::SeaIce) ++oceanCells;
                    if (std::fabs(lat) < 12.0) { ++eqTotal; if (cs.annualPrecipM > 1.4) ++eqWet; }
                    if (cs.elevationM >= 0.0 && (cs.koppen == KoppenClimate::BWh || cs.koppen == KoppenClimate::BWk ||
                                                 cs.koppen == KoppenClimate::BSh || cs.koppen == KoppenClimate::BSk)) {
                        ++aridTot;
                        if (std::fabs(lat) > 10.0 && std::fabs(lat) < 45.0) ++aridMid;
                    }
                    if (std::fabs(lat) > 70.0) {
                        ++polarTotal;
                        if (cs.koppen == KoppenClimate::ET || cs.koppen == KoppenClimate::EF ||
                            cs.biome == Biome::SeaIce)
                            ++polarCold;
                    }
                }
            }
            std::string list;
            for (auto& kv : codeCount) list += kv.first + ":" + std::to_string(kv.second) + " ";
            std::printf("[planet] Koppen cells: %s\n", list.c_str());
            std::string blist;
            for (auto& kv : biomeCount) blist += kv.first + ":" + std::to_string(kv.second) + " ";
            std::printf("[planet] biome cells: %s\n", blist.c_str());
            double oceanBiomeFrac = static_cast<double>(oceanCells) / totalCells;
            std::snprintf(msg, sizeof(msg), "distinct Koppen %zu, biomes %zu, ocean biome frac %.3f, eq wet %.2f, arid mid-lat %.2f (%d/%d), polar cold %.2f",
                          codeCount.size(), biomeCount.size(), oceanBiomeFrac, static_cast<double>(eqWet) / eqTotal,
                          static_cast<double>(aridMid) / std::max(1, aridTot), aridMid, aridTot,
                          static_cast<double>(polarCold) / polarTotal);
            ck(codeCount.size() >= 10 && biomeCount.size() >= 6 && oceanBiomeFrac > 0.6 && oceanBiomeFrac < 0.85 &&
                   eqWet >= eqTotal * 0.85 && aridTot >= 8 && aridMid >= aridTot * 0.7 && polarCold >= polarTotal * 0.9,
               "global Koppen/biome distribution", msg);
        }
    }

    // ================================================================ 6. SOIL
    std::printf("\n=== 6. Soil texture & hydraulic properties ===\n");
    {
        ck(classifySoilTexture(0.92, 0.03, 0.05) == SoilTexture::Sand, "USDA Sand", "92/3/5");
        ck(classifySoilTexture(0.80, 0.06, 0.14) == SoilTexture::LoamySand, "USDA LoamySand", "80/6/14");
        ck(classifySoilTexture(0.65, 0.10, 0.25) == SoilTexture::SandyLoam, "USDA SandyLoam", "65/10/25");
        ck(classifySoilTexture(0.40, 0.20, 0.40) == SoilTexture::Loam, "USDA Loam", "40/20/40");
        ck(classifySoilTexture(0.20, 0.15, 0.65) == SoilTexture::SiltLoam, "USDA SiltLoam", "20/15/65");
        ck(classifySoilTexture(0.05, 0.05, 0.90) == SoilTexture::Silt, "USDA Silt", "5/5/90");
        ck(classifySoilTexture(0.20, 0.55, 0.25) == SoilTexture::Clay, "USDA Clay", "20/55/25");
        ck(classifySoilTexture(0.05, 0.45, 0.50) == SoilTexture::SiltyClay, "USDA SiltyClay", "5/45/50");
        ck(classifySoilTexture(0.50, 0.38, 0.12) == SoilTexture::SandyClay, "USDA SandyClay", "50/38/12");
        ck(classifySoilTexture(0.35, 0.32, 0.33) == SoilTexture::ClayLoam, "USDA ClayLoam", "35/32/33");
        ck(classifySoilTexture(0.60, 0.28, 0.12) == SoilTexture::SandyClayLoam, "USDA SandyClayLoam", "60/28/12");
        ck(classifySoilTexture(0.10, 0.32, 0.58) == SoilTexture::SiltyClayLoam, "USDA SiltyClayLoam", "10/32/58");
        // USDA exact-boundary regressions (critic round 1)
        ck(classifySoilTexture(0.60, 0.22, 0.18) == SoilTexture::SandyClayLoam,
           "USDA SandyClayLoam interior", "sand 60 clay 22 silt 18");
        ck(classifySoilTexture(0.30, 0.36, 0.34) == SoilTexture::ClayLoam,
           "USDA ClayLoam interior", "sand 30 clay 36 silt 34");
        ck(classifySoilTexture(0.35, 0.37, 0.28) == SoilTexture::ClayLoam &&
               classifySoilTexture(0.10, 0.37, 0.53) == SoilTexture::SiltyClayLoam &&
               classifySoilTexture(0.50, 0.37, 0.13) == SoilTexture::SandyClay,
           "USDA clay 35-40 subclasses", "ClayLoam/SiltyClayLoam/SandyClay");
        ck(classifySoilTexture(0.3515625, 0.390625, 0.2578125) == SoilTexture::ClayLoam &&
               classifySoilTexture(0.34375, 0.40625, 0.25) == SoilTexture::Clay &&
               classifySoilTexture(0.34375, 0.40625, 0.25) != SoilTexture::SiltyClay,
           "USDA clay 40% threshold (ClayLoam->Clay)", "clay 39.06% loam vs 40.625% clay");
        ck(classifySoilTexture(0.50, 0.34375, 0.15625) == SoilTexture::SandyClayLoam &&
               classifySoilTexture(0.50, 0.359375, 0.140625) == SoilTexture::SandyClay,
           "USDA clay 35% SandyClayLoam/SandyClay", "clay 34.375% vs 35.94% with sand 50%");
        ck(classifySoilTexture(0.50, 0.41, 0.09) == SoilTexture::SandyClay &&
               classifySoilTexture(0.10, 0.41, 0.49) == SoilTexture::SiltyClay &&
               classifySoilTexture(0.25, 0.45, 0.30) == SoilTexture::Clay,
           "USDA clay>=40 subclasses", "sand/silt 45%/40% splits");
        ck(classifySoilTexture(0.125, 0.0625, 0.8125) == SoilTexture::Silt &&
               classifySoilTexture(0.0625, 0.125, 0.8125) == SoilTexture::SiltLoam &&
               classifySoilTexture(0.125, 0.125, 0.75) == SoilTexture::SiltLoam &&
               classifySoilTexture(0.0625, 0.375, 0.5625) == SoilTexture::SiltyClayLoam &&
               classifySoilTexture(0.0625, 0.4375, 0.5) == SoilTexture::SiltyClay,
           "USDA Silt/SiltyClay boundaries", "clay<12% & silt>=80%; clay 12%/40% splits");
        SoilTextureParams sandP = soilTextureParams(SoilTexture::Sand);
        SoilTextureParams clayP = soilTextureParams(SoilTexture::Clay);
        std::snprintf(msg, sizeof(msg), "Ks sand %.3g, clay %.3g m/s; thetaS %.2f/%.2f", sandP.ksMps, clayP.ksMps, sandP.thetaS,
                      clayP.thetaS);
        ckRel(sandP.ksMps, 8.25e-5, 0.02, "Carsel-Parrish Ks Sand", "m/s");
        ckRel(clayP.ksMps, 5.556e-7, 0.02, "Carsel-Parrish Ks Clay", "m/s");
        ckRel(sandP.thetaS, 0.43, 1e-9, "Carsel-Parrish thetaS Sand");
        double fcSand = vanGenuchtenTheta(sandP, 3.367), wpSand = vanGenuchtenTheta(sandP, 153.0);
        double fcClay = vanGenuchtenTheta(clayP, 3.367), wpClay = vanGenuchtenTheta(clayP, 153.0);
        std::snprintf(msg, sizeof(msg), "Sand fc %.3f wp %.3f; Clay fc %.3f wp %.3f", fcSand, wpSand, fcClay, wpClay);
        ck(fcSand > wpSand && fcClay > wpClay && sandP.thetaR < wpSand && wpSand < fcSand && fcSand < sandP.thetaS &&
               clayP.thetaR < wpClay,
           "van Genuchten water retention", msg);
        // soil at planetary points
        SoilProperties s1 = planet.soilAt(geodeticToUnit(-3.0, -60.0)); // Amazon-ish wet tropics
        SoilProperties s2 = planet.soilAt(geodeticToUnit(23.0, 12.0));  // Sahara-ish
        std::snprintf(msg, sizeof(msg), "tropics: %s depth %.2f m OM %.3f pH %.2f; arid: %s depth %.2f m OM %.3f pH %.2f",
                      soilTextureName(s1.texture), s1.depthM, s1.organicMatterKgKg, s1.ph, soilTextureName(s2.texture),
                      s2.depthM, s2.organicMatterKgKg, s2.ph);
        ck(s1.fieldCapacity > s1.wiltingPoint && s1.wiltingPoint > 0.0 && s1.porosity > 0.3 && s1.porosity < 0.7 &&
               s1.organicMatterKgKg > s2.organicMatterKgKg && s1.depthM > s2.depthM && s1.ph < s2.ph,
           "soil pedogenesis (wet vs arid)", msg);
    }

    // ================================================================ 7. HYDROLOGY
    std::printf("\n=== 7. Hydrology (priority-flood + D8 + accumulation) ===\n");
    HeightGrid hg = makeLatLonGrid(64, 64, 30.0, 32.0, 10.0, 12.0);
    for (int iy = 0; iy < hg.ny; ++iy) {
        for (int ix = 0; ix < hg.nx; ++ix) {
            Vec3 u = geodeticToUnit(hg.latDegAt(iy), hg.lonDegAt(ix));
            double ramp = 2400.0 * (1.0 - (ix + 0.5) / hg.nx);
            double hills = 110.0 * fbm3D(u * 190.0, 777, 4) + 35.0 * ridgedMultifractal3D(u * 420.0, 778, 3);
            hg.at(ix, iy) = 300.0 + ramp + hills;
        }
    }
    HydrologyResult hyd;
    computeHydrology(hg, hyd);
    double maxRecvRelErr = 0.0;
    bool recvDown = true, slopeOk = true;
    for (size_t i = 0; i < hg.size(); ++i) {
        if (hyd.receiver[i] >= 0) {
            if (!(hyd.filledZ[hyd.receiver[i]] < hyd.filledZ[i])) recvDown = false;
            if (!(hyd.slope[i] > 0.0 && hyd.flowDistM[i] > 0.0)) slopeOk = false;
        }
        double local = hg.areaM2[i];
        for (int k = 0; k < static_cast<int>(hg.size()); ++k) {
            if (hyd.receiver[k] == static_cast<int>(i)) local += hyd.flowAccumM2[k];
        }
        maxRecvRelErr = std::max(maxRecvRelErr, std::fabs(local - hyd.flowAccumM2[i]) / hyd.flowAccumM2[i]);
    }
    int maxOrder = 0, outCount = 0;
    for (int i = 0; i < static_cast<int>(hg.size()); ++i) {
        maxOrder = std::max(maxOrder, hyd.strahlerOrder[i]);
        if (hyd.receiver[i] < 0) ++outCount;
    }
    double totalArea = hg.totalAreaM2();
    std::snprintf(msg, sizeof(msg), "allDrain %d, outlets %d, total outlet accum/total area = %.12f, max local err %.2g", hyd.allDrain,
                  outCount, hyd.outletAreaM2 / totalArea, maxRecvRelErr);
    ck(hyd.allDrain && recvDown && slopeOk && outCount == hyd.outletCount && rel(hyd.outletAreaM2, totalArea, 1e-12) &&
           maxRecvRelErr < 1e-12,
       "D8 drainage: downhill + water conservation", msg);
    std::snprintf(msg, sizeof(msg), "max Strahler order %d, max fill depth %.3f m, max slope %.4f", maxOrder, hyd.maxFillDepthM,
                  *std::max_element(hyd.slope.begin(), hyd.slope.end()));
    ck(maxOrder >= 3, "river network Strahler order >= 3", msg);
    {
        double runoff = 0.45; // m/yr
        double qOut = 0.0, qSum = 0.0;
        for (int i = 0; i < static_cast<int>(hg.size()); ++i) {
            double q = riverDischargeM3PerYr(hyd, i, runoff);
            qSum += q;
            if (hyd.receiver[i] < 0) qOut += q;
        }
        std::snprintf(msg, sizeof(msg), "outlet discharge %.4g m^3/yr; sum all cells %.4g", qOut, qSum);
        ck(rel(qOut, totalArea * runoff, 1e-12) && qOut < qSum, "river discharge routing (Q=A*runoff)", msg);
    }
    // pit filling test
    {
        HeightGrid pg = makeLatLonGrid(21, 21, 40.0, 40.2, 5.0, 5.2);
        for (int iy = 0; iy < pg.ny; ++iy)
            for (int ix = 0; ix < pg.nx; ++ix)
                pg.at(ix, iy) = 100.0 + 15.0 * ix + 12.0 * iy;
        pg.at(10, 10) = 20.0; // deep pit
        HydrologyResult ph;
        computeHydrology(pg, ph);
        double expectFill = ph.filledZ[10 * 21 + 10] - 20.0;
        std::snprintf(msg, sizeof(msg), "pit fill depth %.2f m (expected %.2f), allDrain %d", ph.fillDepth[10 * 21 + 10], expectFill,
                      ph.allDrain);
        ck(ph.allDrain && ph.fillDepth[10 * 21 + 10] > 100.0 && rel(ph.fillDepth[10 * 21 + 10], expectFill, 1e-6) &&
               ph.receiver[10 * 21 + 10] >= 0,
           "priority-flood fills depression", msg);
        double fillVol = 0.0;
        for (size_t i = 0; i < pg.size(); ++i) fillVol += ph.fillDepth[i] * pg.areaM2[i];
        ck(fillVol > 0.0 && rel(fillVol, expectFill * pg.areaM2[10 * 21 + 10], 0.05), "fill volume tracked", "ok");
    }

    // ================================================================ 8. EROSION
    std::printf("\n=== 8. Erosion: stream power, thermal, droplets ===\n");
    {
        // --- fluvial stream-power erosion loop ---
        HeightGrid g = hg;
        HeightGrid orig = g;
        ErosionParams ep;
        ep.streamPowerK = 5.0e-6;
        ep.m = 0.5; ep.n = 1.0;
        ep.hillslopeDiffusivityM2PerYr = 0.0;
        ep.talusPasses = 0;
        ep.transportCapacityCoeff = 4.0;
        ep.maxIncisionFraction = 0.5;
        ErosionStats total;
        HeightGrid cur = g;
        for (int step = 0; step < 6; ++step) {
            HydrologyResult hr;
            computeHydrology(cur, hr);
            fluvialErosionStep(cur, hr, ep, 250.0, total);
        }
        finalizeErosionStats(orig, cur, total);
        double dV = total.finalVolumeM3 - total.initialVolumeM3;
        double balErr = std::fabs(dV + total.erodedVolumeM3 - total.depositedVolumeM3);
        double sumErr = std::fabs(total.erodedVolumeM3 - total.depositedVolumeM3 - total.exportedVolumeM3);
        int nInc = 0, nDep = 0;
        for (size_t i = 0; i < orig.z.size(); ++i) {
            double dz = cur.z[i] - orig.z[i];
            if (dz < -0.01) ++nInc;
            if (dz > 0.01) ++nDep;
        }
        std::snprintf(msg, sizeof(msg), "eroded %.4g, deposited %.4g, exported %.4g m^3; rms dz %.2f m; inc %d dep %d cells",
                      total.erodedVolumeM3, total.depositedVolumeM3, total.exportedVolumeM3, total.rmsElevationChangeM, nInc, nDep);
        ck(total.erodedVolumeM3 > 0 && total.depositedVolumeM3 > 0 && total.exportedVolumeM3 > 0 && nInc > 50 && nDep > 10,
           "fluvial erosion active (incision+deposition)", msg);
        std::snprintf(msg, sizeof(msg), "|dV + eroded - deposited| = %.3g m^3; |eroded-dep-exported| = %.3g m^3", balErr, sumErr);
        ck(balErr < 1e-6 * total.erodedVolumeM3 + 1e-3 && sumErr < 1e-6 * total.erodedVolumeM3 + 1e-3,
           "fluvial mass balance (erosion=dep+export)", msg);
        // channels incise faster than hillslopes
        {
            HydrologyResult hr;
            computeHydrology(orig, hr);
            std::vector<size_t> ids(hg.size());
            std::iota(ids.begin(), ids.end(), 0);
            std::sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return hr.flowAccumM2[a] > hr.flowAccumM2[b]; });
            size_t topN = ids.size() / 10, botStart = ids.size() - topN;
            double top = 0, bot = 0, topA = 0, botA = 0;
            for (size_t k = 0; k < topN; ++k) {
                top += std::fabs(cur.z[ids[k]] - orig.z[ids[k]]);
                topA += hr.flowAccumM2[ids[k]];
            }
            for (size_t k = botStart; k < ids.size(); ++k) {
                bot += std::fabs(cur.z[ids[k]] - orig.z[ids[k]]);
                botA += hr.flowAccumM2[ids[k]];
            }
            std::snprintf(msg, sizeof(msg), "top-decile accum mean |dz| %.2f m (A~%.2g m^2) vs bottom %.3f m (A~%.2g m^2)", top / topN,
                          topA / topN, bot / topN, botA / topN);
            ck(top / topN > 2.0 * bot / topN, "channel incision > hillslope change", msg);
        }
        // --- thermal erosion: talus + diffusion conserve volume ---
        HeightGrid tg = makeLatLonGrid(32, 32, 10.0, 10.5, 20.0, 20.5);
        for (int iy = 0; iy < tg.ny; ++iy)
            for (int ix = 0; ix < tg.nx; ++ix) {
                double r2 = (ix - 15.5) * (ix - 15.5) + (iy - 15.5) * (iy - 15.5);
                tg.at(ix, iy) = 200.0 + 3000.0 * std::exp(-r2 / 0.8) + 25.0 * std::sin(ix * 1.3 + iy * 0.7);
            }
        auto maxSlopeOf = [&](const HeightGrid& g) {
            double ms = 0.0;
            for (int iy = 0; iy < g.ny; ++iy) {
                double dlatRad = (g.latMaxDeg - g.latMinDeg) / g.ny * wgs84::deg;
                double dlonRad = (g.lonMaxDeg - g.lonMinDeg) / g.nx * wgs84::deg;
                double dx = normalRadiusM(g.latDegAt(iy)) * std::cos(g.latDegAt(iy) * wgs84::deg) * dlonRad;
                double dy = meridionalRadiusM(g.latDegAt(iy)) * dlatRad;
                for (int ix = 0; ix < g.nx; ++ix) {
                    for (int k = 0; k < 8; ++k) {
                        static const int ddx[8] = {1, -1, 0, 0, 1, 1, -1, -1};
                        static const int ddy[8] = {0, 0, 1, -1, 1, -1, 1, -1};
                        int xx = ix + ddx[k], yy = iy + ddy[k];
                        if (xx < 0 || yy < 0 || xx >= g.nx || yy >= g.ny) continue;
                        double dist = (ddx[k] == 0) ? dy : (ddy[k] == 0 ? dx : std::sqrt(dx * dx + dy * dy));
                        ms = std::max(ms, (g.at(ix, iy) - g.at(xx, yy)) / dist);
                    }
                }
            }
            return ms;
        };
        HeightGrid t0g = tg;
        double slopeBefore = maxSlopeOf(tg);
        ErosionParams tp;
        tp.hillslopeDiffusivityM2PerYr = 0.0;
        tp.talusPasses = 8;
        tp.talusRelaxRate = 0.5;
        ErosionStats ts;
        for (int it = 0; it < 30; ++it) thermalErosionStep(tg, tp, 1.0, ts);
        finalizeErosionStats(t0g, tg, ts);
        double slopeAfter = maxSlopeOf(tg);
        double volErr = std::fabs(ts.finalVolumeM3 - ts.initialVolumeM3);
        std::snprintf(msg, sizeof(msg), "slope %.3f -> %.3f (talus %.3f), redistributed %.3g m^3, |dV| %.3g m^3", slopeBefore, slopeAfter,
                      tp.talusSlope, ts.thermalRedistributedVolumeM3, volErr);
        ck(slopeBefore > 0.8 && slopeAfter <= tp.talusSlope * 1.03 && ts.thermalRedistributedVolumeM3 > 1.0e7 &&
               volErr < 1e-9 * std::fabs(ts.initialVolumeM3 + 1e7),
           "thermal talus relaxation conserves volume", msg);
        // diffusion smoothing with volume conservation
        HeightGrid dg = t0g, dg0 = t0g;
        ErosionParams dp2;
        dp2.hillslopeDiffusivityM2PerYr = 200.0;
        dp2.talusPasses = 0;
        ErosionStats ds;
        for (int it = 0; it < 5; ++it) thermalErosionStep(dg, dp2, 2000.0, ds);
        finalizeErosionStats(dg0, dg, ds);
        double roughBefore = 0.0, roughAfter = 0.0;
        for (int iy = 0; iy < dg.ny; ++iy)
            for (int ix = 0; ix + 1 < dg.nx; ++ix) {
                roughBefore += (dg0.at(ix + 1, iy) - dg0.at(ix, iy)) * (dg0.at(ix + 1, iy) - dg0.at(ix, iy));
                roughAfter += (dg.at(ix + 1, iy) - dg.at(ix, iy)) * (dg.at(ix + 1, iy) - dg.at(ix, iy));
            }
        double dvol = std::fabs(ds.finalVolumeM3 - ds.initialVolumeM3);
        std::snprintf(msg, sizeof(msg), "diffusion roughness %.3g -> %.3g; |dV| %.3g m^3; redistributed %.3g m^3", roughBefore, roughAfter,
                      dvol, ds.thermalRedistributedVolumeM3);
        ck(roughAfter < roughBefore && dvol < 1e-9 * std::fabs(ds.initialVolumeM3 + 1e9) && ds.thermalRedistributedVolumeM3 > 0.0,
           "hillslope diffusion smooths & conserves", msg);
    }
    // --- droplet hydraulic erosion ---
    {
        HeightGrid gg = makeLatLonGrid(48, 48, 20.0, 21.0, 30.0, 31.0);
        for (int iy = 0; iy < gg.ny; ++iy)
            for (int ix = 0; ix < gg.nx; ++ix) {
                Vec3 u = geodeticToUnit(gg.latDegAt(iy), gg.lonDegAt(ix));
                gg.at(ix, iy) = 500.0 + 900.0 * (1.0 - (ix + 0.5) / gg.nx) + 45.0 * fbm3D(u * 260.0, 4242, 4);
            }
        HeightGrid g0 = gg, g1 = gg;
        ErosionStats s0, s1;
        hydraulicDropletErosion(g0, 2000, 0xC0FFEEULL, 0.002, 0.3, 0.8, 0.01, 4.0, &s0);
        finalizeErosionStats(gg, g0, s0);
        hydraulicDropletErosion(g1, 2000, 0xC0FFEEULL, 0.002, 0.3, 0.8, 0.01, 4.0, &s1);
        double maxDiff = 0.0;
        for (size_t i = 0; i < g0.z.size(); ++i) maxDiff = std::max(maxDiff, std::fabs(g0.z[i] - g1.z[i]));
        double dV = s0.finalVolumeM3 - s0.initialVolumeM3;
        double bal = std::fabs(dV + s0.erodedVolumeM3 - s0.depositedVolumeM3);
        double carry = std::fabs(s0.erodedVolumeM3 - s0.depositedVolumeM3 - s0.exportedVolumeM3);
        std::snprintf(msg, sizeof(msg), "eroded %.4g, deposited %.4g, exported %.4g m^3; rms %.3f m; det diff %.2g", s0.erodedVolumeM3,
                      s0.depositedVolumeM3, s0.exportedVolumeM3, s0.rmsElevationChangeM, maxDiff);
        ck(s0.erodedVolumeM3 > 0 && s0.depositedVolumeM3 > 0 && s0.exportedVolumeM3 >= 0 && s0.rmsElevationChangeM > 1e-4 &&
               maxDiff == 0.0,
           "droplet hydraulic erosion (deterministic)", msg);
        std::snprintf(msg, sizeof(msg), "|dV + eroded - deposited| = %.3g, |eroded-dep-exported| = %.3g m^3", bal, carry);
        ck(bal < 1e-8 * s0.erodedVolumeM3 + 1e-6 && carry < 1e-8 * s0.erodedVolumeM3 + 1e-6, "droplet mass balance", msg);
    }
    // --- planet patch extraction + coupled erosion ---
    {
        // find a land cell with strong relief on a 15 deg grid
        double bestRelief = -1.0, bestLat = 0.0, bestLon = 0.0;
        for (double lat = -60.0; lat <= 70.0; lat += 10.0) {
            for (double lon = -180.0; lon < 180.0; lon += 20.0) {
                double e0 = planet.elevationM(lat, lon);
                if (e0 < 300.0 || e0 > 3500.0) continue;
                double rel = 0.0;
                for (double d = 0.5; d <= 1.0; d += 0.25) {
                    rel = std::max({rel, std::fabs(planet.elevationM(lat + d, lon) - e0), std::fabs(planet.elevationM(lat - d, lon) - e0),
                                    std::fabs(planet.elevationM(lat, lon + d) - e0), std::fabs(planet.elevationM(lat, lon - d) - e0)});
                }
                if (rel > bestRelief) { bestRelief = rel; bestLat = lat; bestLon = lon; }
            }
        }
        GeoBounds pb{bestLat - 0.4, bestLat + 0.4, bestLon - 0.4, bestLon + 0.4};
        HeightGrid patch = planet.extractPatch(pb, 40, 40);
        double maxSampleErr = 0.0;
        for (int iy = 0; iy < patch.ny; iy += 5)
            for (int ix = 0; ix < patch.nx; ix += 5)
                maxSampleErr = std::max(maxSampleErr, std::fabs(patch.at(ix, iy) - planet.elevationM(patch.latDegAt(iy), patch.lonDegAt(ix))));
        std::snprintf(msg, sizeof(msg), "patch at (%.1f,%.1f) relief %.0f m, max sample err %.2g m, area %.4g km^2", bestLat, bestLon,
                      bestRelief, maxSampleErr, patch.totalAreaM2() * 1e-6);
        ck(maxSampleErr < 1e-9 && patch.totalAreaM2() > 0.0 && rel(patch.totalAreaM2(),
               geodesicCellAreaM2(pb.latMinDeg, pb.latMaxDeg, pb.lonMinDeg, pb.lonMaxDeg), 1e-6),
           "extractPatch matches point sampling", msg);
        HeightGrid p0 = patch;
        ErosionParams pe;
        pe.streamPowerK = 5.0e-6; pe.m = 0.5; pe.n = 1.0;
        pe.hillslopeDiffusivityM2PerYr = 0.02;
        pe.talusPasses = 3;
        pe.talusRelaxRate = 0.5;
        pe.transportCapacityCoeff = 4.0;
        ErosionStats ps;
        HeightGrid pc = patch;
        for (int step = 0; step < 4; ++step) {
            HydrologyResult hr;
            computeHydrology(pc, hr);
            fluvialErosionStep(pc, hr, pe, 500.0, ps);
            thermalErosionStep(pc, pe, 500.0, ps);
        }
        finalizeErosionStats(p0, pc, ps);
        double dV = ps.finalVolumeM3 - ps.initialVolumeM3;
        double bal = std::fabs(dV + ps.erodedVolumeM3 - ps.depositedVolumeM3);
        double carry = std::fabs(ps.erodedVolumeM3 - ps.depositedVolumeM3 - ps.exportedVolumeM3);
        std::snprintf(msg, sizeof(msg), "planet patch: eroded %.3g, dep %.3g, export %.3g, thermal redist %.3g m^3, rms %.3f m", ps.erodedVolumeM3,
                      ps.depositedVolumeM3, ps.exportedVolumeM3, ps.thermalRedistributedVolumeM3, ps.rmsElevationChangeM);
        ck(ps.erodedVolumeM3 > 0 && ps.depositedVolumeM3 >= 0 && ps.exportedVolumeM3 > 0 && ps.thermalRedistributedVolumeM3 > 0 &&
               ps.rmsElevationChangeM > 1e-3 && bal < 1e-7 * (ps.erodedVolumeM3 + 1.0) && carry < 1e-7 * (ps.erodedVolumeM3 + 1.0),
           "planet patch coupled erosion conserves mass", msg);
    }
    // --- antimeridian-wrapping GeoBounds in makeLatLonGrid / extractPatch ---
    {
        GeoBounds wb{-10.0, 10.0, 170.0, -170.0}; // 20-degree lon span wrapping across 180
        HeightGrid wp = planet.extractPatch(wb, 32, 32);
        HeightGrid wg = makeLatLonGrid(8, 8, -10.0, 10.0, 170.0, -170.0);
        double wantArea = geodesicCellAreaM2(-10.0, 10.0, 0.0, 20.0);
        double areaErr = std::fabs(wp.totalAreaM2() - wantArea) / wantArea;
        double gridAreaErr = std::fabs(wg.totalAreaM2() - wantArea) / wantArea;
        // the complement (340 deg band) is exactly 17x larger: guard against sampling the wrong side
        double band340 = geodesicCellAreaM2(-10.0, 10.0, 170.0, -170.0);
        bool notComplement = std::fabs(wp.totalAreaM2() * 17.0 - band340) / band340 < 1e-9;
        double maxSampleErr = 0.0, minRelLon = 1e9, maxRelLon = -1e9;
        bool allInside = true;
        for (int iy = 0; iy < wp.ny; ++iy) for (int ix = 0; ix < wp.nx; ++ix) {
            double lat = wp.latDegAt(iy), lon = wp.lonDegAt(ix);
            maxSampleErr = std::max(maxSampleErr, std::fabs(wp.at(ix, iy) - planet.elevationM(lat, lon)));
            if (!geoBoundsContains(wb, lat, lon)) allInside = false;
            double rel = lon - 170.0;
            if (rel < 0.0) rel += 360.0;
            minRelLon = std::min(minRelLon, rel);
            maxRelLon = std::max(maxRelLon, rel);
        }
        double firstRel = wp.lonDegAt(0) - 170.0; if (firstRel < 0.0) firstRel += 360.0;
        double lastRel = wp.lonDegAt(wp.nx - 1) - 170.0; if (lastRel < 0.0) lastRel += 360.0;
        bool centersOk = std::fabs(firstRel - 0.5 * 20.0 / 32.0) < 1e-9 &&
                         std::fabs(lastRel - (20.0 - 0.5 * 20.0 / 32.0)) < 1e-9;
        bool spanOk = minRelLon > 0.0 && maxRelLon < 20.0 && (maxRelLon - minRelLon) > 19.0;
        std::snprintf(msg, sizeof(msg),
                      "32x32 patch area rel err %.2g (grid %.2g, 17x guard %d), sample err %.2g m, rel-lon [%.3f,%.3f], inside %d, centers %d",
                      areaErr, gridAreaErr, notComplement, maxSampleErr, minRelLon, maxRelLon, allInside, centersOk);
        ck(areaErr < 1e-9 && gridAreaErr < 1e-9 && notComplement && maxSampleErr < 1e-9 && allInside &&
               spanOk && centersOk,
           "antimeridian-wrapped extractPatch/makeLatLonGrid", msg);
    }
    // --- thermal erosion on an antimeridian-wrapped 20-degree patch ---
    {
        HeightGrid wg = makeLatLonGrid(32, 32, -10.0, 10.0, 170.0, -170.0);
        for (int iy = 0; iy < wg.ny; ++iy) for (int ix = 0; ix < wg.nx; ++ix) {
            double x = (ix - 15.5) / 16.0;
            wg.at(ix, iy) = 800.0 * std::exp(-4.0 * x * x); // x-only ridge exercises x-flux sign
        }
        auto rough = [](const HeightGrid& g) {
            double r = 0.0;
            for (int iy = 0; iy < g.ny; ++iy)
                for (int ix = 0; ix + 1 < g.nx; ++ix) {
                    double d = g.at(ix + 1, iy) - g.at(ix, iy);
                    r += d * d;
                }
            for (int iy = 0; iy + 1 < g.ny; ++iy)
                for (int ix = 0; ix < g.nx; ++ix) {
                    double d = g.at(ix, iy + 1) - g.at(ix, iy);
                    r += d * d;
                }
            return r / static_cast<double>(g.size());
        };
        double peak0 = 0.0;
        for (double z : wg.z) peak0 = std::max(peak0, z);
        double vol0 = wg.totalVolumeM3(), r0 = rough(wg);
        ErosionParams ep;
        ep.hillslopeDiffusivityM2PerYr = 1.0e5; // D*dt/dx^2 ~ 0.21 on a 20 deg / 32 cell grid (2 stable substeps)
        ep.talusPasses = 0;
        ErosionStats es;
        thermalErosionStep(wg, ep, 1.0e4, es);
        bool finite = true;
        for (double z : wg.z) if (!std::isfinite(z)) finite = false;
        double peak1 = 0.0;
        for (double z : wg.z) peak1 = std::max(peak1, z);
        double vol1 = wg.totalVolumeM3(), r1 = rough(wg);
        double volErr = std::fabs(vol1 - vol0) / std::max(std::fabs(vol0), 1.0);
        std::snprintf(msg, sizeof(msg),
                      "wrapped 20deg D=1.0e5 dt=1e4: roughness %.4g -> %.4g, peak %.2f -> %.2f m, vol rel drift %.2g, redist %.3g m^3",
                      r0, r1, peak0, peak1, volErr, es.thermalRedistributedVolumeM3);
        ck(finite && r1 < 0.98 * r0 && peak1 < peak0 && volErr < 1e-11 &&
               es.thermalRedistributedVolumeM3 > 0.0,
           "thermalErosionStep smooths wrapped grid + conserves volume", msg);
    }

    std::printf("\n==== planet_test: %s (%d failures) ====\n", fails == 0 ? "ALL PASS" : "FAILURES", fails);
    return fails == 0 ? 0 : 1;
}
