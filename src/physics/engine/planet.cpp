// Planet-scale procedural terrain, geology, climate, hydrology and streaming physics.
// Engine-owned module; see planet.h for model/reference citations. No renderer/geo/platform includes.
#include "physics/engine/planet.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <queue>
#include <type_traits>
#include <utility>

namespace tl::phys {

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 6.28318530717958647692;
constexpr double kDeg = kPi / 180.0;
constexpr double kSecPerYear = 365.25 * 86400.0;

inline double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }
inline double smoothstep(double e0, double e1, double x) {
    double t = clampd((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}
inline double wrapDeg180(double lon) {
    if (lon >= -180.0 && lon <= 180.0) return lon; // exact for already-normalised longitudes
    lon = std::fmod(lon + 180.0, 360.0);
    if (lon < 0.0) lon += 360.0;
    return lon - 180.0;
}
} // namespace

// ============================================================ Vec3
Vec3 operator+(const Vec3& a, const Vec3& b) { return Vec3(a.x + b.x, a.y + b.y, a.z + b.z); }
Vec3 operator-(const Vec3& a, const Vec3& b) { return Vec3(a.x - b.x, a.y - b.y, a.z - b.z); }
Vec3 operator*(double s, const Vec3& a) { return Vec3(s * a.x, s * a.y, s * a.z); }
Vec3 operator*(const Vec3& a, double s) { return Vec3(s * a.x, s * a.y, s * a.z); }
Vec3 operator-(const Vec3& a) { return Vec3(-a.x, -a.y, -a.z); }
double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 cross(const Vec3& a, const Vec3& b) {
    return Vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
double length(const Vec3& a) { return std::sqrt(dot(a, a)); }
Vec3 normalized(const Vec3& a) {
    double l = length(a);
    return (l > 1e-300) ? Vec3(a.x / l, a.y / l, a.z / l) : Vec3(1.0, 0.0, 0.0);
}

// ============================================================ WGS84 geodesy
double normalRadiusM(double latDeg) {
    double s = std::sin(latDeg * kDeg);
    return wgs84::a / std::sqrt(1.0 - wgs84::e2 * s * s);
}
double meridionalRadiusM(double latDeg) {
    double s = std::sin(latDeg * kDeg);
    double w = 1.0 - wgs84::e2 * s * s;
    return wgs84::a * (1.0 - wgs84::e2) / (w * std::sqrt(w));
}
double authalicLatitudeRad(double geodeticLatDeg) {
    const double e = std::sqrt(wgs84::e2);
    const double phi = clampd(geodeticLatDeg, -90.0, 90.0) * kDeg;
    auto q = [&](double p) {
        double sp = std::sin(p);
        double w = 1.0 - wgs84::e2 * sp * sp;
        return (1.0 - wgs84::e2) * (sp / w - (1.0 / (2.0 * e)) * std::log((1.0 - e * sp) / (1.0 + e * sp)));
    };
    double qp = q(0.5 * kPi);
    return std::asin(clampd(q(phi) / qp, -1.0, 1.0));
}
double wgs84SurfaceAreaM2() { return 4.0 * kPi * wgs84::R_authalic * wgs84::R_authalic; }
double gravitySomiglianaMps2(double latDeg, double heightM) {
    // WGS84 normal gravity on the ellipsoid (Somigliana 1929):
    //   gamma = ge * (1 + k sin^2 phi) / sqrt(1 - e^2 sin^2 phi)
    // ge = 9.7803253359 m/s^2, gp = 9.8321849378 m/s^2 (WGS84).
    constexpr double ge = 9.7803253359, gp = 9.8321849378;
    double k = (wgs84::b * gp) / (wgs84::a * ge) - 1.0;
    double s = std::sin(latDeg * kDeg);
    double g0 = ge * (1.0 + k * s * s) / std::sqrt(1.0 - wgs84::e2 * s * s);
    // second-order free-air correction (Heiskanen & Moritz, Physical Geodesy, eq. 2-123)
    double h = heightM;
    double g = g0 * (1.0 - 2.0 * h / wgs84::a * (1.0 + wgs84::f + (wgs84::omega * wgs84::omega * wgs84::a * wgs84::a * wgs84::b / wgs84::GM) - 2.0 * wgs84::f * s * s)
                     + 3.0 * h * h / (wgs84::a * wgs84::a));
    return g;
}
double normalGravityFreeAirGradient(double latDeg) {
    double s = std::sin(latDeg * kDeg);
    return -3.087691089e-6 + 4.393e-9 * s * s; // WGS84 free-air gradient [1/s^2]
}

Vec3 geodeticToEcef(double latDeg, double lonDeg, double heightM) {
    double phi = latDeg * kDeg, lam = lonDeg * kDeg;
    double sp = std::sin(phi), cp = std::cos(phi), sl = std::sin(lam), cl = std::cos(lam);
    double N = normalRadiusM(latDeg);
    return Vec3((N + heightM) * cp * cl, (N + heightM) * cp * sl,
                (N * (1.0 - wgs84::e2) + heightM) * sp);
}
GeoPoint ecefToGeodetic(const Vec3& ecef) {
    double p = std::sqrt(ecef.x * ecef.x + ecef.y * ecef.y);
    GeoPoint g;
    g.lonDeg = std::atan2(ecef.y, ecef.x) / kDeg;
    if (p < 1e-9) {
        g.latDeg = (ecef.z >= 0.0) ? 90.0 : -90.0;
        g.heightM = std::fabs(ecef.z) - wgs84::b;
        return g;
    }
    double phi = std::atan2(ecef.z, p * (1.0 - wgs84::e2));
    double h = 0.0;
    for (int it = 0; it < 8; ++it) {
        double sp = std::sin(phi);
        double N = wgs84::a / std::sqrt(1.0 - wgs84::e2 * sp * sp);
        h = p / std::cos(phi) - N;
        double phiNew = std::atan2(ecef.z, p * (1.0 - wgs84::e2 * N / (N + h)));
        if (std::fabs(phiNew - phi) < 1e-15) { phi = phiNew; break; }
        phi = phiNew;
    }
    g.latDeg = phi / kDeg;
    g.heightM = h;
    return g;
}
Vec3 geodeticToUnit(double latDeg, double lonDeg) {
    double phi = latDeg * kDeg, lam = lonDeg * kDeg;
    double sp = std::sin(phi), cp = std::cos(phi);
    // geocentric direction of the surface point: (N cos phi, N(1-e^2) sin phi)
    return normalized(Vec3(cp * std::cos(lam), cp * std::sin(lam), (1.0 - wgs84::e2) * sp));
}
GeoPoint unitToGeodetic(const Vec3& unit) {
    Vec3 u = normalized(unit);
    GeoPoint g;
    double phiGc = std::asin(clampd(u.z, -1.0, 1.0));
    double sg = std::sin(phiGc);
    double cg = std::cos(phiGc);
    g.latDeg = std::atan2(sg, (1.0 - wgs84::e2) * cg) / kDeg;
    g.lonDeg = std::atan2(u.y, u.x) / kDeg;
    g.heightM = 0.0;
    return g;
}
LocalFrame localFrameAt(double latDeg, double lonDeg, double heightM) {
    double phi = latDeg * kDeg, lam = lonDeg * kDeg;
    double sp = std::sin(phi), cp = std::cos(phi), sl = std::sin(lam), cl = std::cos(lam);
    LocalFrame f;
    f.originEcef = geodeticToEcef(latDeg, lonDeg, heightM);
    f.up = Vec3(cp * cl, cp * sl, sp);
    f.east = Vec3(-sl, cl, 0.0);
    f.north = Vec3(-sp * cl, -sp * sl, cp);
    return f;
}
Vec3 ecefToLocal(const LocalFrame& f, const Vec3& p) {
    Vec3 d = p - f.originEcef;
    return Vec3(dot(d, f.up), dot(d, f.east), dot(d, f.north)); // up, east, north
}

GeodesicSolution geodesicInverse(double lat1Deg, double lon1Deg, double lat2Deg, double lon2Deg) {
    GeodesicSolution sol;
    const double a = wgs84::a, b = wgs84::b, f = wgs84::f;
    double phi1 = lat1Deg * kDeg, phi2 = lat2Deg * kDeg;
    double L = wrapDeg180(lon2Deg - lon1Deg) * kDeg;
    // spherical fallback on the authalic sphere (exact great-circle distance there)
    auto sphericalFallback = [&]() {
        double cp1 = std::cos(phi1), sp1 = std::sin(phi1), cp2 = std::cos(phi2), sp2 = std::sin(phi2);
        double sL = std::sin(L), cL = std::cos(L);
        double sig = std::atan2(std::sqrt((cp2 * sL) * (cp2 * sL) + (cp1 * sp2 - sp1 * cp2 * cL) * (cp1 * sp2 - sp1 * cp2 * cL)),
                                sp1 * sp2 + cp1 * cp2 * cL);
        sol.distanceM = wgs84::R_authalic * sig;
        sol.azimuth1Deg = std::atan2(sL * cp2, cp1 * sp2 - sp1 * cp2 * cL) / kDeg;
        sol.azimuth2Deg = std::atan2(sL * cp1, -sp1 * cp2 + cp1 * sp2 * cL) / kDeg;
        sol.azimuth1Deg = std::fmod(sol.azimuth1Deg + 360.0, 360.0);
        sol.azimuth2Deg = std::fmod(sol.azimuth2Deg + 360.0 + 180.0, 360.0); // forward direction at end
        sol.converged = false;
    };
    if (std::fabs(L) < 1e-15 && std::fabs(phi2 - phi1) < 1e-15) {
        sol.distanceM = 0.0; sol.azimuth1Deg = 0.0; sol.azimuth2Deg = 0.0; sol.converged = true;
        return sol;
    }
    double U1 = std::atan((1.0 - f) * std::tan(phi1));
    double U2 = std::atan((1.0 - f) * std::tan(phi2));
    double sU1 = std::sin(U1), cU1 = std::cos(U1), sU2 = std::sin(U2), cU2 = std::cos(U2);
    double lam = L;
    double sinSigma = 0.0, cosSigma = 0.0, sigma = 0.0, sinAlpha = 0.0, cos2Alpha = 0.0, cos2SigmaM = 0.0;
    bool ok = false;
    for (int it = 0; it < 200; ++it) {
        double sl = std::sin(lam), cl = std::cos(lam);
        double t1 = cU2 * sl;
        double t2 = cU1 * sU2 - sU1 * cU2 * cl;
        sinSigma = std::sqrt(t1 * t1 + t2 * t2);
        if (sinSigma == 0.0) { sol.distanceM = 0.0; sol.converged = true; return sol; }
        cosSigma = sU1 * sU2 + cU1 * cU2 * cl;
        sigma = std::atan2(sinSigma, cosSigma);
        sinAlpha = cU1 * cU2 * sl / sinSigma;
        cos2Alpha = 1.0 - sinAlpha * sinAlpha;
        cos2SigmaM = (cos2Alpha > 1e-14) ? (cosSigma - 2.0 * sU1 * sU2 / cos2Alpha) : 0.0;
        double C = f / 16.0 * cos2Alpha * (4.0 + f * (4.0 - 3.0 * cos2Alpha));
        double lamPrev = lam;
        lam = L + (1.0 - C) * f * sinAlpha *
                      (sigma + C * sinSigma * (cos2SigmaM + C * cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM)));
        if (std::fabs(lam) > kPi) break; // near-antipodal: Vincenty diverges
        if (std::fabs(lam - lamPrev) < 1e-13) { ok = true; break; }
    }
    if (!ok) { sphericalFallback(); return sol; }
    double u2 = cos2Alpha * (a * a - b * b) / (b * b);
    double A = 1.0 + u2 / 16384.0 * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)));
    double B = u2 / 1024.0 * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)));
    double dSigma = B * sinSigma *
                    (cos2SigmaM + B / 4.0 * (cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM) -
                                             B / 6.0 * cos2SigmaM * (-3.0 + 4.0 * sinSigma * sinSigma) *
                                                 (-3.0 + 4.0 * cos2SigmaM * cos2SigmaM)));
    sol.distanceM = b * A * (sigma - dSigma);
    sol.azimuth1Deg = std::atan2(cU2 * std::sin(lam), cU1 * sU2 - sU1 * cU2 * std::cos(lam)) / kDeg;
    sol.azimuth2Deg = std::atan2(cU1 * std::sin(lam), -sU1 * cU2 + cU1 * sU2 * std::cos(lam)) / kDeg;
    sol.azimuth1Deg = std::fmod(sol.azimuth1Deg + 360.0, 360.0);
    sol.azimuth2Deg = std::fmod(sol.azimuth2Deg + 360.0, 360.0);
    sol.converged = true;
    return sol;
}

GeoPoint geodesicDirect(double latDeg, double lonDeg, double azimuthDeg, double distanceM) {
    const double a = wgs84::a, b = wgs84::b, f = wgs84::f;
    double phi1 = latDeg * kDeg, alpha1 = azimuthDeg * kDeg;
    double sU1 = std::sin(std::atan((1.0 - f) * std::tan(phi1)));
    double cU1 = std::cos(std::atan((1.0 - f) * std::tan(phi1)));
    double sinA1 = std::sin(alpha1), cosA1 = std::cos(alpha1);
    double sinAlpha = cU1 * sinA1;
    double cos2Alpha = 1.0 - sinAlpha * sinAlpha;
    double u2 = cos2Alpha * (a * a - b * b) / (b * b);
    double A = 1.0 + u2 / 16384.0 * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)));
    double B = u2 / 1024.0 * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)));
    double sigma1 = std::atan2(std::tan(std::atan((1.0 - f) * std::tan(phi1))), cosA1);
    double sigma = distanceM / (b * A);
    double cos2SigmaM = 0.0, sinSigma = 0.0, cosSigma = 0.0;
    for (int it = 0; it < 100; ++it) {
        cos2SigmaM = std::cos(2.0 * sigma1 + sigma);
        sinSigma = std::sin(sigma);
        cosSigma = std::cos(sigma);
        double dSigma = B * sinSigma *
                        (cos2SigmaM + B / 4.0 * (cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM) -
                                                 B / 6.0 * cos2SigmaM * (-3.0 + 4.0 * sinSigma * sinSigma) *
                                                     (-3.0 + 4.0 * cos2SigmaM * cos2SigmaM)));
        double sigmaNew = distanceM / (b * A) + dSigma;
        if (std::fabs(sigmaNew - sigma) < 1e-14) { sigma = sigmaNew; break; }
        sigma = sigmaNew;
    }
    double t1 = sU1 * sinSigma - cU1 * cosSigma * cosA1;
    double phi2 = std::atan2(sU1 * cosSigma + cU1 * sinSigma * cosA1,
                             (1.0 - f) * std::sqrt(sinAlpha * sinAlpha + t1 * t1));
    double lam = std::atan2(sinSigma * sinA1, cU1 * cosSigma - sU1 * sinSigma * cosA1);
    double C = f / 16.0 * cos2Alpha * (4.0 + f * (4.0 - 3.0 * cos2Alpha));
    double L = lam - (1.0 - C) * f * sinAlpha *
                         (sigma + C * sinSigma * (cos2SigmaM + C * cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM)));
    GeoPoint g;
    g.latDeg = phi2 / kDeg;
    g.lonDeg = wrapDeg180(lonDeg + L / kDeg);
    g.heightM = 0.0;
    return g;
}

double greatCircleDistanceM(double lat1Deg, double lon1Deg, double lat2Deg, double lon2Deg) {
    double p1 = lat1Deg * kDeg, p2 = lat2Deg * kDeg;
    double dp = p2 - p1, dl = wrapDeg180(lon2Deg - lon1Deg) * kDeg;
    double s1 = std::sin(0.5 * dp), s2 = std::sin(0.5 * dl);
    double aa = s1 * s1 + std::cos(p1) * std::cos(p2) * s2 * s2;
    return 2.0 * wgs84::R_mean * std::asin(std::sqrt(clampd(aa, 0.0, 1.0)));
}
double metersPerDegreeLat(double latDeg) { return meridionalRadiusM(latDeg) * kDeg; }
double metersPerDegreeLon(double latDeg) {
    return normalRadiusM(latDeg) * std::cos(latDeg * kDeg) * kDeg;
}
double geodesicCellAreaM2(double lat1Deg, double lat2Deg, double lon1Deg, double lon2Deg) {
    const double a = wgs84::a, e2 = wgs84::e2, e = std::sqrt(e2);
    auto F = [&](double u) {
        return a * a * (1.0 - e2) *
               (u / (2.0 * (1.0 - e2 * u * u)) + (1.0 / (4.0 * e)) * std::log((1.0 + e * u) / (1.0 - e * u)));
    };
    double u1 = std::sin(clampd(lat1Deg, -90.0, 90.0) * kDeg);
    double u2 = std::sin(clampd(lat2Deg, -90.0, 90.0) * kDeg);
    double dLam = (lon2Deg - lon1Deg) * kDeg;
    return std::fabs(dLam * (F(u2) - F(u1)));
}
double geodesicPolygonAreaM2(const std::vector<GeoPoint>& polygon) {
    size_t n = polygon.size();
    if (n < 3) return 0.0;
    std::vector<Vec3> p(n);
    for (size_t i = 0; i < n; ++i) {
        double beta = authalicLatitudeRad(polygon[i].latDeg);
        double lam = polygon[i].lonDeg * kDeg;
        p[i] = Vec3(std::cos(beta) * std::cos(lam), std::cos(beta) * std::sin(lam), std::sin(beta));
    }
    // van Oosterom & Strackee (1983) signed solid angle of spherical triangle fan from p[0]
    double omega = 0.0;
    for (size_t i = 1; i + 1 < n; ++i) {
        const Vec3& a = p[0];
        const Vec3& b = p[i];
        const Vec3& c = p[i + 1];
        double num = dot(a, cross(b, c));
        double den = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
        omega += 2.0 * std::atan2(num, den);
    }
    return std::fabs(omega) * wgs84::R_authalic * wgs84::R_authalic;
}
bool geoBoundsContains(const GeoBounds& b, double latDeg, double lonDeg) {
    // 1e-9 deg boundary tolerance (~0.1 mm) accounts for round-trip floating-point error
    // between direction/geodetic conversions at exact tile edges.
    constexpr double eps = 1e-9;
    if (latDeg < b.latMinDeg - eps || latDeg > b.latMaxDeg + eps) return false;
    double lon = wrapDeg180(lonDeg);
    if (b.lonMinDeg <= b.lonMaxDeg) return lon >= b.lonMinDeg - eps && lon <= b.lonMaxDeg + eps;
    return lon >= b.lonMinDeg - eps || lon <= b.lonMaxDeg + eps;
}

// ============================================================ deterministic noise
uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
double hashToUnit(uint64_t h) { return static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0); }
uint64_t hash3i(int64_t x, int64_t y, int64_t z, uint64_t seed) {
    uint64_t h = seed;
    h = splitmix64(h ^ (static_cast<uint64_t>(x) * 0x9E3779B97F4A7C15ULL));
    h = splitmix64(h ^ (static_cast<uint64_t>(y) * 0xC2B2AE3D27D4EB4FULL));
    h = splitmix64(h ^ (static_cast<uint64_t>(z) * 0x165667B19E3779F9ULL));
    return h;
}
namespace {
inline double fade(double t) { return t * t * t * (t * (t * 6.0 - 15.0) + 10.0); }
inline double gradDot(uint64_t h, double x, double y, double z) {
    switch (h & 15ULL) {
        case 0: return x + y;
        case 1: return -x + y;
        case 2: return x - y;
        case 3: return -x - y;
        case 4: return x + z;
        case 5: return -x + z;
        case 6: return x - z;
        case 7: return -x - z;
        case 8: return y + z;
        case 9: return -y + z;
        case 10: return y - z;
        case 11: return -y - z;
        case 12: return y + x;
        case 13: return -y + z;
        case 14: return y - x;
        default: return -y - z;
    }
}
} // namespace
double gradientNoise3D(const Vec3& p, uint64_t seed) {
    double fx = std::floor(p.x), fy = std::floor(p.y), fz = std::floor(p.z);
    int64_t ix = static_cast<int64_t>(fx), iy = static_cast<int64_t>(fy), iz = static_cast<int64_t>(fz);
    double dx0 = p.x - fx, dy0 = p.y - fy, dz0 = p.z - fz;
    double u = fade(dx0), v = fade(dy0), w = fade(dz0);
    auto g = [&](int64_t ox, int64_t oy, int64_t oz, double dx, double dy, double dz) {
        return gradDot(hash3i(ix + ox, iy + oy, iz + oz, seed), dx, dy, dz);
    };
    double n000 = g(0, 0, 0, dx0, dy0, dz0);
    double n100 = g(1, 0, 0, dx0 - 1.0, dy0, dz0);
    double n010 = g(0, 1, 0, dx0, dy0 - 1.0, dz0);
    double n110 = g(1, 1, 0, dx0 - 1.0, dy0 - 1.0, dz0);
    double n001 = g(0, 0, 1, dx0, dy0, dz0 - 1.0);
    double n101 = g(1, 0, 1, dx0 - 1.0, dy0, dz0 - 1.0);
    double n011 = g(0, 1, 1, dx0, dy0 - 1.0, dz0 - 1.0);
    double n111 = g(1, 1, 1, dx0 - 1.0, dy0 - 1.0, dz0 - 1.0);
    double x00 = n000 + u * (n100 - n000);
    double x10 = n010 + u * (n110 - n010);
    double x01 = n001 + u * (n101 - n001);
    double x11 = n011 + u * (n111 - n011);
    double y0 = x00 + v * (x10 - x00);
    double y1 = x01 + v * (x11 - x01);
    return y0 + w * (y1 - y0);
}
double fbm3D(const Vec3& p, uint64_t seed, int octaves, double lacunarity, double gain) {
    double sum = 0.0, amp = 1.0, norm = 0.0, freq = 1.0;
    for (int o = 0; o < octaves; ++o) {
        sum += amp * gradientNoise3D(p * freq, seed + static_cast<uint64_t>(o) * 0x9E3779B97F4A7C15ULL);
        norm += amp;
        amp *= gain;
        freq *= lacunarity;
    }
    return sum / std::max(norm, 1e-30);
}
double ridgedMultifractal3D(const Vec3& p, uint64_t seed, int octaves, double lacunarity, double gain) {
    double sum = 0.0, amp = 1.0, norm = 0.0, freq = 1.0, weight = 1.0;
    for (int o = 0; o < octaves; ++o) {
        double n = gradientNoise3D(p * freq, seed + static_cast<uint64_t>(o) * 0x9E3779B97F4A7C15ULL);
        double r = 1.0 - std::fabs(n);
        r *= r;
        r *= weight;
        weight = clampd(r * 2.0, 0.0, 1.0);
        sum += r * amp;
        norm += amp;
        amp *= gain;
        freq *= lacunarity;
    }
    return clampd(sum / std::max(norm, 1e-30), 0.0, 1.0);
}

// ============================================================ real spherical harmonics
namespace {
double shNorm(int l, int m) {
    double logRatio = std::lgamma(static_cast<double>(l - m + 1)) - std::lgamma(static_cast<double>(l + m + 1));
    double v = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * std::exp(logRatio));
    if (m > 0) v *= std::sqrt(2.0);
    return v;
}
double legendrePmm(int m, double z) {
    double s = std::sqrt(std::max(0.0, 1.0 - z * z));
    double p = 1.0;
    for (int k = 1; k <= m; ++k) p *= (2.0 * k - 1.0) * s;
    return p;
}
double assocLegendre(int l, int m, double z) {
    if (m == 0) {
        double p0 = 1.0, p1 = z;
        if (l == 0) return p0;
        for (int k = 2; k <= l; ++k) {
            double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
            p0 = p1;
            p1 = p2;
        }
        return p1;
    }
    double pmm = legendrePmm(m, z);
    if (l == m) return pmm;
    double pm1 = z * (2.0 * m + 1.0) * pmm;
    if (l == m + 1) return pm1;
    double pprev = pmm, pcur = pm1;
    for (int k = m + 2; k <= l; ++k) {
        double pnext = ((2.0 * k - 1.0) * z * pcur - (k + m - 1.0) * pprev) / (k - m);
        pprev = pcur;
        pcur = pnext;
    }
    return pcur;
}
} // namespace
double realSphericalHarmonic(int l, int m, bool sine, const Vec3& u) {
    if (m < 0 || m > l || l < 0) return 0.0;
    double z = clampd(u.z, -1.0, 1.0);
    double phi = std::atan2(u.y, u.x);
    double p = assocLegendre(l, m, z);
    double ang = (m == 0) ? 1.0 : (sine ? std::sin(m * phi) : std::cos(m * phi));
    return shNorm(l, m) * p * ang;
}
std::vector<HarmonicCoeff> makeHarmonicCoefficients(int maxDegree, double spectralSlope, uint64_t seed) {
    std::vector<HarmonicCoeff> out;
    if (maxDegree < 1) return out;
    for (int l = 1; l <= maxDegree; ++l) {
        double amp = std::pow(static_cast<double>(l + 1), -spectralSlope);
        for (int m = 0; m <= l; ++m) {
            uint64_t h1 = splitmix64(seed ^ (static_cast<uint64_t>(l) * 1000003ULL + static_cast<uint64_t>(m) * 9176ULL + 0x51ED270BULL));
            uint64_t h2 = splitmix64(h1 ^ 0xA5A5A5A55A5A5A5AULL);
            double u1 = std::max(hashToUnit(h1), 1e-12);
            double u2 = hashToUnit(h2);
            double r = std::sqrt(-2.0 * std::log(u1));
            double g1 = r * std::cos(kTwoPi * u2);
            double g2 = r * std::sin(kTwoPi * u2);
            HarmonicCoeff c;
            c.l = l; c.m = m;
            c.cosCoeff = amp * g1;
            c.sinCoeff = (m > 0) ? amp * g2 : 0.0;
            out.push_back(c);
        }
    }
    return out;
}
double synthesizeSphericalHarmonics(const Vec3& u, const std::vector<HarmonicCoeff>& coeffs) {
    double s = 0.0;
    for (const auto& c : coeffs) {
        s += c.cosCoeff * realSphericalHarmonic(c.l, c.m, false, u);
        if (c.m > 0) s += c.sinCoeff * realSphericalHarmonic(c.l, c.m, true, u);
    }
    return s;
}

// ============================================================ cube-sphere tiles & detail signal
bool operator==(const TileKey& a, const TileKey& b) {
    return a.face == b.face && a.level == b.level && a.ix == b.ix && a.iy == b.iy;
}
bool operator!=(const TileKey& a, const TileKey& b) { return !(a == b); }

Vec3 cubeFaceDirection(int face, double s, double t) {
    double x = 0.0, y = 0.0, z = 0.0;
    switch (face & 7) {
        case 0: x = 1.0; y = t; z = -s; break;   // +X
        case 1: x = -1.0; y = t; z = s; break;   // -X
        case 2: x = s; y = 1.0; z = -t; break;   // +Y
        case 3: x = s; y = -1.0; z = t; break;   // -Y
        case 4: x = s; y = t; z = 1.0; break;    // +Z
        default: x = -s; y = t; z = -1.0; break; // -Z
    }
    return normalized(Vec3(x, y, z));
}
Vec3 tileLocalToDirection(const TileKey& key, double u, double v) {
    uint32_t N = uint32_t(1) << std::min<int>(key.level, 28);
    double s = 2.0 * (static_cast<double>(key.ix) + u) / static_cast<double>(N) - 1.0;
    double t = 2.0 * (static_cast<double>(key.iy) + v) / static_cast<double>(N) - 1.0;
    return cubeFaceDirection(key.face, s, t);
}
uint64_t hashTileKey(const TileKey& key) {
    uint64_t h = 0x7E4A1D3C9B2F6E80ULL;
    h = splitmix64(h ^ key.face);
    h = splitmix64(h ^ (static_cast<uint64_t>(key.level) << 8) ^ (static_cast<uint64_t>(key.ix) * 0x9E3779B97F4A7C15ULL));
    h = splitmix64(h ^ (static_cast<uint64_t>(key.iy) * 0xC2B2AE3D27D4EB4FULL));
    return h;
}
TileKey tileChild(const TileKey& parent, int quadrant) {
    TileKey c;
    c.face = parent.face;
    c.level = static_cast<uint8_t>(parent.level + 1);
    c.ix = parent.ix * 2u + static_cast<uint32_t>(quadrant & 1);
    c.iy = parent.iy * 2u + static_cast<uint32_t>((quadrant >> 1) & 1);
    return c;
}
TileKey tileParent(const TileKey& child) {
    TileKey p;
    p.face = child.face;
    p.level = child.level > 0 ? static_cast<uint8_t>(child.level - 1) : 0;
    p.ix = child.ix / 2u;
    p.iy = child.iy / 2u;
    return p;
}
double tileAreaM2(const TileKey& key) {
    // 10-point Gauss-Legendre on the cube-map solid-angle element ds dt / (1 + s^2 + t^2)^(3/2).
    static const double nodes[10] = {-0.97390652851717174, -0.86506336668898454, -0.67940956829902444,
                                     -0.43339539412924721, -0.14887433898163122, 0.14887433898163122,
                                     0.43339539412924721, 0.67940956829902444, 0.86506336668898454,
                                     0.97390652851717174};
    static const double weights[10] = {0.066671344308688069, 0.14945134915058036, 0.21908636251598201,
                                       0.26926671930999652, 0.29552422471475298, 0.29552422471475298,
                                       0.26926671930999652, 0.21908636251598201, 0.14945134915058036,
                                       0.066671344308688069};
    uint32_t N = uint32_t(1) << std::min<int>(key.level, 28);
    uint32_t ix = std::min(key.ix, N - 1u), iy = std::min(key.iy, N - 1u);
    double s0 = 2.0 * ix / N - 1.0, s1 = 2.0 * (ix + 1) / N - 1.0;
    double t0 = 2.0 * iy / N - 1.0, t1 = 2.0 * (iy + 1) / N - 1.0;
    double hs = 0.5 * (s1 - s0), ht = 0.5 * (t1 - t0);
    double cs = 0.5 * (s0 + s1), ct = 0.5 * (t0 + t1);
    double omega = 0.0;
    for (int i = 0; i < 10; ++i) {
        double s = cs + hs * nodes[i];
        for (int j = 0; j < 10; ++j) {
            double t = ct + ht * nodes[j];
            double q = 1.0 + s * s + t * t;
            omega += weights[i] * weights[j] * hs * ht / (q * std::sqrt(q));
        }
    }
    return omega * wgs84::R_mean * wgs84::R_mean;
}
TileBounds computeTileBounds(const TileKey& key) {
    TileBounds b;
    b.key = key;
    uint32_t N = uint32_t(1) << std::min<int>(key.level, 28);
    uint32_t ix = std::min(key.ix, N - 1u), iy = std::min(key.iy, N - 1u);
    double s0 = 2.0 * ix / N - 1.0, s1 = 2.0 * (ix + 1) / N - 1.0;
    double t0 = 2.0 * iy / N - 1.0, t1 = 2.0 * (iy + 1) / N - 1.0;
    b.cornerDirs[0] = cubeFaceDirection(key.face, s0, t0);
    b.cornerDirs[1] = cubeFaceDirection(key.face, s1, t0);
    b.cornerDirs[2] = cubeFaceDirection(key.face, s1, t1);
    b.cornerDirs[3] = cubeFaceDirection(key.face, s0, t1);
    b.centerDir = cubeFaceDirection(key.face, 0.5 * (s0 + s1), 0.5 * (t0 + t1));
    double maxAng = 0.0;
    for (int k = 0; k < 4; ++k) {
        maxAng = std::max(maxAng, std::acos(clampd(dot(b.centerDir, b.cornerDirs[k]), -1.0, 1.0)));
    }
    b.angularRadiusRad = maxAng;
    // geodesic edge lengths on the ellipsoid between the four corner surface points
    GeoPoint gc[4];
    for (int k = 0; k < 4; ++k) gc[k] = unitToGeodetic(b.cornerDirs[k]);
    double maxEdge = 0.0;
    for (int k = 0; k < 4; ++k) {
        int k2 = (k + 1) & 3;
        GeodesicSolution s = geodesicInverse(gc[k].latDeg, gc[k].lonDeg, gc[k2].latDeg, gc[k2].lonDeg);
        maxEdge = std::max(maxEdge, s.distanceM);
    }
    b.edgeLengthM = key.level == 0 ? std::max(maxEdge, kPi * wgs84::R_mean * 0.5) : maxEdge;
    // root cube faces: 90-degree range on each face; use spherical quadrant arc (~10007 km) as scale
    if (key.level == 0) {
        b.edgeLengthM = kPi * 0.5 * wgs84::R_authalic; // quarter great-circle: 10007.5 km
    }
    b.areaM2 = tileAreaM2(key);
    // Lat/lon bounds: sample corners, all four edges, an interior grid and the exact critical
    // points of latitude/longitude on the cube face. Latitude extrema over a cube-face patch
    // occur on the boundary or on the face-centre coordinate axes (s=0 / t=0); on the +/-Z
    // faces the pole (s,t)=(0,0) is an interior extremum (lat = +/-90 deg). A tile containing
    // a pole spans every longitude (longitude is degenerate at the pole), so its longitude
    // bounds are set to the full [-180, 180] conservatively.
    const bool containsPole = (key.face == 4 || key.face == 5) &&
                              (s0 <= 0.0 && 0.0 <= s1) && (t0 <= 0.0 && 0.0 <= t1);
    std::vector<double> lats, lons;
    lats.reserve(160);
    lons.reserve(160);
    auto addSample = [&](double s, double t) {
        GeoPoint g = unitToGeodetic(cubeFaceDirection(key.face, s, t));
        lats.push_back(g.latDeg);
        lons.push_back(g.lonDeg);
    };
    const int kEdgeSeg = 16;
    for (int e = 0; e < 4; ++e) {
        for (int k = 0; k <= kEdgeSeg; ++k) {
            double f = static_cast<double>(k) / kEdgeSeg;
            double s, t;
            if (e == 0) { s = s0 + (s1 - s0) * f; t = t0; }
            else if (e == 1) { s = s1; t = t0 + (t1 - t0) * f; }
            else if (e == 2) { s = s1 - (s1 - s0) * f; t = t1; }
            else { s = s0; t = t1 - (t1 - t0) * f; }
            addSample(s, t);
        }
    }
    const int kInterior = 5;
    for (int i = 1; i < kInterior; ++i) {
        double s = s0 + (s1 - s0) * i / kInterior;
        for (int j = 1; j < kInterior; ++j) {
            double t = t0 + (t1 - t0) * j / kInterior;
            addSample(s, t);
        }
    }
    // Exact latitude extrema on the critical axis lines t=0 and s=0 (side faces), and face centre.
    if (t0 <= 0.0 && 0.0 <= t1) {
        for (int k = 0; k <= 8; ++k) addSample(s0 + (s1 - s0) * k / 8.0, 0.0);
    }
    if (s0 <= 0.0 && 0.0 <= s1) {
        for (int k = 0; k <= 8; ++k) addSample(0.0, t0 + (t1 - t0) * k / 8.0);
    }
    if (containsPole) {
        addSample(0.0, 0.0);
        lats.push_back(key.face == 4 ? 90.0 : -90.0);
        lons.push_back(0.0);
    }
    b.latMinDeg = *std::min_element(lats.begin(), lats.end());
    b.latMaxDeg = *std::max_element(lats.begin(), lats.end());
    if (containsPole) {
        b.lonMinDeg = -180.0;
        b.lonMaxDeg = 180.0;
        b.spansAntimeridian = false;
    } else {
        std::sort(lons.begin(), lons.end());
        double maxGap = 0.0;
        size_t gapAfter = 0;
        for (size_t i = 0; i + 1 < lons.size(); ++i) {
            double gap = lons[i + 1] - lons[i];
            if (gap > maxGap) { maxGap = gap; gapAfter = i; }
        }
        double wrapGap = lons.front() + 360.0 - lons.back();
        if (wrapGap > maxGap) { maxGap = wrapGap; gapAfter = lons.size() - 1; }
        if (maxGap >= 180.0) {
            size_t start = (gapAfter + 1) % lons.size();
            size_t end = gapAfter;
            b.lonMinDeg = lons[start];
            b.lonMaxDeg = lons[end];
            b.spansAntimeridian = b.lonMinDeg > b.lonMaxDeg;
        } else {
            b.lonMinDeg = -180.0;
            b.lonMaxDeg = 180.0;
            b.spansAntimeridian = false;
        }
    }
    b.geographicScale = b.edgeLengthM / wgs84::R_mean;
    return b;
}

GeoRegion makeGeoRegion(double latDeg, double lonDeg, double radiusM) {
    GeoRegion r;
    r.centerDir = geodeticToUnit(latDeg, lonDeg);
    r.radiusM = std::max(0.0, radiusM);
    return r;
}
double proceduralDetailWeight(const Vec3& u, uint64_t seed) {
    double n = fbm3D(u * 11.0, seed, 3, 2.0, 0.5);
    return clampd(0.5 + 0.6 * n, 0.0, 1.0);
}
// Camera-aware LOD helpers: CameraView optics (fovYRad, viewportHeightPx, targetPixelError, nearM)
// drive detail selection; invalid/zero camera fields fall back to DetailParams.
namespace {
double cameraFocalPx(const CameraView& cam, const DetailParams& dp) {
    double fov = (cam.fovYRad > 1e-4 && cam.fovYRad < 3.14) ? cam.fovYRad : dp.fovYRad;
    double vh = cam.viewportHeightPx > 1.0 ? cam.viewportHeightPx : dp.viewportHeightPx;
    return vh / (2.0 * std::tan(0.5 * fov));
}
double cameraNearM(const CameraView& cam) { return std::max(cam.nearM, 1e-3); }
double cameraTargetPixels(const CameraView& cam, const DetailParams& dp) {
    // targetPixelError is the screen-space error tolerance in pixels; the 2 px reference
    // reproduces DetailParams::targetPixels, smaller tolerance refines, larger coarsens.
    double tol = cam.targetPixelError > 0.0 ? cam.targetPixelError : 2.0;
    return dp.targetPixels * clampd(tol / 2.0, 0.25, 8.0);
}
int selectTileLevelCamera(double edgeLengthM, double distM, const DetailParams& dp, const CameraView& cam) {
    double focal = cameraFocalPx(cam, dp);
    double dist = std::max(distM, cameraNearM(cam));
    double projected = edgeLengthM * focal / dist;
    double target = cameraTargetPixels(cam, dp);
    int lvl = 0;
    if (projected > target && target > 0.0) {
        double ratio = projected / target;
        lvl = static_cast<int>(std::ceil(std::log2(ratio)));
    }
    return std::clamp(lvl, dp.minLevel, dp.maxLevel);
}
} // namespace
int selectTileLevelForDistance(double edgeLengthM, double distanceM, const DetailParams& dp) {
    double focal = dp.viewportHeightPx / (2.0 * std::tan(0.5 * dp.fovYRad));
    double dist = std::max(distanceM, 1.0);
    double projected = edgeLengthM * focal / dist;
    int lvl = 0;
    if (projected > dp.targetPixels && dp.targetPixels > 0.0) {
        double ratio = projected / dp.targetPixels;
        lvl = static_cast<int>(std::ceil(std::log2(ratio)));
    }
    return std::clamp(lvl, dp.minLevel, dp.maxLevel);
}
DetailSignal computeDetailSignal(const TileKey& key, const CameraView& camera,
                                 const DetailParams& dp, uint64_t detailSeed) {
    DetailSignal s;
    s.key = key;
    TileBounds b = computeTileBounds(key);
    Vec3 centerPos = b.centerDir * wgs84::R_mean;
    double distToCenter = length(camera.posEcef - centerPos);
    double distToTile = std::max(distToCenter - b.angularRadiusRad * wgs84::R_mean, cameraNearM(camera));
    double focal = cameraFocalPx(camera, dp);
    double targetPx = cameraTargetPixels(camera, dp);
    s.projectedPixels = b.edgeLengthM * focal / distToTile;
    int local = selectTileLevelCamera(b.edgeLengthM, distToTile, dp, camera);
    s.baseLevel = std::min<int>(key.level + local, 1000);
    s.hash01 = hashToUnit(hashTileKey(key) ^ detailSeed);
    double boost = std::round(dp.hashBoostStrength * (2.0 * s.hash01 - 1.0));
    int lvl = static_cast<int>(std::round(static_cast<double>(key.level) + static_cast<double>(local) + boost));
    s.level = std::clamp(lvl, dp.minLevel, dp.maxLevel);
    s.proceduralDetail = proceduralDetailWeight(b.centerDir, detailSeed);
    s.tileEdgeM = b.edgeLengthM;
    s.sampleSpacingM = b.edgeLengthM / std::pow(2.0, std::min(s.level, 30) - std::min<int>(key.level, 30));
    s.geographicScale = b.edgeLengthM / wgs84::R_mean;
    s.priority = s.projectedPixels / std::max(targetPx, 1e-9) + 0.05 * s.hash01;
    Vec3 toTile = normalized(centerPos - camera.posEcef);
    double cosang = dot(toTile, normalized(camera.forward));
    s.visible = (distToCenter < dp.maxViewDistanceM) &&
                (!dp.cullBackfaces || cosang > -(b.angularRadiusRad + 0.3));
    return s;
}
std::vector<TileKey> buildVisibleTiles(const CameraView& camera, const DetailParams& dp,
                                       uint64_t detailSeed) {
    struct Item { TileKey key; double priority; };
    std::vector<Item> leaves;
    std::vector<TileKey> stack;
    // push roots so that face 0 is popped first (depth-first, deterministic)
    for (int f = 5; f >= 0; --f) {
        TileKey r; r.face = static_cast<uint8_t>(f); r.level = 0; r.ix = 0; r.iy = 0;
        stack.push_back(r);
    }
    size_t visited = 0;
    const size_t visitedCap = std::max<size_t>(dp.maxTiles * 16 + 64, 4096);
    while (!stack.empty() && visited < visitedCap) {
        TileKey key = stack.back();
        stack.pop_back();
        ++visited;
        TileBounds b = computeTileBounds(key);
        Vec3 centerPos = b.centerDir * wgs84::R_mean;
        Vec3 toCam = camera.posEcef - centerPos;
        double dist = std::max(length(toCam) - b.angularRadiusRad * wgs84::R_mean, cameraNearM(camera));
        Vec3 dirToTile = normalized(centerPos - camera.posEcef);
        double cosang = dot(dirToTile, normalized(camera.forward));
        bool visible = (!dp.cullBackfaces || cosang > -(b.angularRadiusRad + 0.35)) &&
                       (length(toCam) < dp.maxViewDistanceM + b.angularRadiusRad * wgs84::R_mean);
        if (!visible) continue;
        double focal = cameraFocalPx(camera, dp);
        double targetPx = cameraTargetPixels(camera, dp);
        double projected = b.edgeLengthM * focal / dist;
        double detail = proceduralDetailWeight(b.centerDir, detailSeed);
        double threshold = targetPx * clampd(1.0 + dp.detailBiasStrength * (2.0 * detail - 1.0), 0.25, 2.0);
        bool budgetOk = (leaves.size() + stack.size() + 4) < dp.maxTiles;
        bool canSplit = key.level < dp.maxLevel && budgetOk && projected > threshold;
        if (canSplit) {
            // push children in reverse order so child 0 is processed first
            for (int q = 3; q >= 0; --q) stack.push_back(tileChild(key, q));
        } else {
            double hash01 = hashToUnit(hashTileKey(key) ^ detailSeed);
            leaves.push_back({key, projected / std::max(targetPx, 1e-9) + 0.05 * hash01});
        }
    }
    std::sort(leaves.begin(), leaves.end(), [](const Item& a, const Item& b) {
        if (a.priority != b.priority) return a.priority > b.priority;
        if (a.key.face != b.key.face) return a.key.face < b.key.face;
        if (a.key.level != b.key.level) return a.key.level < b.key.level;
        if (a.key.ix != b.key.ix) return a.key.ix < b.key.ix;
        return a.key.iy < b.key.iy;
    });
    std::vector<TileKey> out;
    out.reserve(leaves.size());
    for (const auto& it : leaves) out.push_back(it.key);
    return out;
}
std::vector<TileKey> selectTilesForRegion(const GeoRegion& region, const CameraView& camera,
                                          const DetailParams& dp, uint64_t detailSeed) {
    (void)camera;
    (void)detailSeed;
    std::vector<TileKey> out;
    const double regionAng = region.radiusM / wgs84::R_mean;
    // choose level so tile edge ~= region radius / 3 (at least ~5 km)
    double rootEdge = wgs84::R_mean * kPi * 0.5;
    double wanted = std::max(region.radiusM / 3.0, 5000.0);
    int level = static_cast<int>(std::ceil(std::log2(std::max(1.0, rootEdge / wanted))));
    level = std::clamp(level, dp.minLevel, std::min(dp.maxLevel, 14));
    // stack-based traversal of quadtree pruning tiles that cannot intersect the region
    std::vector<TileKey> stack;
    for (int f = 5; f >= 0; --f) {
        TileKey r; r.face = static_cast<uint8_t>(f); r.level = 0; r.ix = 0; r.iy = 0;
        stack.push_back(r);
    }
    size_t guard = 0;
    while (!stack.empty() && guard < 200000 && out.size() < 8192) {
        TileKey key = stack.back();
        stack.pop_back();
        ++guard;
        TileBounds b = computeTileBounds(key);
        double centerAng = std::acos(clampd(dot(b.centerDir, region.centerDir), -1.0, 1.0));
        double boundAng = b.angularRadiusRad * 1.05 + 1e-9;
        if (centerAng > boundAng + regionAng) continue;
        if (key.level >= level) {
            if (centerAng <= boundAng + regionAng) out.push_back(key);
        } else {
            for (int q = 3; q >= 0; --q) stack.push_back(tileChild(key, q));
        }
    }
    std::sort(out.begin(), out.end(), [](const TileKey& a, const TileKey& b) {
        if (a.face != b.face) return a.face < b.face;
        if (a.level != b.level) return a.level < b.level;
        if (a.ix != b.ix) return a.ix < b.ix;
        return a.iy < b.iy;
    });
    out.erase(std::unique(out.begin(), out.end(), [](const TileKey& a, const TileKey& b) { return a == b; }), out.end());
    return out;
}

// ============================================================ PlanetTerrain
PlanetTerrain::PlanetTerrain(const PlanetParams& params) : p_(params) {
    // sanitise parameters (also protects deserialization of untrusted bytes)
    p_.plateCount = std::clamp(p_.plateCount, 2, 64);
    p_.continentMaxDegree = std::clamp(p_.continentMaxDegree, 1, 24);
    p_.plateBoundaryWidthRad = std::max(p_.plateBoundaryWidthRad, 1e-4);
    p_.targetLandFraction = clampd(p_.targetLandFraction, 0.01, 0.99);
    p_.oceanCrustFraction = clampd(p_.oceanCrustFraction, 0.0, 0.95);
    p_.cratonFraction = clampd(p_.cratonFraction, 0.01, 0.95);
    p_.moistureScaleHeightM = std::max(p_.moistureScaleHeightM, 100.0);
    p_.moistureDepletionLengthM = std::max(p_.moistureDepletionLengthM, 1.0e4);
    p_.lapseRateKPerM = std::max(p_.lapseRateKPerM, 0.0);
    p_.heatCapacityJPerM2K = std::max(p_.heatCapacityJPerM2K, 1.0e5);
    p_.radiusScale = clampd(p_.radiusScale, 0.01, 100.0);
    buildPlates();
    continentCoeffs_ = makeHarmonicCoefficients(p_.continentMaxDegree, p_.continentSpectralSlope,
                                                p_.seed ^ 0xA11CE5A11CE5ULL);
    double var = 0.0;
    for (const auto& c : continentCoeffs_) {
        var += c.cosCoeff * c.cosCoeff + c.sinCoeff * c.sinCoeff;
    }
    harmonicSigma_ = std::sqrt(std::max(var, 1e-30));
    // Calibrate crust-mask thresholds from the field distribution so that oceanCrustFraction of the
    // sphere is pure oceanic crust, cratonFraction is full continental crust, and the rest is margin.
    {
        const int NM = 2048;
        std::vector<double> hv(NM);
        const double golden = kPi * (3.0 - std::sqrt(5.0));
        for (int i = 0; i < NM; ++i) {
            double z = 1.0 - 2.0 * (i + 0.5) / NM;
            double r = std::sqrt(std::max(0.0, 1.0 - z * z));
            double th = golden * i + 0.11;
            hv[i] = harmonicField(Vec3(r * std::cos(th), r * std::sin(th), z));
        }
        std::sort(hv.begin(), hv.end());
        auto quant = [&](double q) {
            double f = clampd(q, 0.0, 1.0) * (NM - 1);
            int i0 = static_cast<int>(std::floor(f));
            int i1 = std::min(i0 + 1, NM - 1);
            return hv[i0] * (1.0 - (f - i0)) + hv[i1] * (f - i0);
        };
        maskLo_ = quant(clampd(p_.oceanCrustFraction, 0.0, 0.95));
        maskHi_ = quant(clampd(1.0 - p_.cratonFraction, p_.oceanCrustFraction + 0.01, 1.0));
    }
    buildEbmTable();
    zonalPrecipSetup();
    calibrateSeaLevel();
}

void PlanetTerrain::buildPlates() {
    plates_.clear();
    plates_.reserve(static_cast<size_t>(p_.plateCount));
    const double golden = kPi * (3.0 - std::sqrt(5.0)); // golden angle
    for (int i = 0; i < p_.plateCount; ++i) {
        Plate pl;
        double z = 1.0 - 2.0 * (i + 0.5) / p_.plateCount;
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        double th = golden * i;
        pl.center = Vec3(r * std::cos(th), r * std::sin(th), z);
        uint64_t h = splitmix64(p_.seed ^ (0x91E10DA5C79E7B1DULL * static_cast<uint64_t>(i + 1)));
        double u1 = hashToUnit(splitmix64(h));
        double u2 = hashToUnit(splitmix64(h ^ 0x123456789ABCDEFULL));
        double az = std::acos(2.0 * u1 - 1.0);
        double az2 = kTwoPi * u2;
        pl.eulerAxis = Vec3(std::sin(az) * std::cos(az2), std::sin(az) * std::sin(az2), std::cos(az));
        double mag = 0.35 + 0.9 * hashToUnit(splitmix64(h ^ 0xFEDCBA9876543210ULL));
        double sgn = (hashToUnit(splitmix64(h ^ 0x0F0F0F0F0F0F0F0FULL)) < 0.5) ? -1.0 : 1.0;
        pl.omegaRadPerMyr = p_.plateSpeedRadPerMyr * mag * sgn;
        pl.id = h;
        plates_.push_back(pl);
    }
}

Vec3 PlanetTerrain::effectiveEulerVector(const Vec3& u, double* maxWeightOut) const {
    double minAngle = 1e9;
    const size_t n = plates_.size();
    double angles[64];
    std::vector<double> dyn;
    double* ang = angles;
    if (n > 64) { dyn.resize(n); ang = dyn.data(); }
    for (size_t i = 0; i < n; ++i) {
        double c = clampd(dot(u, plates_[i].center), -1.0, 1.0);
        ang[i] = std::acos(c);
        if (ang[i] < minAngle) minAngle = ang[i];
    }
    double sigma = std::max(p_.plateBoundaryWidthRad, 1e-4);
    Vec3 wsum(0, 0, 0);
    double sum = 0.0, maxW = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double w = std::exp(-(ang[i] - minAngle) / sigma);
        wsum = wsum + (plates_[i].eulerAxis * (plates_[i].omegaRadPerMyr * w));
        sum += w;
        if (w > maxW) maxW = w;
    }
    if (sum <= 0.0) return Vec3(0, 0, 0);
    if (maxWeightOut) *maxWeightOut = maxW / sum;
    return wsum * (1.0 / sum);
}

double PlanetTerrain::harmonicField(const Vec3& u) const {
    return synthesizeSphericalHarmonics(u, continentCoeffs_) / harmonicSigma_;
}
double PlanetTerrain::continentalMask(const Vec3& u) const {
    return smoothstep(maskLo_, maskHi_, harmonicField(u));
}

TectonicState PlanetTerrain::tectonicState(const Vec3& uin) const {
    Vec3 u = normalized(uin);
    TectonicState ts;
    double maxW = 0.0;
    Vec3 omegaEff = effectiveEulerVector(u, &maxW);
    ts.boundaryWeight = 1.0 - maxW;
    const double R = wgs84::R_mean * p_.radiusScale;
    ts.velocityMperMyr = cross(omegaEff, u * R);
    double minAngle = 1e9;
    for (const auto& pl : plates_) minAngle = std::min(minAngle, std::acos(clampd(dot(u, pl.center), -1.0, 1.0)));
    ts.nearestPlateAngleRad = minAngle;
    // local tangent basis
    GeoPoint gp = unitToGeodetic(u);
    Vec3 east, north;
    double sp = std::sin(gp.latDeg * kDeg), cp = std::cos(gp.latDeg * kDeg);
    double sl = std::sin(gp.lonDeg * kDeg), cl = std::cos(gp.lonDeg * kDeg);
    east = Vec3(-sl, cl, 0.0);
    north = Vec3(-sp * cl, -sp * sl, cp);
    const double eps = 0.0015; // rad (~9.6 km)
    Vec3 qNp = normalized(u + north * eps), qNm = normalized(u - north * eps);
    Vec3 qEp = normalized(u + east * eps), qEm = normalized(u - east * eps);
    auto velAt = [&](const Vec3& q) { return cross(effectiveEulerVector(q), q * R); };
    auto comps = [&](const Vec3& q, double& ve, double& vn) {
        Vec3 v = velAt(q);
        ve = dot(v, east);
        vn = dot(v, north);
    };
    double veNp, vnNp, veNm, vnNm, veEp, vnEp, veEm, vnEm;
    comps(qNp, veNp, vnNp);
    comps(qNm, veNm, vnNm);
    comps(qEp, veEp, vnEp);
    comps(qEm, veEm, vnEm);
    double d = eps * R;
    double dvN_dN = (vnNp - vnNm) / (2.0 * d);
    double dvE_dE = (veEp - veEm) / (2.0 * d);
    double dvN_dE = (vnEp - vnEm) / (2.0 * d);
    double dvE_dN = (veNp - veNm) / (2.0 * d);
    ts.divergencePerMyr = dvE_dE + dvN_dN;
    ts.convergencePerMyr = std::max(0.0, -ts.divergencePerMyr);
    ts.shearPerMyr = std::fabs(dvN_dE + dvE_dN);
    ts.vorticityPerMyr = dvN_dE - dvE_dN;
    return ts;
}

double PlanetTerrain::rawElevationFromParts(const Vec3& u, double* outContinent, double* outCrustKm) const {
    const uint64_t s = p_.seed;
    double hf = harmonicField(u);
    double c = smoothstep(maskLo_, maskHi_, hf);
    TectonicState ts = tectonicState(u);
    // strain rates typical of plate interiors ~0.005-0.02 /Myr; normalise to O(1) at active margins
    // Active plate boundaries concentrate strain over ~sigma: normalised so O(1) at active margins
    const double rateScale = 0.045;
    double conv = clampd(ts.convergencePerMyr / rateScale, 0.0, 1.15);
    double divg = clampd(-ts.divergencePerMyr / rateScale, 0.0, 1.15);
    double shear = clampd(ts.shearPerMyr / rateScale, 0.0, 1.0);
    // mid-ocean ridge buoyancy acts only in a narrow band around divergent axes
    double ridgeFactor = std::pow(clampd(-ts.divergencePerMyr / 0.08, 0.0, 1.0), 1.2);

    // --- crustal thickness [km] ---
    double Tc = p_.oceanicCrustThicknessKm + (p_.continentalCrustThicknessKm - p_.oceanicCrustThicknessKm) * c;
    Tc += p_.crustNoiseKm * c * fbm3D(u * 2.3, s + 101, 4);
    double ridgeNoise = ridgedMultifractal3D(u * 6.5, s + 202, 4);
    double collFactor = conv * (c * c + 0.22 * (1.0 - c));
    Tc += p_.collisionCrustGainKm * collFactor * (0.55 + 0.45 * ridgeNoise);
    // continental rifting thins crust slightly
    Tc -= 3.5 * divg * c;
    if (outCrustKm) *outCrustKm = Tc;
    if (outContinent) *outContinent = c;

    double rhoC = p_.oceanicCrustDensityKgM3 + (p_.continentalCrustDensityKgM3 - p_.oceanicCrustDensityKgM3) * c;
    double rhoM = p_.mantleDensityKgM3;
    double Tref = p_.continentalCrustThicknessKm;
    // Airy isostasy relative to a reference continental column at sea level
    double iso = ((rhoM - rhoC) / rhoM) * (Tc * 1000.0) - ((rhoM - p_.continentalCrustDensityKgM3) / rhoM) * (Tref * 1000.0);

    // thermal buoyancy of mid-ocean ridges (shallower young lithosphere)
    double ridge = p_.ridgeUpliftKm * 1000.0 * ridgeFactor * (1.0 - c) * (0.65 + 0.35 * fbm3D(u * 9.0, s + 303, 3));
    ridge = std::min(ridge, 3400.0 * (1.0 - c));
    double rift = -1100.0 * divg * c;

    // orogenic belt relief (ridged multifractal mountains)
    double r1 = ridgedMultifractal3D(u * 9.0, s + 404, 5);
    double relief = collFactor * (c * 2200.0 + (1.0 - c) * 700.0) * (r1 - 0.42);
    // continental hills, drainage-like valley incision, abyssal hills, seamounts, micro detail
    double hills = c * (260.0 * fbm3D(u * 3.6, s + 505, 4) + 70.0 * fbm3D(u * 14.0, s + 606, 3));
    double valley = c * (120.0 - 360.0 * std::pow(ridgedMultifractal3D(u * 24.0, s + 707, 3), 1.5));
    double abyssal = (1.0 - c) * (320.0 * fbm3D(u * 5.0, s + 808, 4) + 110.0 * fbm3D(u * 18.0, s + 909, 3));
    double micro = 25.0 * fbm3D(u * 45.0, s + 1001, 3) + 6.0 * fbm3D(u * 140.0, s + 1002, 2);
    double seamount = (1.0 - c) * 600.0 * std::pow(std::max(0.0, ridgedMultifractal3D(u * 16.0, s + 1103, 3) - 0.64), 1.2) *
                      2.5;
    double shearRidge = 120.0 * shear * c * fbm3D(u * 12.0, s + 1204, 3);
    double raw = iso + ridge + rift + relief + hills + valley + abyssal + micro + seamount + shearRidge;
    return clampd(raw, -11500.0, 9400.0);
}
double PlanetTerrain::rawElevationM(const Vec3& u) const {
    return rawElevationFromParts(normalized(u), nullptr, nullptr);
}
double PlanetTerrain::baseElevationM(const Vec3& u) const {
    return rawElevationFromParts(normalized(u), nullptr, nullptr) - seaLevelRaw_;
}
double PlanetTerrain::elevationM(double latDeg, double lonDeg) const {
    return baseElevationM(geodeticToUnit(latDeg, lonDeg));
}
double PlanetTerrain::oceanDepthM(const Vec3& u) const {
    double e = baseElevationM(u);
    return e < 0.0 ? -e : 0.0;
}
double PlanetTerrain::crustThicknessM(const Vec3& u) const {
    double km = 0.0;
    rawElevationFromParts(normalized(u), nullptr, &km);
    return km * 1000.0;
}
double PlanetTerrain::crustDensityKgM3(const Vec3& u) const {
    double c = continentalMask(normalized(u));
    return p_.oceanicCrustDensityKgM3 + (p_.continentalCrustDensityKgM3 - p_.oceanicCrustDensityKgM3) * c;
}
double PlanetTerrain::detailNoise(const Vec3& u) const {
    return fbm3D(u * 30.0, p_.detailSeed, 3);
}
void PlanetTerrain::calibrateSeaLevel() {
    if (!p_.quantileSeaLevel) {
        seaLevelRaw_ = p_.seaLevelOffsetM;
        return;
    }
    const int N = 4096;
    std::vector<double> vals(N);
    const double golden = kPi * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < N; ++i) {
        double z = 1.0 - 2.0 * (i + 0.5) / N;
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        double th = golden * i + 0.37;
        vals[i] = rawElevationFromParts(Vec3(r * std::cos(th), r * std::sin(th), z), nullptr, nullptr);
    }
    std::sort(vals.begin(), vals.end());
    double q = clampd(1.0 - p_.targetLandFraction, 0.0, 1.0) * (N - 1);
    int i0 = static_cast<int>(std::floor(q));
    int i1 = std::min(i0 + 1, N - 1);
    double t = q - i0;
    seaLevelRaw_ = vals[i0] * (1.0 - t) + vals[i1] * t;
}

// ============================================================ climate: insolation + EBM
double PlanetTerrain::solarDeclinationRad(int dayOfYear) const {
    double lam = kTwoPi * (static_cast<double>(dayOfYear) - 80.0) / 365.2422;
    double eps = p_.obliquityDeg * kDeg;
    return std::asin(clampd(std::sin(eps) * std::sin(lam), -1.0, 1.0));
}
double PlanetTerrain::dailyMeanInsolationWm2(double latDeg, int dayOfYear) const {
    double lam = kTwoPi * (static_cast<double>(dayOfYear) - 80.0) / 365.2422;
    double eps = p_.obliquityDeg * kDeg;
    double sinDec = std::sin(eps) * std::sin(lam);
    double dec = std::asin(clampd(sinDec, -1.0, 1.0));
    double cosDec = std::cos(dec);
    double nu = kTwoPi * (static_cast<double>(dayOfYear) - 3.0) / 365.2422; // perihelion ~ Jan 3
    double e = p_.eccentricity;
    double dr = std::pow((1.0 + e * std::cos(nu)) / (1.0 - e * e), 2.0); // (a/r)^2
    double phi = latDeg * kDeg;
    double sp = std::sin(phi), cp = std::cos(phi);
    double ws;
    double denom = cp * cosDec;
    if (denom < 1e-12) {
        ws = (sp * sinDec > 0.0) ? kPi : 0.0;
    } else {
        ws = std::acos(clampd(-sp * sinDec / denom, -1.0, 1.0));
    }
    double val = p_.solarConstantWm2 * dr / kPi * (ws * sp * sinDec + cp * cosDec * std::sin(ws));
    return std::max(0.0, val);
}
void PlanetTerrain::buildEbmTable() {
    const int NL = kEbmLat;
    const double dx = 2.0 / NL;
    const double dt = 86400.0;
    ebmLatSin_.resize(NL);
    for (int i = 0; i < NL; ++i) ebmLatSin_[i] = -1.0 + (i + 0.5) * dx;
    ebmTable_.assign(static_cast<size_t>(365) * NL, 0.0);
    std::vector<double> T(NL, 285.0), S(NL), a(NL), b(NL), c(NL), d(NL), Tn(NL);
    const double C = p_.heatCapacityJPerM2K;
    const double D = p_.ebmTransportD;
    const double A = p_.olrA, B = p_.olrB;
    const int spinupYears = 3;
    for (int year = 0; year < spinupYears; ++year) {
        for (int day = 1; day <= 365; ++day) {
            for (int i = 0; i < NL; ++i) {
                double lat = std::asin(ebmLatSin_[i]) / kDeg;
                S[i] = dailyMeanInsolationWm2(lat, day);
            }
            for (int i = 0; i < NL; ++i) {
                double xm = -1.0 + i * dx, xp = -1.0 + (i + 1) * dx;
                double fm = 1.0 - xm * xm, fp = 1.0 - xp * xp;
                double cm = D * fm / (dx * dx);
                double cp = D * fp / (dx * dx);
                double ice = smoothstep(p_.iceAlbedoStartK, p_.iceAlbedoEndK, T[i]);
                double alb = p_.albedoWarm + (p_.albedoIce - p_.albedoWarm) * ice;
                double rhs = C / dt * T[i] + S[i] * (1.0 - alb) - A + B * 273.15;
                a[i] = -cm;
                c[i] = -cp;
                b[i] = C / dt + B + cm + cp;
                d[i] = rhs;
            }
            // Thomas algorithm
            for (int i = 1; i < NL; ++i) {
                double w = a[i] / b[i - 1];
                b[i] -= w * c[i - 1];
                d[i] -= w * d[i - 1];
            }
            Tn[NL - 1] = d[NL - 1] / b[NL - 1];
            for (int i = NL - 2; i >= 0; --i) Tn[i] = (d[i] - c[i] * Tn[i + 1]) / b[i];
            T = Tn;
            if (year == spinupYears - 1) {
                for (int i = 0; i < NL; ++i) ebmTable_[static_cast<size_t>(day - 1) * NL + i] = T[i];
            }
        }
    }
    ebmAnnualMean_.assign(NL, 0.0);
    for (int i = 0; i < NL; ++i) {
        double sum = 0.0;
        for (int day = 0; day < 365; ++day) sum += ebmTable_[static_cast<size_t>(day) * NL + i];
        ebmAnnualMean_[i] = sum / 365.0;
    }
}
double PlanetTerrain::ebmTemperatureK(double latDeg, int dayOfYear) const {
    int day = std::clamp(dayOfYear, 1, 365);
    double x = clampd(std::sin(latDeg * kDeg), -1.0, 1.0);
    double f = (x + 1.0) * (0.5 * kEbmLat) - 0.5;
    f = clampd(f, 0.0, static_cast<double>(kEbmLat - 1));
    int i = static_cast<int>(std::floor(f));
    int i1 = std::min(i + 1, kEbmLat - 1);
    double t = f - i;
    const double* row = &ebmTable_[static_cast<size_t>(day - 1) * kEbmLat];
    return row[i] * (1.0 - t) + row[i1] * t;
}
double PlanetTerrain::oceanSurfaceTempK(double latDeg, int dayOfYear) const {
    return ebmTemperatureK(latDeg, dayOfYear);
}
double PlanetTerrain::surfaceTemperatureK(const Vec3& u, int dayOfYear) const {
    GeoPoint gp = unitToGeodetic(u);
    double elev = baseElevationM(u);
    return ebmTemperatureK(gp.latDeg, dayOfYear) - p_.lapseRateKPerM * std::max(0.0, elev);
}
double PlanetTerrain::annualMeanTemperatureK(const Vec3& u) const {
    static const int midDays[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    GeoPoint gp = unitToGeodetic(u);
    double elev = baseElevationM(u);
    double s = 0.0;
    for (int m = 0; m < 12; ++m) s += ebmTemperatureK(gp.latDeg, midDays[m]);
    return s / 12.0 - p_.lapseRateKPerM * std::max(0.0, elev);
}
double PlanetTerrain::columnWaterVaporM(const Vec3& u) const {
    GeoPoint gp = unitToGeodetic(u);
    double x = clampd(std::sin(gp.latDeg * kDeg), -1.0, 1.0);
    double f = clampd((x + 1.0) * (0.5 * kEbmLat) - 0.5, 0.0, static_cast<double>(kEbmLat - 1));
    int i = static_cast<int>(std::floor(f));
    int i1 = std::min(i + 1, kEbmLat - 1);
    double t = f - i;
    double Tsea = ebmAnnualMean_[i] * (1.0 - t) + ebmAnnualMean_[i1] * t;
    double Tc = clampd(Tsea - 273.15, -40.0, 55.0);
    // Buck (1981) saturation vapour pressure over water [Pa]
    double es = 611.21 * std::exp((18.678 - Tc / 234.5) * (Tc / (257.14 + Tc)));
    double q = 0.622 * es / (101325.0 - 0.378 * es); // saturation specific humidity at sea-level pressure
    return 1.2e-3 * q * p_.moistureScaleHeightM;    // rho_air/rho_water * q * H_q [m]
}

// ============================================================ zonal precipitation + orography
void PlanetTerrain::zonalPrecipSetup() {
    const int N = 721;
    zonalProfile_.assign(N, 0.0);
    auto rawProfile = [](double latDeg) {
        double a = std::fabs(latDeg);
        double itcz = std::exp(-(a / 8.5) * (a / 8.5));
        double mid = std::exp(-((a - 48.0) / 13.0) * ((a - 48.0) / 13.0));
        double sub = std::exp(-((a - 22.0) / 8.0) * ((a - 22.0) / 8.0));
        return std::max(0.08, 0.32 + 2.55 * itcz + 1.15 * mid - 0.14 * sub);
    };
    for (int i = 0; i < N; ++i) zonalProfile_[i] = rawProfile(-90.0 + i * 0.25);
    // area-weighted mean over the sphere: integral_{-1}^{1} p(x) dx / 2
    double sum = 0.0;
    const int M = 3600;
    for (int k = 0; k < M; ++k) {
        double x = -1.0 + 2.0 * (k + 0.5) / M;
        double lat = std::asin(x) / kDeg;
        double idx = (lat + 90.0) / 0.25;
        int i0 = std::clamp(static_cast<int>(idx), 0, N - 2);
        double t = clampd(idx - i0, 0.0, 1.0);
        sum += zonalProfile_[i0] * (1.0 - t) + zonalProfile_[i0 + 1] * t;
    }
    zonalProfileMean_ = sum / M;
    for (double& v : zonalProfile_) v /= zonalProfileMean_;
}
double PlanetTerrain::zonalPrecipProfile(double latDeg) const {
    double idx = (clampd(latDeg, -90.0, 90.0) + 90.0) / 0.25;
    int i0 = std::clamp(static_cast<int>(idx), 0, static_cast<int>(zonalProfile_.size()) - 2);
    double t = clampd(idx - i0, 0.0, 1.0);
    return zonalProfile_[i0] * (1.0 - t) + zonalProfile_[i0 + 1] * t;
}
double PlanetTerrain::orographicPrecipMPerYr(const Vec3& uin, double* moistureRemaining) const {
    Vec3 u = normalized(uin);
    GeoPoint gp = unitToGeodetic(u);
    double latRad = gp.latDeg * kDeg;
    LocalFrame f = localFrameAt(gp.latDeg, gp.lonDeg, 0.0);
    // diagnostic surface wind: easterly trades (|lat|<30), westerlies (30-60), polar easterlies; smooth sin(6 lat)
    double ue = -p_.windSpeedMps * std::sin(6.0 * latRad);
    double vn = -p_.driftWindMps * std::sin(4.0 * latRad);
    Vec3 wind = f.east * ue + f.north * vn;
    double speed = length(wind);
    if (speed < 0.05) {
        if (moistureRemaining) *moistureRemaining = 1.0;
        return 0.0;
    }
    Vec3 back = normalized(wind * -1.0);
    const int STEPS = 10;
    const double dx = 20000.0; // 20 km steps -> 200 km upwind fetch
    const double dAng = dx / wgs84::R_mean;
    double z[STEPS + 1];
    for (int k = 0; k <= STEPS; ++k) {
        double ang = k * dAng;
        Vec3 p = normalized(u * std::cos(ang) + back * std::sin(ang));
        z[k] = baseElevationM(p);
    }
    double M = 1.0;
    double localMprev = 1.0, localF = 0.0;
    const double Hq = p_.moistureScaleHeightM;
    const double eff = p_.orographicEfficiency;
    for (int k = STEPS; k >= 1; --k) {
        double dz = z[k - 1] - z[k];
        if (k == 1) localMprev = M;
        if (dz > 0.0) {
            double fr = 1.0 - std::exp(-eff * dz / Hq);
            if (k == 1) localF = fr;
            M *= (1.0 - fr);
        }
        // background synoptic rainout along the fetch [1/m]
        M *= std::exp(-dx / p_.moistureDepletionLengthM);
        // ocean surface re-saturates the air column
        if (z[k - 1] < 0.0) {
            M = 1.0;
            if (k == 1) localMprev = 1.0;
        }
    }
    double W0 = columnWaterVaporM(u); // precipitable water over the source latitude
    double Poro = p_.orographicCoupling * W0 * localMprev * localF * speed / dx * kSecPerYear;
    if (moistureRemaining) *moistureRemaining = clampd(M, 0.0, 1.0);
    return std::max(0.0, Poro);
}
double PlanetTerrain::annualPrecipitationMPerYr(const Vec3& u) const {
    GeoPoint gp = unitToGeodetic(u);
    double M = 1.0;
    double Poro = orographicPrecipMPerYr(u, &M);
    double P = zonalPrecipProfile(gp.latDeg) * (0.35 + 0.65 * M) + Poro;
    return std::max(0.0, P * p_.precipitationScale);
}
double PlanetTerrain::monthlyPrecipitationMPerYr(const Vec3& u, int month) const {
    static const int midDays[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    int m = std::clamp(month, 0, 11);
    GeoPoint gp = unitToGeodetic(u);
    double Pann = annualPrecipitationMPerYr(u);
    double g[12];
    double sum = 0.0;
    for (int k = 0; k < 12; ++k) {
        double lam = kTwoPi * (midDays[k] - 80.0) / 365.2422;
        double shiftDeg = 10.0 * std::sin(lam); // ITCZ follows solar declination (~ +-10 deg)
        g[k] = zonalPrecipProfile(gp.latDeg - shiftDeg);
        sum += g[k];
    }
    return Pann * g[m] / std::max(sum, 1e-12);
}

// ============================================================ Koppen-Geiger classification
const char* koppenCode(KoppenClimate k) {
    switch (k) {
        case KoppenClimate::Af: return "Af"; case KoppenClimate::Am: return "Am"; case KoppenClimate::Aw: return "Aw";
        case KoppenClimate::BWh: return "BWh"; case KoppenClimate::BWk: return "BWk";
        case KoppenClimate::BSh: return "BSh"; case KoppenClimate::BSk: return "BSk";
        case KoppenClimate::Csa: return "Csa"; case KoppenClimate::Csb: return "Csb"; case KoppenClimate::Csc: return "Csc";
        case KoppenClimate::Cwa: return "Cwa"; case KoppenClimate::Cwb: return "Cwb"; case KoppenClimate::Cwc: return "Cwc";
        case KoppenClimate::Cfa: return "Cfa"; case KoppenClimate::Cfb: return "Cfb"; case KoppenClimate::Cfc: return "Cfc";
        case KoppenClimate::Dsa: return "Dsa"; case KoppenClimate::Dsb: return "Dsb"; case KoppenClimate::Dsc: return "Dsc"; case KoppenClimate::Dsd: return "Dsd";
        case KoppenClimate::Dwa: return "Dwa"; case KoppenClimate::Dwb: return "Dwb"; case KoppenClimate::Dwc: return "Dwc"; case KoppenClimate::Dwd: return "Dwd";
        case KoppenClimate::Dfa: return "Dfa"; case KoppenClimate::Dfb: return "Dfb"; case KoppenClimate::Dfc: return "Dfc"; case KoppenClimate::Dfd: return "Dfd";
        case KoppenClimate::ET: return "ET"; case KoppenClimate::EF: return "EF";
        default: return "??";
    }
}
KoppenClimate classifyKoppen(const double monthlyTempC[12], const double monthlyPrecipMm[12], double latDeg) {
    // Peel et al. (2007) Table 1 (Hydrol. Earth Syst. Sci. 11, 1633-1644), implemented verbatim.
    double tmax = -1e9, tmin = 1e9, tsum = 0.0, psum = 0.0, pmin = 1e9;
    for (int m = 0; m < 12; ++m) {
        tmax = std::max(tmax, monthlyTempC[m]);
        tmin = std::min(tmin, monthlyTempC[m]);
        tsum += monthlyTempC[m];
        psum += monthlyPrecipMm[m];
        pmin = std::min(pmin, monthlyPrecipMm[m]);
    }
    double tann = tsum / 12.0;
    // Summer half-year: Apr-Sep (indices 3..8) in the NH, Oct-Mar in the SH (Peel et al. 2007).
    bool north = latDeg >= 0.0;
    double pSummer = 0.0, pWinter = 0.0;
    double psDriest = 1e9, psWettest = -1e9; // summer-month precipitation min / max [mm]
    double pwDriest = 1e9, pwWettest = -1e9; // winter-month precipitation min / max [mm]
    for (int m = 0; m < 12; ++m) {
        bool summerMonth = north ? (m >= 3 && m <= 8) : (m >= 9 || m <= 2);
        double pm = monthlyPrecipMm[m];
        if (summerMonth) {
            pSummer += pm;
            psDriest = std::min(psDriest, pm);
            psWettest = std::max(psWettest, pm);
        } else {
            pWinter += pm;
            pwDriest = std::min(pwDriest, pm);
            pwWettest = std::max(pwWettest, pm);
        }
    }
    int warmMonths = 0;
    for (int m = 0; m < 12; ++m) if (monthlyTempC[m] >= 10.0) ++warmMonths;
    // Arid climates (B) MUST be evaluated before A/C/D/E: Peel et al. (2007, p. 1638) notes
    // that every location satisfying the B criteria also satisfies one of A/C/D/E, so B is
    // identified first. MAP < 10 * P_threshold, P_threshold = 2*MAT + 28 (>=70% summer rain),
    // + 0 (>=70% winter rain), + 14 otherwise (Peel et al. 2007 Table 1).
    double pth = 2.0 * tann;
    if (psum > 0.0) {
        if (pSummer >= 0.70 * psum) pth += 28.0;
        else if (pWinter >= 0.70 * psum) pth += 0.0;
        else pth += 14.0;
    } else {
        pth += 14.0;
    }
    if (psum < 10.0 * pth) {
        if (psum >= 5.0 * pth) return (tann >= 18.0) ? KoppenClimate::BSh : KoppenClimate::BSk;
        return (tann >= 18.0) ? KoppenClimate::BWh : KoppenClimate::BWk;
    }
    // Polar climates (E): T_hot <= 10 C (Peel Table 1; C and D require T_hot > 10 C);
    // ET if warmest month > 0 C, else EF.
    if (tmax <= 10.0) return tmax > 0.0 ? KoppenClimate::ET : KoppenClimate::EF;
    // Tropical climates (A): coldest month >= 18 C.
    if (tmin >= 18.0) {
        if (pmin >= 60.0) return KoppenClimate::Af;
        if (psum >= 25.0 * (100.0 - pmin)) return KoppenClimate::Am;
        return KoppenClimate::Aw;
    }
    // Precipitation seasonality (Peel Table 1, exact dry-month definitions):
    //   s: P_sd < 40 mm AND P_sd < (1/3) * P_ww (P_sd = driest summer month, P_ww = wettest winter month)
    //   w: P_wd < (1/10) * P_sw            (P_wd = driest winter month, P_sw = wettest summer month)
    bool summerDry = (psDriest < 40.0 && psDriest < pwWettest / 3.0);
    bool winterDry = (pwDriest < psWettest / 10.0);
    // Both-dry-season tie-break (Peel et al. 2007, sec. 2, p. 1638): when both the s and w
    // criteria are satisfied, compare the six-month summer and winter precipitation totals;
    // assign w if summer > winter, otherwise s.
    bool useSummerDry = summerDry && !(winterDry && pSummer > pWinter);
    bool useWinterDry = winterDry && !useSummerDry;
    // Third letter: a (T_hot >= 22 C), b (T_hot < 22 and >=4 months >= 10 C),
    // c (T_hot < 22 and <4 months >= 10 C). The enum lays out each family as a,b,c in order.
    auto abcLetter = [&](int base) {
        if (tmax >= 22.0) return static_cast<KoppenClimate>(base);
        if (warmMonths >= 4) return static_cast<KoppenClimate>(base + 1);
        return static_cast<KoppenClimate>(base + 2);
    };
    if (tmin > 0.0) {
        // Temperate climates (C): T_hot > 10 C and 0 < T_cold < 18 C (Peel et al. 2007 Table 1).
        // Note: the -3 C / 18 C C/D boundary is Kottek et al. (2006), NOT Peel et al. (2007).
        if (useSummerDry) return abcLetter(static_cast<int>(KoppenClimate::Csa));
        if (useWinterDry) return abcLetter(static_cast<int>(KoppenClimate::Cwa));
        return abcLetter(static_cast<int>(KoppenClimate::Cfa));
    }
    // Continental climates (D): T_hot > 10 C and T_cold <= 0 C (Peel et al. 2007 Table 1).
    // d (T_cold <= -38 C) replaces a/b/c for ALL D climates (Dfd/Dsd/Dwd ...).
    if (tmin <= -38.0) {
        if (useSummerDry) return KoppenClimate::Dsd;
        if (useWinterDry) return KoppenClimate::Dwd;
        return KoppenClimate::Dfd;
    }
    if (useSummerDry) return abcLetter(static_cast<int>(KoppenClimate::Dsa));
    if (useWinterDry) return abcLetter(static_cast<int>(KoppenClimate::Dwa));
    return abcLetter(static_cast<int>(KoppenClimate::Dfa));
}
const char* biomeName(Biome b) {
    switch (b) {
        case Biome::Ocean: return "Ocean"; case Biome::SeaIce: return "SeaIce"; case Biome::IceCap: return "IceCap";
        case Biome::Tundra: return "Tundra"; case Biome::Taiga: return "Taiga"; case Biome::BorealForest: return "BorealForest";
        case Biome::TemperateForest: return "TemperateForest"; case Biome::TemperateGrassland: return "TemperateGrassland";
        case Biome::MediterraneanShrub: return "MediterraneanShrub"; case Biome::SemiAridSteppe: return "SemiAridSteppe";
        case Biome::Desert: return "Desert"; case Biome::ColdDesert: return "ColdDesert"; case Biome::Savanna: return "Savanna";
        case Biome::TropicalSeasonalForest: return "TropicalSeasonalForest"; case Biome::TropicalRainforest: return "TropicalRainforest";
        case Biome::Alpine: return "Alpine"; default: return "Unknown";
    }
}
Biome biomeFromKoppen(KoppenClimate k, double elevationM) {
    if (elevationM > 3500.0 && k != KoppenClimate::EF) return Biome::Alpine;
    switch (k) {
        case KoppenClimate::Af: case KoppenClimate::Am: return Biome::TropicalRainforest;
        case KoppenClimate::Aw: return Biome::Savanna;
        case KoppenClimate::BWh: return Biome::Desert;
        case KoppenClimate::BWk: return Biome::ColdDesert;
        case KoppenClimate::BSh: case KoppenClimate::BSk: return Biome::SemiAridSteppe;
        case KoppenClimate::Csa: case KoppenClimate::Csb: case KoppenClimate::Csc: return Biome::MediterraneanShrub;
        case KoppenClimate::Cfa: case KoppenClimate::Cfb: case KoppenClimate::Cfc:
        case KoppenClimate::Cwa: case KoppenClimate::Cwb: case KoppenClimate::Cwc: return Biome::TemperateForest;
        case KoppenClimate::Dfa: case KoppenClimate::Dfb: case KoppenClimate::Dsa: case KoppenClimate::Dsb:
        case KoppenClimate::Dwa: case KoppenClimate::Dwb: return Biome::BorealForest;
        case KoppenClimate::Dfc: case KoppenClimate::Dfd: case KoppenClimate::Dsc: case KoppenClimate::Dsd:
        case KoppenClimate::Dwc: case KoppenClimate::Dwd: return Biome::Taiga;
        case KoppenClimate::ET: return Biome::Tundra;
        case KoppenClimate::EF: return Biome::IceCap;
        default: return Biome::TemperateForest;
    }
}

double PlanetTerrain::referenceET0M(const Vec3& u) const {
    static const int midDays[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    static const int daysInMonth[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    GeoPoint gp = unitToGeodetic(u);
    double elev = baseElevationM(u);
    double total = 0.0;
    const double diurnalRangeK = 12.0; // representative land diurnal range for Hargreaves (1985)
    for (int m = 0; m < 12; ++m) {
        double tmeanC = ebmTemperatureK(gp.latDeg, midDays[m]) - p_.lapseRateKPerM * std::max(0.0, elev) - 273.15;
        double raMJ = dailyMeanInsolationWm2(gp.latDeg, midDays[m]) * 86400.0 / 1.0e6;
        double raMm = raMJ * 0.408; // 1 MJ/m^2 = 0.408 mm evaporation (lambda = 2.45 MJ/kg)
        double et0mm = 0.0023 * (std::max(tmeanC, -5.0) + 17.8) * std::sqrt(diurnalRangeK) * raMm;
        total += std::max(0.0, et0mm) * daysInMonth[m] / 1000.0;
    }
    return total;
}
double PlanetTerrain::openWaterEvaporationMPerYr(const Vec3& u) const {
    // Priestley & Taylor (1972) equilibrium evaporation with net radiation from a water surface:
    //   Rn = (1 - albedo) * S + Lin - Lout, Lin from Brutsaert (1975) clear-sky emissivity, Lout = 0.97 sigma T^4.
    //   E = 1.26 * Delta/(Delta + gamma) * Rn / lambda_v  [kg/m^2/s == mm/s]
    static const int midDays[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    GeoPoint gp = unitToGeodetic(u);
    const double sigma = 5.670374419e-8;
    const double lambdaV = 2.45e6; // latent heat of vaporisation [J/kg]
    const double gamma = 0.0665;   // psychrometric constant [kPa/K] at 101.3 kPa
    auto esKPa = [](double tK) {
        double tc = clampd(tK - 273.15, -45.0, 60.0);
        return 0.61121 * std::exp((18.678 - tc / 234.5) * (tc / (257.14 + tc)));
    };
    double sum = 0.0;
    for (int m = 0; m < 12; ++m) {
        double T = ebmTemperatureK(gp.latDeg, midDays[m]);
        double es = esKPa(T);
        double ea = 0.75 * es; // representative near-surface relative humidity 75%
        double epsA = clampd(1.24 * std::pow(std::max(ea * 10.0 / T, 1e-8), 1.0 / 7.0), 0.30, 1.0); // [ea in hPa]
        double Lin = epsA * sigma * std::pow(T, 4);
        double Lout = 0.97 * sigma * std::pow(T, 4);
        // all-sky atmospheric shortwave transmittance ~0.68 (Earth surface radiation budget, Kiehl & Trenberth 1997)
        double S = 0.68 * dailyMeanInsolationWm2(gp.latDeg, midDays[m]);
        double Rn = S * (1.0 - 0.06) + Lin - Lout;
        if (Rn <= 0.0) continue;
        double delta = (esKPa(T + 0.5) - esKPa(T - 0.5)) / 1.0; // slope of e_s(T) [kPa/K]
        double Epp = 1.26 * delta / (delta + gamma) * Rn / lambdaV; // kg/m^2/s (mm/s)
        sum += Epp * kSecPerYear / 1000.0; // per month averaged over a year-scaled day => m/yr contribution/12
    }
    return std::max(0.0, sum / 12.0);
}
ClimateSummary PlanetTerrain::climateSummary(const Vec3& uin) const {
    Vec3 u = normalized(uin);
    ClimateSummary cs;
    GeoPoint gp = unitToGeodetic(u);
    cs.latDeg = gp.latDeg;
    cs.lonDeg = gp.lonDeg;
    cs.elevationM = baseElevationM(u);
    static const int midDays[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    double tsum = 0.0;
    for (int m = 0; m < 12; ++m) {
        double tK = ebmTemperatureK(gp.latDeg, midDays[m]) - p_.lapseRateKPerM * std::max(0.0, cs.elevationM);
        cs.monthlyTempC[m] = tK - 273.15;
        tsum += cs.monthlyTempC[m];
    }
    cs.annualTempK = tsum / 12.0 + 273.15;
    cs.annualPrecipM = annualPrecipitationMPerYr(u);
    double g[12], gsum = 0.0;
    for (int k = 0; k < 12; ++k) {
        double lam = kTwoPi * (midDays[k] - 80.0) / 365.2422;
        g[k] = zonalPrecipProfile(gp.latDeg - 10.0 * std::sin(lam));
        gsum += g[k];
    }
    for (int m = 0; m < 12; ++m) cs.monthlyPrecipMm[m] = cs.annualPrecipM * 1000.0 * g[m] / std::max(gsum, 1e-12);
    cs.petAnnualM = referenceET0M(u);
    cs.aridityIndex = cs.annualPrecipM / std::max(cs.petAnnualM, 1e-6);
    cs.koppen = classifyKoppen(cs.monthlyTempC, cs.monthlyPrecipMm, gp.latDeg);
    if (cs.elevationM < 0.0) {
        cs.biome = (cs.annualTempK < 271.15) ? Biome::SeaIce : Biome::Ocean;
    } else {
        cs.biome = biomeFromKoppen(cs.koppen, cs.elevationM);
    }
    return cs;
}
KoppenClimate PlanetTerrain::classifyKoppenAt(const Vec3& u) const { return climateSummary(u).koppen; }

// ============================================================ soil
const char* soilTextureName(SoilTexture t) {
    switch (t) {
        case SoilTexture::Sand: return "Sand"; case SoilTexture::LoamySand: return "LoamySand";
        case SoilTexture::SandyLoam: return "SandyLoam"; case SoilTexture::Loam: return "Loam";
        case SoilTexture::SiltLoam: return "SiltLoam"; case SoilTexture::Silt: return "Silt";
        case SoilTexture::SandyClayLoam: return "SandyClayLoam"; case SoilTexture::ClayLoam: return "ClayLoam";
        case SoilTexture::SiltyClayLoam: return "SiltyClayLoam"; case SoilTexture::SandyClay: return "SandyClay";
        case SoilTexture::SiltyClay: return "SiltyClay"; case SoilTexture::Clay: return "Clay";
        default: return "Unknown";
    }
}
SoilTexture classifySoilTexture(double sandFrac, double clayFrac, double siltFrac) {
    // Exact USDA-NRCS Soil Survey Manual texture triangle (fractions normalised to 1).
    // Boundary equations (% sand/clay/silt):
    //   Sand:            silt + 1.5*clay < 15
    //   Loamy sand:      silt + 1.5*clay >= 15 and silt + 2*clay < 30
    //   Clay:            clay >= 40, sand <= 45, silt <= 40
    //   Silty clay:      clay >= 40, silt >= 40
    //   Sandy clay:      clay >= 35, sand >= 45
    //   Clay loam:       clay 27-40, sand 20-45
    //   Silty clay loam: clay 27-40, sand < 20
    //   Sandy clay loam: clay 20-35, sand >= 45, silt < 28
    //   Loam:            clay 7-27, sand 23-52, silt 28-50
    //   Silt loam:       silt >= 50, clay < 27 (after Silt)
    //   Silt:            silt >= 80, clay < 12
    //   Sandy loam:      (clay 7-20, sand > 52, silt+2*clay >= 30) OR
    //                    (clay < 7, silt < 50, sand >= 43)
    double ssum = std::max(1e-9, sandFrac + clayFrac + siltFrac);
    double sand = sandFrac / ssum, clay = clayFrac / ssum, silt = siltFrac / ssum;
    if (silt + 1.5 * clay < 0.15) return SoilTexture::Sand;
    if (silt + 2.0 * clay < 0.30) return SoilTexture::LoamySand;
    if (clay >= 0.40) {
        if (sand >= 0.45) return SoilTexture::SandyClay;
        if (silt >= 0.40) return SoilTexture::SiltyClay;
        return SoilTexture::Clay;
    }
    if (clay >= 0.35 && sand >= 0.45) return SoilTexture::SandyClay;
    if (clay >= 0.27) {
        if (sand < 0.20) return SoilTexture::SiltyClayLoam;
        if (sand <= 0.45) return SoilTexture::ClayLoam;
        return SoilTexture::SandyClayLoam; // clay 27-35, sand > 45 => silt < 28
    }
    if (clay >= 0.20 && sand >= 0.45 && silt < 0.28) return SoilTexture::SandyClayLoam;
    if (silt >= 0.80 && clay < 0.12) return SoilTexture::Silt;
    if (silt >= 0.50) return SoilTexture::SiltLoam;
    if (clay >= 0.07 && sand >= 0.23 && sand <= 0.52 && silt >= 0.28 && silt <= 0.50)
        return SoilTexture::Loam;
    if (clay < 0.07 && silt < 0.50 && sand >= 0.43) return SoilTexture::SandyLoam;
    if (clay >= 0.07 && clay < 0.20 && sand > 0.52) return SoilTexture::SandyLoam;
    // Residual corner (floating-point boundary rounding at clay=7%/sand=52%): nearest class.
    if (clay < 0.20) return SoilTexture::SandyLoam;
    if (silt >= 0.50) return SoilTexture::SiltLoam;
    return SoilTexture::Loam;
}
SoilTextureParams soilTextureParams(SoilTexture t) {
    // Carsel & Parrish (1988), Water Resour. Res. 24(5), Table 1 (van Genuchten-Mualem parameters).
    // alpha converted cm^-1 -> m^-1 (x100), Ks cm/day -> m/s (x 0.01/86400), bulk density [kg/m^3].
    struct Row { double thetaR, thetaS, alphaCm, n, ksCmDay, bulk; };
    static const Row table[12] = {
        {0.045, 0.43, 0.145, 2.68, 712.8, 1520}, // Sand
        {0.057, 0.41, 0.124, 2.28, 350.2, 1520}, // Loamy sand
        {0.065, 0.41, 0.075, 1.89, 106.1, 1560}, // Sandy loam
        {0.078, 0.43, 0.036, 1.56, 24.96, 1420}, // Loam
        {0.067, 0.45, 0.020, 1.41, 10.80, 1340}, // Silt loam
        {0.034, 0.46, 0.016, 1.37, 6.00, 1260},  // Silt
        {0.100, 0.39, 0.059, 1.48, 31.44, 1590}, // Sandy clay loam
        {0.095, 0.41, 0.019, 1.31, 6.24, 1390},  // Clay loam
        {0.089, 0.43, 0.010, 1.23, 1.68, 1420},  // Silty clay loam
        {0.100, 0.38, 0.027, 1.23, 2.88, 1600},  // Sandy clay
        {0.070, 0.36, 0.005, 1.09, 0.48, 1470},  // Silty clay
        {0.068, 0.38, 0.008, 1.09, 4.80, 1380},  // Clay
    };
    int idx = std::clamp(static_cast<int>(t), 0, 11);
    const Row& r = table[idx];
    SoilTextureParams p;
    p.thetaR = r.thetaR;
    p.thetaS = r.thetaS;
    p.alphaPerM = r.alphaCm * 100.0;
    p.nVanGenuchten = r.n;
    p.ksMps = r.ksCmDay * 0.01 / 86400.0;
    p.bulkDensityKgM3 = r.bulk;
    return p;
}
double vanGenuchtenTheta(const SoilTextureParams& p, double suctionHeadM) {
    double h = std::fabs(suctionHeadM);
    double m = 1.0 - 1.0 / p.nVanGenuchten;
    double denom = std::pow(1.0 + std::pow(p.alphaPerM * h, p.nVanGenuchten), m);
    return p.thetaR + (p.thetaS - p.thetaR) / denom;
}
SoilProperties PlanetTerrain::soilAt(const Vec3& uin) const {
    Vec3 u = normalized(uin);
    ClimateSummary cs = climateSummary(u);
    SoilProperties sp;
    double T = cs.annualTempK - 273.15;
    double P = cs.annualPrecipM;
    double elev = cs.elevationM;
    // local slope from finite differences (~1 km baseline)
    GeoPoint gp = unitToGeodetic(u);
    const double d = 0.01;
    double eN = elevationM(gp.latDeg + d, gp.lonDeg);
    double eS = elevationM(gp.latDeg - d, gp.lonDeg);
    double eE = elevationM(gp.latDeg, gp.lonDeg + d / std::max(0.1, std::cos(gp.latDeg * kDeg)));
    double eW = elevationM(gp.latDeg, gp.lonDeg - d / std::max(0.1, std::cos(gp.latDeg * kDeg)));
    double dzdx = (eE - eW) / (2.0 * metersPerDegreeLon(gp.latDeg) * d);
    double dzdy = (eN - eS) / (2.0 * metersPerDegreeLat(gp.latDeg) * d);
    double slope = std::sqrt(dzdx * dzdx + dzdy * dzdy);

    double wet = clampd(P / (P + 0.8), 0.0, 1.0);
    double warm = clampd((T + 5.0) / 35.0, 0.0, 1.0);
    // pedogenesis: chemical weathering (clay) grows with warmth and moisture; sand with aridity
    double clay = clampd(0.06 + 0.30 * wet * warm + 0.10 * wet + 0.05 * (1.0 - warm), 0.03, 0.62);
    double sand = clampd(0.72 - 0.30 * wet + 0.16 * (1.0 - warm) - 0.30 * clay + 0.10 * std::max(0.0, 1.0 - cs.aridityIndex), 0.04, 0.95 - clay);
    double silt = clampd(1.0 - clay - sand, 0.02, 1.0);
    double ssum = clay + sand + silt;
    clay /= ssum; sand /= ssum; silt /= ssum;
    sp.sandFrac = sand; sp.clayFrac = clay; sp.siltFrac = silt;
    sp.texture = classifySoilTexture(sand, clay, silt);
    SoilTextureParams tp = soilTextureParams(sp.texture);
    sp.bulkDensityKgM3 = tp.bulkDensityKgM3;
    sp.porosity = 1.0 - tp.bulkDensityKgM3 / 2650.0;
    sp.fieldCapacity = vanGenuchtenTheta(tp, 3.367);  // 33 kPa
    sp.wiltingPoint = vanGenuchtenTheta(tp, 153.0);   // 1500 kPa
    sp.saturatedConductivityMps = tp.ksMps;
    // HEURISTIC climosequence proxies (NOT measured or calibrated data): qualitative
    // pedogenesis trends after Jenny (1941) state factors -- deeper soils with higher
    // precipitation and warmth, thinner on steep slopes; organic matter increases with
    // precipitation and decreases with temperature (decomposition) and slope (erosion);
    // pH decreases with leaching (precipitation) and temperature, increases with clay.
    // Values are bounded to plausible agricultural ranges and labelled as heuristic.
    sp.depthM = clampd(p_.baseSoilDepthM + 0.9 * std::sqrt(std::max(0.0, P)) * (0.5 + 0.5 * warm) -
                           1.6 * clampd(slope - 0.55, 0.0, 1.5) + 0.25 * (1.0 - warm),
                       0.02, 4.0);
    double pclim = clampd(P, 0.0, 4.0);
    sp.organicMatterKgKg = clampd(0.008 + 0.085 * (1.0 - std::exp(-1.8 * pclim)) * std::exp(-std::max(T, 0.0) / 18.0) *
                                            (1.0 - 0.5 * clampd(slope, 0.0, 1.0)),
                                  0.003, 0.35);
    sp.ph = clampd(8.3 - 2.4 * (P / (P + 0.9)) - 0.018 * std::max(T, -5.0) + 0.5 * (1.0 - clay), 4.0, 8.6);
    (void)elev;
    return sp;
}

// ============================================================ PlanetTerrain streaming
std::vector<TileKey> PlanetTerrain::buildVisibleTiles(const CameraView& cam, const DetailParams& dp) const {
    return tl::phys::buildVisibleTiles(cam, dp, p_.detailSeed);
}
std::vector<TileKey> PlanetTerrain::selectTilesForRegion(const GeoRegion& region, const CameraView& cam,
                                                         const DetailParams& dp) const {
    return tl::phys::selectTilesForRegion(region, cam, dp, p_.detailSeed);
}
DetailSignal PlanetTerrain::detailSignal(const TileKey& key, const CameraView& cam, const DetailParams& dp) const {
    return computeDetailSignal(key, cam, dp, p_.detailSeed);
}
double PlanetTerrain::elevationOnTile(const TileKey& key, double u, double v) const {
    return baseElevationM(tileLocalToDirection(key, u, v));
}
HeightGrid PlanetTerrain::extractPatch(const GeoBounds& bounds, int nx, int ny) const {
    HeightGrid g = makeLatLonGrid(nx, ny, bounds.latMinDeg, bounds.latMaxDeg, bounds.lonMinDeg, bounds.lonMaxDeg);
    for (int iy = 0; iy < ny; ++iy) {
        double lat = g.latDegAt(iy);
        for (int ix = 0; ix < nx; ++ix) {
            g.at(ix, iy) = elevationM(lat, g.lonDegAt(ix));
        }
    }
    return g;
}
// ============================================================ serialization / determinism
namespace {
bool hostIsLittleEndian() {
    const uint16_t one = 1;
    uint8_t firstByte = 0;
    std::memcpy(&firstByte, &one, 1);
    return firstByte == 1;
}
// Explicit little-endian wire encoding (portable across host endianness; assumes IEEE-754
// binary64 for double and two's-complement integers, as on all supported targets).
template <class T>
void putPOD(std::vector<uint8_t>& b, const T& v) {
    static_assert(std::is_trivially_copyable<T>::value, "putPOD requires trivially copyable T");
    uint8_t tmp[sizeof(T)];
    std::memcpy(tmp, &v, sizeof(T));
    if (!hostIsLittleEndian()) std::reverse(tmp, tmp + sizeof(T));
    b.insert(b.end(), tmp, tmp + sizeof(T));
}
template <class T>
bool getPOD(const std::vector<uint8_t>& b, size_t& off, T& v) {
    static_assert(std::is_trivially_copyable<T>::value, "getPOD requires trivially copyable T");
    if (off + sizeof(T) > b.size()) return false;
    uint8_t tmp[sizeof(T)];
    std::memcpy(tmp, b.data() + off, sizeof(T));
    if (!hostIsLittleEndian()) std::reverse(tmp, tmp + sizeof(T));
    std::memcpy(&v, tmp, sizeof(T));
    off += sizeof(T);
    return true;
}
void fnv1a(uint64_t& h, const void* data, size_t n) {
    const uint8_t* p = static_cast<const uint8_t*>(data);
    for (size_t i = 0; i < n; ++i) {
        h ^= p[i];
        h *= 0x100000001B3ULL;
    }
}
} // namespace
std::vector<uint8_t> PlanetTerrain::serialize() const {
    std::vector<uint8_t> b;
    b.reserve(512);
    b.push_back('T'); b.push_back('L'); b.push_back('P'); b.push_back('L');
    putPOD<uint32_t>(b, 2u); // version 2: explicit little-endian wire format
    putPOD<uint64_t>(b, p_.seed);
    putPOD<uint64_t>(b, p_.detailSeed);
    putPOD<double>(b, p_.radiusScale);
    putPOD<double>(b, p_.targetLandFraction);
    uint8_t qz = p_.quantileSeaLevel ? 1 : 0;
    putPOD<uint8_t>(b, qz);
    putPOD<double>(b, p_.seaLevelOffsetM);
    putPOD<int32_t>(b, p_.continentMaxDegree);
    putPOD<double>(b, p_.continentSpectralSlope);
    putPOD<int32_t>(b, p_.plateCount);
    putPOD<double>(b, p_.plateSpeedRadPerMyr);
    putPOD<double>(b, p_.plateBoundaryWidthRad);
    putPOD<double>(b, p_.collisionCrustGainKm);
    putPOD<double>(b, p_.crustNoiseKm);
    putPOD<double>(b, p_.ridgeUpliftKm);
    putPOD<double>(b, p_.mantleDensityKgM3);
    putPOD<double>(b, p_.continentalCrustDensityKgM3);
    putPOD<double>(b, p_.oceanicCrustDensityKgM3);
    putPOD<double>(b, p_.continentalCrustThicknessKm);
    putPOD<double>(b, p_.oceanicCrustThicknessKm);
    putPOD<double>(b, p_.solarConstantWm2);
    putPOD<double>(b, p_.obliquityDeg);
    putPOD<double>(b, p_.eccentricity);
    putPOD<double>(b, p_.albedoWarm);
    putPOD<double>(b, p_.albedoIce);
    putPOD<double>(b, p_.iceAlbedoStartK);
    putPOD<double>(b, p_.iceAlbedoEndK);
    putPOD<double>(b, p_.heatCapacityJPerM2K);
    putPOD<double>(b, p_.ebmTransportD);
    putPOD<double>(b, p_.olrA);
    putPOD<double>(b, p_.olrB);
    putPOD<double>(b, p_.lapseRateKPerM);
    putPOD<double>(b, p_.windSpeedMps);
    putPOD<double>(b, p_.driftWindMps);
    putPOD<double>(b, p_.moistureScaleHeightM);
    putPOD<double>(b, p_.orographicEfficiency);
    putPOD<double>(b, p_.orographicCoupling);
    putPOD<double>(b, p_.moistureDepletionLengthM);
    putPOD<double>(b, p_.precipitationScale);
    putPOD<double>(b, p_.baseSoilDepthM);
    putPOD<double>(b, p_.oceanCrustFraction);
    putPOD<double>(b, p_.cratonFraction);
    putPOD<double>(b, seaLevelRaw_);
    putPOD<double>(b, maskLo_);
    putPOD<double>(b, maskHi_);
    return b;
}
bool PlanetTerrain::deserialize(const std::vector<uint8_t>& bytes, PlanetTerrain& out) {
    if (bytes.size() < 8) return false;
    if (!(bytes[0] == 'T' && bytes[1] == 'L' && bytes[2] == 'P' && bytes[3] == 'L')) return false;
    size_t off = 4;
    uint32_t ver = 0;
    if (!getPOD(bytes, off, ver) || ver != 2u) return false;
    PlanetParams p;
    uint8_t qz = 0;
    if (!getPOD(bytes, off, p.seed)) return false;
    if (!getPOD(bytes, off, p.detailSeed)) return false;
    if (!getPOD(bytes, off, p.radiusScale)) return false;
    if (!getPOD(bytes, off, p.targetLandFraction)) return false;
    if (!getPOD(bytes, off, qz)) return false;
    p.quantileSeaLevel = (qz != 0);
    if (!getPOD(bytes, off, p.seaLevelOffsetM)) return false;
    int32_t tmp32 = 0;
    if (!getPOD(bytes, off, tmp32)) return false;
    p.continentMaxDegree = tmp32;
    if (!getPOD(bytes, off, p.continentSpectralSlope)) return false;
    if (!getPOD(bytes, off, tmp32)) return false;
    p.plateCount = tmp32;
    if (!getPOD(bytes, off, p.plateSpeedRadPerMyr)) return false;
    if (!getPOD(bytes, off, p.plateBoundaryWidthRad)) return false;
    if (!getPOD(bytes, off, p.collisionCrustGainKm)) return false;
    if (!getPOD(bytes, off, p.crustNoiseKm)) return false;
    if (!getPOD(bytes, off, p.ridgeUpliftKm)) return false;
    if (!getPOD(bytes, off, p.mantleDensityKgM3)) return false;
    if (!getPOD(bytes, off, p.continentalCrustDensityKgM3)) return false;
    if (!getPOD(bytes, off, p.oceanicCrustDensityKgM3)) return false;
    if (!getPOD(bytes, off, p.continentalCrustThicknessKm)) return false;
    if (!getPOD(bytes, off, p.oceanicCrustThicknessKm)) return false;
    if (!getPOD(bytes, off, p.solarConstantWm2)) return false;
    if (!getPOD(bytes, off, p.obliquityDeg)) return false;
    if (!getPOD(bytes, off, p.eccentricity)) return false;
    if (!getPOD(bytes, off, p.albedoWarm)) return false;
    if (!getPOD(bytes, off, p.albedoIce)) return false;
    if (!getPOD(bytes, off, p.iceAlbedoStartK)) return false;
    if (!getPOD(bytes, off, p.iceAlbedoEndK)) return false;
    if (!getPOD(bytes, off, p.heatCapacityJPerM2K)) return false;
    if (!getPOD(bytes, off, p.ebmTransportD)) return false;
    if (!getPOD(bytes, off, p.olrA)) return false;
    if (!getPOD(bytes, off, p.olrB)) return false;
    if (!getPOD(bytes, off, p.lapseRateKPerM)) return false;
    if (!getPOD(bytes, off, p.windSpeedMps)) return false;
    if (!getPOD(bytes, off, p.driftWindMps)) return false;
    if (!getPOD(bytes, off, p.moistureScaleHeightM)) return false;
    if (!getPOD(bytes, off, p.orographicEfficiency)) return false;
    if (!getPOD(bytes, off, p.orographicCoupling)) return false;
    if (!getPOD(bytes, off, p.moistureDepletionLengthM)) return false;
    if (!getPOD(bytes, off, p.precipitationScale)) return false;
    if (!getPOD(bytes, off, p.baseSoilDepthM)) return false;
    if (!getPOD(bytes, off, p.oceanCrustFraction)) return false;
    if (!getPOD(bytes, off, p.cratonFraction)) return false;
    double storedSea = 0.0, storedLo = 0.0, storedHi = 0.0;
    if (!getPOD(bytes, off, storedSea)) return false;
    if (!getPOD(bytes, off, storedLo)) return false;
    if (!getPOD(bytes, off, storedHi)) return false;
    out = PlanetTerrain(p);
    out.seaLevelRaw_ = storedSea;
    out.maskLo_ = storedLo;
    out.maskHi_ = storedHi;
    return true;
}
uint64_t PlanetTerrain::stateHash() const {
    std::vector<uint8_t> b = serialize();
    uint64_t h = 0xCBF29CE484222325ULL;
    fnv1a(h, b.data(), b.size());
    return h;
}
uint64_t PlanetTerrain::sampleHash(int nSamples) const {
    uint64_t h = 0xCBF29CE484222325ULL;
    const double golden = kPi * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < nSamples; ++i) {
        double z = 1.0 - 2.0 * (i + 0.5) / nSamples;
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        double th = golden * i;
        Vec3 u(r * std::cos(th), r * std::sin(th), z);
        double vals[4];
        vals[0] = baseElevationM(u);
        vals[1] = annualMeanTemperatureK(u);
        vals[2] = annualPrecipitationMPerYr(u);
        vals[3] = static_cast<double>(static_cast<int>(climateSummary(u).koppen));
        fnv1a(h, &vals[0], sizeof(vals));
    }
    return h;
}

// ============================================================ HeightGrid
double HeightGrid::latDegAt(int iy) const { return latMinDeg + (iy + 0.5) * (latMaxDeg - latMinDeg) / ny; }
double HeightGrid::lonDegAt(int ix) const {
    // Antimeridian wrap support: lonMin > lonMax encodes span = lonMax - lonMin + 360.
    double span = lonMaxDeg - lonMinDeg;
    if (span < 0.0) span += 360.0;
    return wrapDeg180(lonMinDeg + (ix + 0.5) * span / nx);
}
double HeightGrid::totalVolumeM3() const {
    double v = 0.0;
    for (size_t i = 0; i < z.size(); ++i) v += z[i] * areaM2[i];
    return v;
}
double HeightGrid::totalAreaM2() const {
    double a = 0.0;
    for (double v : areaM2) a += v;
    return a;
}
HeightGrid makeLatLonGrid(int nx, int ny, double latMinDeg, double latMaxDeg,
                          double lonMinDeg, double lonMaxDeg) {
    HeightGrid g;
    g.nx = nx; g.ny = ny;
    g.latMinDeg = latMinDeg; g.latMaxDeg = latMaxDeg;
    g.lonMinDeg = lonMinDeg; g.lonMaxDeg = lonMaxDeg;
    g.z.assign(static_cast<size_t>(nx) * ny, 0.0);
    g.areaM2.assign(static_cast<size_t>(nx) * ny, 0.0);
    double dlat = (latMaxDeg - latMinDeg) / ny;
    double lonSpan = lonMaxDeg - lonMinDeg;
    if (lonSpan < 0.0) lonSpan += 360.0; // antimeridian-wrapping bounds (lonMin > lonMax)
    double dlon = lonSpan / nx;
    for (int iy = 0; iy < ny; ++iy) {
        double la0 = latMinDeg + iy * dlat, la1 = la0 + dlat;
        for (int ix = 0; ix < nx; ++ix) {
            double lo0 = lonMinDeg + ix * dlon, lo1 = lo0 + dlon;
            g.areaM2[static_cast<size_t>(iy) * nx + ix] = geodesicCellAreaM2(la0, la1, lo0, lo1);
        }
    }
    return g;
}

// ============================================================ hydrology
void computeHydrology(const HeightGrid& g, HydrologyResult& out, const HydrologyParams& prm) {
    const int nx = g.nx, ny = g.ny;
    const size_t N = g.size();
    out.filledZ = g.z;
    out.fillDepth.assign(N, 0.0f);
    out.receiver.assign(N, -1);
    out.flowDistM.assign(N, 0.0);
    out.slope.assign(N, 0.0);
    out.flowAccumM2.assign(N, 0.0);
    out.strahlerOrder.assign(N, 1);
    out.order.clear();
    out.outletCount = 0;
    out.outletAreaM2 = 0.0;
    out.maxFillDepthM = 0.0;
    out.allDrain = false;
    if (N == 0) return;
    auto idx = [nx](int x, int y) { return static_cast<int>(static_cast<size_t>(y) * nx + x); };
    std::vector<uint8_t> visited(N, 0);
    std::vector<int> parent(N, -1);
    using QN = std::pair<double, int>;
    std::priority_queue<QN, std::vector<QN>, std::greater<QN>> pq;
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            if (ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1) {
                int i = idx(ix, iy);
                visited[i] = 1;
                out.receiver[i] = -1;
                pq.push({g.z[i], i});
            }
        }
    }
    const int dx8[8] = {1, -1, 0, 0, 1, 1, -1, -1};
    const int dy8[8] = {0, 0, 1, -1, 1, -1, 1, -1};
    // Priority-Flood (Barnes, Lehman & Mulla 2014): raises pits minimally to an outlet-draining surface
    while (!pq.empty()) {
        QN top = pq.top();
        pq.pop();
        int i = top.second;
        int x = i % nx, y = i / nx;
        for (int k = 0; k < 8; ++k) {
            int xx = x + dx8[k], yy = y + dy8[k];
            if (xx < 0 || yy < 0 || xx >= nx || yy >= ny) continue;
            int j = idx(xx, yy);
            if (visited[j]) continue;
            visited[j] = 1;
            parent[j] = i;
            double zf = std::max(g.z[j], out.filledZ[i] + prm.epsilonM);
            out.filledZ[j] = zf;
            pq.push({zf, j});
        }
    }
    for (size_t i = 0; i < N; ++i) {
        double fd = out.filledZ[i] - g.z[i];
        if (fd < 0.0) fd = 0.0;
        out.fillDepth[i] = static_cast<float>(fd);
        out.maxFillDepthM = std::max(out.maxFillDepthM, fd);
    }
    // neighbour geometry (metres) per row
    const double dlatRad = (g.latMaxDeg - g.latMinDeg) / ny * kDeg;
    double lonSpanDeg = g.lonMaxDeg - g.lonMinDeg;
    if (lonSpanDeg < 0.0) lonSpanDeg += 360.0; // antimeridian-wrapping grid
    const double dlonRad = lonSpanDeg / nx * kDeg;
    auto rowDims = [&](int iy, double& dxM, double& dyM) {
        double latC = g.latDegAt(iy);
        dxM = normalRadiusM(latC) * std::cos(latC * kDeg) * dlonRad;
        dyM = meridionalRadiusM(latC) * dlatRad;
    };
    // D8 steepest-descent receiver on the filled surface
    for (int iy = 0; iy < ny; ++iy) {
        double dxM, dyM;
        rowDims(iy, dxM, dyM);
        for (int ix = 0; ix < nx; ++ix) {
            int i = idx(ix, iy);
            bool boundary = (ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1);
            if (boundary) { out.receiver[i] = -1; continue; }
            double bestSlope = -1.0, bestDist = 0.0;
            int best = -1;
            for (int k = 0; k < 8; ++k) {
                int xx = ix + dx8[k], yy = iy + dy8[k];
                if (xx < 0 || yy < 0 || xx >= nx || yy >= ny) continue;
                int j = idx(xx, yy);
                double dz = out.filledZ[i] - out.filledZ[j];
                if (dz <= 0.0) continue;
                double dist;
                if (dx8[k] == 0) dist = dyM;
                else if (dy8[k] == 0) dist = dxM;
                else dist = std::sqrt(dxM * dxM + dyM * dyM);
                double s = dz / dist;
                if (s > bestSlope) { bestSlope = s; bestDist = dist; best = j; }
            }
            if (best < 0 && parent[i] >= 0 && out.filledZ[parent[i]] < out.filledZ[i]) {
                int px = parent[i] % nx, py = parent[i] / nx;
                int ddx = px - ix, ddy = py - iy;
                bestDist = (ddx == 0) ? dyM : (ddy == 0 ? dxM : std::sqrt(dxM * dxM + dyM * dyM));
                bestSlope = (out.filledZ[i] - out.filledZ[parent[i]]) / std::max(bestDist, 1e-9);
                best = parent[i];
            }
            out.receiver[i] = best;
            out.flowDistM[i] = bestDist;
            out.slope[i] = bestSlope > 0.0 ? bestSlope : 0.0;
        }
    }
    // sort cells by descending filled elevation (upstream before downstream)
    out.order.resize(N);
    std::iota(out.order.begin(), out.order.end(), 0);
    std::sort(out.order.begin(), out.order.end(), [&](int a, int b) {
        if (out.filledZ[a] != out.filledZ[b]) return out.filledZ[a] > out.filledZ[b];
        return a < b;
    });
    // flow accumulation [m^2] and Strahler stream order
    for (size_t i = 0; i < N; ++i) out.flowAccumM2[i] = g.areaM2[i];
    std::vector<int> maxUp(N, 0), cntMax(N, 0);
    for (int i : out.order) {
        int ord = (maxUp[i] > 0) ? (maxUp[i] + (cntMax[i] >= 2 ? 1 : 0)) : 1;
        out.strahlerOrder[i] = ord;
        int r = out.receiver[i];
        if (r >= 0) {
            out.flowAccumM2[r] += out.flowAccumM2[i];
            if (ord > maxUp[r]) { maxUp[r] = ord; cntMax[r] = 1; }
            else if (ord == maxUp[r]) { cntMax[r] += 1; }
        } else {
            out.outletCount += 1;
            out.outletAreaM2 += out.flowAccumM2[i];
        }
    }
    out.totalCellAreaM2 = g.totalAreaM2();
    // verify all cells drain to a boundary outlet (no cycles / unresolved sinks)
    std::vector<uint8_t> state(N, 0); // 0 unvisited, 1 in-progress, 2 done
    bool ok = true;
    for (size_t start = 0; start < N && ok; ++start) {
        if (state[start] != 0) continue;
        std::vector<int> path;
        int cur = static_cast<int>(start);
        while (cur >= 0) {
            if (state[cur] == 2) break;
            if (state[cur] == 1) { ok = false; break; }
            state[cur] = 1;
            path.push_back(cur);
            cur = out.receiver[cur];
            if (cur >= 0 && out.filledZ[cur] >= out.filledZ[path.back()]) { ok = false; break; }
        }
        for (int c : path) state[c] = 2;
        if (!ok) break;
    }
    out.allDrain = ok;
}
double riverDischargeM3PerYr(const HydrologyResult& hydro, int cell, double runoffMPerYr) {
    if (cell < 0 || static_cast<size_t>(cell) >= hydro.flowAccumM2.size()) return 0.0;
    return hydro.flowAccumM2[cell] * runoffMPerYr; // m^2 * m/yr = m^3/yr
}

// ============================================================ erosion
void fluvialErosionStep(HeightGrid& grid, const HydrologyResult& hydro, const ErosionParams& p,
                        double dtYears, ErosionStats& stats) {
    const size_t N = grid.size();
    if (N == 0 || dtYears <= 0.0) return;
    if (hydro.receiver.size() != N || hydro.order.size() != N) return;
    std::vector<double> sedFlux(N, 0.0); // m^3 carried out of cell towards receiver this step
    double eroded = 0.0, deposited = 0.0, exported = 0.0;
    // 1) detachment-limited stream-power incision: E = K A^m S^n [m/yr]
    for (size_t i = 0; i < N; ++i) {
        int r = hydro.receiver[i];
        if (r < 0) continue;
        double S = hydro.slope[i];
        if (S <= 0.0) continue;
        double A = hydro.flowAccumM2[i];
        double E = p.streamPowerK * std::pow(A, p.m) * std::pow(S, p.n);
        double dz = E * dtYears;
        double relief = grid.z[i] - grid.z[static_cast<size_t>(r)];
        if (relief <= 0.0) continue;
        double maxdz = p.maxIncisionFraction * relief;
        if (dz > maxdz) dz = maxdz;
        if (dz <= 0.0) continue;
        double V = dz * grid.areaM2[i];
        grid.z[i] -= dz;
        eroded += V;
        sedFlux[i] += V;
    }
    // 2) route eroded sediment downstream in descending filled-elevation order; deposit excess over capacity
    for (int ii : hydro.order) {
        size_t i = static_cast<size_t>(ii);
        double F = sedFlux[i];
        int r = hydro.receiver[i];
        if (r < 0) {
            exported += F;
            sedFlux[i] = 0.0;
            continue;
        }
        if (F <= 0.0) { sedFlux[i] = 0.0; continue; }
        double S = hydro.slope[i];
        double A = hydro.flowAccumM2[i];
        double cap = 0.0;
        if (S > 0.0) {
            cap = p.transportCapacityCoeff * p.streamPowerK * std::pow(A, p.m) * std::pow(S, p.n) *
                  grid.areaM2[i] * dtYears;
        }
        if (F > cap) {
            double dep = F - cap;
            F = cap;
            grid.z[i] += dep / grid.areaM2[i];
            deposited += dep;
        }
        sedFlux[i] = 0.0;
        sedFlux[static_cast<size_t>(r)] += F;
    }
    stats.erodedVolumeM3 += eroded;
    stats.depositedVolumeM3 += deposited;
    stats.exportedVolumeM3 += exported;
    double remaining = 0.0;
    for (double f : sedFlux) remaining += f;
    stats.suspendedVolumeM3 += remaining;
}

void thermalErosionStep(HeightGrid& grid, const ErosionParams& p, double dtYears, ErosionStats& stats) {
    const int nx = grid.nx, ny = grid.ny;
    const size_t N = grid.size();
    if (N == 0) return;
    const double dlatRad = (grid.latMaxDeg - grid.latMinDeg) / ny * kDeg;
    double lonSpanDeg = grid.lonMaxDeg - grid.lonMinDeg;
    if (lonSpanDeg < 0.0) lonSpanDeg += 360.0; // antimeridian-wrapping grid (lonMin > lonMax)
    const double dlonRad = lonSpanDeg / nx * kDeg;
    auto idx = [nx](int x, int y) { return static_cast<size_t>(y) * nx + x; };
    auto dims = [&](int iy, double& dx, double& dy) {
        double latC = grid.latDegAt(iy);
        dx = normalRadiusM(latC) * std::cos(latC * kDeg) * dlonRad;
        dy = meridionalRadiusM(latC) * dlatRad;
    };
    // ---- 1) linear hillslope diffusion (flux form, conservative) ----
    if (p.hillslopeDiffusivityM2PerYr > 0.0 && dtYears > 0.0) {
        double dmin = 1e30;
        for (int iy = 0; iy < ny; ++iy) {
            double dx, dy;
            dims(iy, dx, dy);
            dmin = std::min(dmin, std::min(std::fabs(dx), std::fabs(dy)));
        }
        if (dmin > 1e-9) {
            double maxD = p.hillslopeDiffusivityM2PerYr * dtYears;
            int nsub = static_cast<int>(std::ceil(6.0 * maxD / (dmin * dmin)));
            nsub = std::clamp(nsub, 1, 4096);
            double dtsub = dtYears / nsub;
            static const int ddx[4] = {1, 0, 1, 1};
            static const int ddy[4] = {0, 1, 1, -1};
            for (int sub = 0; sub < nsub; ++sub) {
                for (int iy = 0; iy < ny; ++iy) {
                    double dx, dy;
                    dims(iy, dx, dy);
                    for (int ix = 0; ix < nx; ++ix) {
                        size_t i = idx(ix, iy);
                        for (int k = 0; k < 4; ++k) {
                            int xx = ix + ddx[k], yy = iy + ddy[k];
                            if (xx < 0 || yy < 0 || xx >= nx || yy >= ny) continue;
                            size_t j = idx(xx, yy);
                            double dist, w;
                            if (ddx[k] == 1 && ddy[k] == 0) { dist = dx; w = dy; }
                            else if (ddx[k] == 0 && ddy[k] == 1) { dist = dy; w = dx; }
                            else { dist = std::sqrt(dx * dx + dy * dy); w = std::sqrt(dx * dy) / std::sqrt(2.0); }
                            double V = p.hillslopeDiffusivityM2PerYr * dtsub * (grid.z[i] - grid.z[j]) / dist * w;
                            if (V == 0.0) continue;
                            grid.z[i] -= V / grid.areaM2[i];
                            grid.z[j] += V / grid.areaM2[j];
                            stats.thermalRedistributedVolumeM3 += std::fabs(V);
                            stats.thermalFluxSumM3 += V;
                        }
                    }
                }
            }
        }
    }
    // ---- 2) talus relaxation: move material where slope exceeds the angle of repose ----
    const int dx8[8] = {1, -1, 0, 0, 1, 1, -1, -1};
    const int dy8[8] = {0, 0, 1, -1, 1, -1, 1, -1};
    for (int pass = 0; pass < p.talusPasses; ++pass) {
        bool movedAny = false;
        for (int iy = 0; iy < ny; ++iy) {
            double dx, dy;
            dims(iy, dx, dy);
            for (int ix = 0; ix < nx; ++ix) {
                size_t i = idx(ix, iy);
                double zi = grid.z[i];
                double bestExcess = 0.0, bestDist = 1.0;
                size_t bestJ = 0;
                for (int k = 0; k < 8; ++k) {
                    int xx = ix + dx8[k], yy = iy + dy8[k];
                    if (xx < 0 || yy < 0 || xx >= nx || yy >= ny) continue;
                    size_t j = idx(xx, yy);
                    double dist;
                    if (dx8[k] == 0) dist = dy;
                    else if (dy8[k] == 0) dist = dx;
                    else dist = std::sqrt(dx * dx + dy * dy);
                    double excess = (zi - grid.z[j]) - p.talusSlope * dist;
                    if (excess > bestExcess) { bestExcess = excess; bestDist = dist; bestJ = j; }
                }
                if (bestExcess > 0.0) {
                    double Ai = grid.areaM2[i], Aj = grid.areaM2[bestJ];
                    double Aeff = 2.0 * Ai * Aj / (Ai + Aj);
                    double V = p.talusRelaxRate * 0.5 * bestExcess * Aeff;
                    grid.z[i] -= V / Ai;
                    grid.z[bestJ] += V / Aj;
                    stats.thermalRedistributedVolumeM3 += V;
                    stats.thermalFluxSumM3 += V;
                    movedAny = true;
                }
                (void)bestDist;
            }
        }
        if (!movedAny) break;
    }
}

void hydraulicDropletErosion(HeightGrid& grid, int numDroplets, uint64_t seed,
                             double capacityK, double erodeRate, double depositRate,
                             double evapRate, double gravity, ErosionStats* stats) {
    const int nx = grid.nx, ny = grid.ny;
    if (numDroplets <= 0 || nx < 3 || ny < 3) return;
    double meanArea = grid.totalAreaM2() / static_cast<double>(grid.size());
    double eroded = 0.0, deposited = 0.0, exported = 0.0;
    uint64_t rng = seed;
    auto nextU = [&]() {
        rng = splitmix64(rng + 0x9E3779B97F4A7C15ULL);
        return hashToUnit(rng);
    };
    auto idx = [nx](int x, int y) { return static_cast<size_t>(y) * nx + x; };
    auto bilinear = [&](double px, double py, double& h, double& gx, double& gy,
                        int& ix, int& iy, double w[4], size_t id[4]) -> bool {
        ix = static_cast<int>(std::floor(px));
        iy = static_cast<int>(std::floor(py));
        if (ix < 0 || iy < 0 || ix >= nx - 1 || iy >= ny - 1) return false;
        double u = px - ix, v = py - iy;
        double h00 = grid.at(ix, iy), h10 = grid.at(ix + 1, iy);
        double h01 = grid.at(ix, iy + 1), h11 = grid.at(ix + 1, iy + 1);
        h = (h00 * (1 - u) + h10 * u) * (1 - v) + (h01 * (1 - u) + h11 * u) * v;
        gx = (h10 - h00) * (1 - v) + (h11 - h01) * v;
        gy = (h01 - h00) * (1 - u) + (h11 - h10) * u;
        w[0] = (1 - u) * (1 - v); w[1] = u * (1 - v); w[2] = (1 - u) * v; w[3] = u * v;
        id[0] = idx(ix, iy); id[1] = idx(ix + 1, iy); id[2] = idx(ix, iy + 1); id[3] = idx(ix + 1, iy + 1);
        return true;
    };
    for (int d = 0; d < numDroplets; ++d) {
        double px = 1.0 + nextU() * (nx - 3.0);
        double py = 1.0 + nextU() * (ny - 3.0);
        double water = 1.0, speed = 0.0, sediment = 0.0;
        for (int step = 0; step < 64; ++step) {
            double h0, gx, gy;
            int ix, iy;
            double wOld[4];
            size_t idOld[4];
            if (!bilinear(px, py, h0, gx, gy, ix, iy, wOld, idOld)) {
                exported += sediment;
                sediment = 0.0;
                break;
            }
            double gl = std::sqrt(gx * gx + gy * gy);
            if (gl < 1e-12) { exported += sediment; sediment = 0.0; break; }
            double dirx = -gx / gl, diry = -gy / gl;
            px += dirx;
            py += diry;
            double h1, gx2, gy2;
            int ix2, iy2;
            double wNew[4];
            size_t idNew[4];
            if (!bilinear(px, py, h1, gx2, gy2, ix2, iy2, wNew, idNew)) {
                exported += sediment;
                sediment = 0.0;
                break;
            }
            double dh = h1 - h0;
            double capVol = std::max(-dh, 0.0) * speed * water * capacityK * meanArea;
            if (sediment > capVol || dh > 0.0) {
                // deposit
                double depVol;
                if (dh > 0.0) depVol = std::min(sediment, dh * meanArea);
                else depVol = (sediment - capVol) * depositRate;
                depVol = std::min(depVol, sediment);
                if (depVol > 0.0) {
                    for (int k = 0; k < 4; ++k) grid.z[idNew[k]] += depVol * wNew[k] / grid.areaM2[idNew[k]];
                    sediment -= depVol;
                    deposited += depVol;
                }
            } else {
                // erode
                // per-step erosion cap: small fraction of the local drop (calibrated droplet erosion strength)
                double maxErode = 0.002 * std::max(-dh, 0.0) * meanArea;
                double erodeVol = std::min((capVol - sediment) * erodeRate, maxErode);
                if (erodeVol > 0.0) {
                    for (int k = 0; k < 4; ++k) grid.z[idOld[k]] -= erodeVol * wOld[k] / grid.areaM2[idOld[k]];
                    sediment += erodeVol;
                    eroded += erodeVol;
                }
            }
            speed = std::sqrt(std::max(0.0, speed * speed + (-dh) * gravity));
            speed = std::min(speed, 10.0);
            water *= (1.0 - evapRate);
            if (water < 0.01) { exported += sediment; sediment = 0.0; break; }
        }
        exported += sediment;
    }
    if (stats) {
        stats->erodedVolumeM3 += eroded;
        stats->depositedVolumeM3 += deposited;
        stats->exportedVolumeM3 += exported;
    }
}

void applyUplift(HeightGrid& grid, double upliftMPerYr, double dtYears) {
    double dz = upliftMPerYr * dtYears;
    for (double& z : grid.z) z += dz;
}
void finalizeErosionStats(const HeightGrid& before, const HeightGrid& after, ErosionStats& stats) {
    stats.initialVolumeM3 = before.totalVolumeM3();
    stats.finalVolumeM3 = after.totalVolumeM3();
    double area = 0.0, sum = 0.0, sumSq = 0.0, maxAbs = 0.0;
    for (size_t i = 0; i < before.z.size(); ++i) {
        double dz = after.z[i] - before.z[i];
        double A = before.areaM2[i];
        area += A;
        sum += dz * A;
        sumSq += dz * dz * A;
        maxAbs = std::max(maxAbs, std::fabs(dz));
    }
    if (area > 0.0) {
        stats.meanElevationChangeM = sum / area;
        stats.rmsElevationChangeM = std::sqrt(sumSq / area);
    }
    stats.maxElevationChangeM = maxAbs;
}
void computeErosionChangeStats(const HeightGrid& before, const HeightGrid& after, ErosionStats& stats) {
    finalizeErosionStats(before, after, stats);
}

} // namespace tl::phys
