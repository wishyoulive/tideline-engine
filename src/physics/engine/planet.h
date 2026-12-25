#pragma once
// Planet-scale procedural terrain, geology, climate, hydrology and streaming physics.
// Engine-owned module: NO renderer/geo/audio/platform/UI includes. SI units unless suffixed.
//
// Established models / reference data used (documented closures where exact physics is intractable):
//  * Geodesy: WGS84 ellipsoid (NIMA TR8350.2; NGA.STND.0036_1.0.0_WGS84), Vincenty (1975) inverse/direct
//    geodesics, authalic latitude/sphere (Snyder 1987, USGS Prof. Paper 1395), van Oosterom & Strackee
//    (1983) solid-angle formula, Somigliana normal gravity (Somigliana 1929; WGS84).
//  * Procedural fields: Perlin improved 3D gradient noise (Perlin 2002), fBm and ridged multifractal
//    (Musgrave 1993), fully normalised real spherical harmonics with stable degree recurrences
//    (Holmes & Featherstone 2002).
//  * Tectonics: Euler-pole plate kinematics v = omega x r (Turcotte & Schubert, Geodynamics 3rd ed.),
//    smooth plate-partition weights, Airy isostasy (Airy 1855; Turcotte & Schubert).
//  * Climate: Budyko-Sellers 1D diffusive energy-balance model with linearised OLR A + B*T_C
//    (North & Coakley 1979: A=203.3 W/m2, B=2.09 W/m2/K, D=0.649 W/m2/K), FAO-56 extraterrestrial
//    radiation (Allen et al. 1998), Buck (1981) saturation vapour pressure, environmental lapse rate
//    6.5 K/km (ICAO standard atmosphere), Hargreaves (1985) reference evapotranspiration.
//  * Orographic precipitation: upwind moisture-tracking / depletion model (after Smith & Barstad 2004;
//    Roe 2005) along a diagnostic zonal wind field.
//  * Biomes: Koppen-Geiger classification rules implemented verbatim from Peel et al. (2007)
//    Table 1 (Hydrol. Earth Syst. Sci. 11, 1633-1644): B aridity evaluated FIRST (before A/C/D/E),
//    C = T_hot > 10 & 0 < T_cold < 18, D = T_hot > 10 & T_cold <= 0 (NOT the -3 C Kottek 2006
//    boundary), E = T_hot <= 10, P_threshold aridity, driest-summer-month < 40 mm & < 1/3
//    wettest-winter-month for s, driest-winter-month < 1/10 wettest-summer-month for w,
//    both-dry tie-break (pSummer > pWinter => w, else s; Peel sec. 2 p. 1638), and the D-only
//    d letter (T_cold <= -38 C) taking precedence over a/b/c. Summer half-year = Apr-Sep (NH) /
//    Oct-Mar (SH).
//  * Soil: USDA-NRCS Soil Survey Manual texture triangle boundaries (exact piecewise inequalities
//    over sand/clay/silt fractions); Carsel & Parrish (1988) van Genuchten hydraulic parameters.
//    SoilProperties::depthM / organicMatterKgKg / ph from PlanetTerrain::soilAt are HEURISTIC
//    climosequence proxies (qualitative pedogenesis trends, not calibrated to a measured dataset).
//  * Hydrology: Priority-Flood depression filling (Barnes, Lehman & Mulla 2014), D8 steepest-descent
//    routing, Strahler stream ordering.
//  * Erosion: stream-power incision E = K A^m S^n (Howard & Kerby 1983; Braun & Willett 2013),
//    transport-capacity sediment deposition (Willgoose et al. 1991), linear hillslope diffusion and
//    talus relaxation (Roering et al. 1999), particle hydraulic erosion (Mei et al. 2007).
//  * Streaming: cube-sphere quadtree LOD with deterministic hashing and point-function (seamless)
//    terrain sampling.

#include <cstddef>
#include <cstdint>
#include <vector>

namespace tl::phys {

// ---------------------------------------------------------------- vectors
struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    Vec3() = default;
    Vec3(double X, double Y, double Z) : x(X), y(Y), z(Z) {}
};
Vec3 operator+(const Vec3& a, const Vec3& b);
Vec3 operator-(const Vec3& a, const Vec3& b);
Vec3 operator*(double s, const Vec3& a);
Vec3 operator*(const Vec3& a, double s);
Vec3 operator-(const Vec3& a);
double dot(const Vec3& a, const Vec3& b);
Vec3 cross(const Vec3& a, const Vec3& b);
double length(const Vec3& a);
Vec3 normalized(const Vec3& a);

// ---------------------------------------------------------------- WGS84 geodesy
namespace wgs84 {
constexpr double a = 6378137.0;                 // semi-major axis [m] (WGS84)
constexpr double f = 1.0 / 298.257223563;       // flattening
constexpr double b = a * (1.0 - f);             // semi-minor axis [m]
constexpr double e2 = f * (2.0 - f);            // first eccentricity squared
constexpr double ep2 = e2 / (1.0 - e2);         // second eccentricity squared
constexpr double omega = 7.2921150e-5;          // Earth rotation rate [rad/s] (WGS84)
constexpr double GM = 3.986004418e14;           // geocentric gravitational constant [m^3/s^2]
constexpr double R_authalic = 6371007.1809;     // authalic radius [m] (equal-area sphere)
constexpr double R_mean = 6371008.7714;         // IUGG mean radius (2a+b)/3 [m]
constexpr double J2 = 1.08262982131e-3;         // dynamic form factor (WGS84)
constexpr double deg = 3.14159265358979323846 / 180.0;
} // namespace wgs84

struct GeoPoint {
    double latDeg = 0.0;   // geodetic latitude [deg], north positive
    double lonDeg = 0.0;   // longitude [deg], east positive, [-180, 180]
    double heightM = 0.0;  // ellipsoidal height [m]
};

double normalRadiusM(double latDeg);        // prime-vertical radius N(phi) [m]
double meridionalRadiusM(double latDeg);    // meridional radius M(phi) [m]
double authalicLatitudeRad(double geodeticLatDeg); // beta such that area is preserved on sphere
double wgs84SurfaceAreaM2();                // 4 pi R_authalic^2 [m^2]
double gravitySomiglianaMps2(double latDeg, double heightM = 0.0); // normal gravity [m/s^2]
double normalGravityFreeAirGradient(double latDeg = 45.0); // [1/s^2] (negative)

Vec3 geodeticToEcef(double latDeg, double lonDeg, double heightM = 0.0);
GeoPoint ecefToGeodetic(const Vec3& ecef);
Vec3 geodeticToUnit(double latDeg, double lonDeg);   // geocentric unit direction on sphere
GeoPoint unitToGeodetic(const Vec3& unit);           // inverse (height 0, geodetic lat)

struct LocalFrame {
    Vec3 originEcef;
    Vec3 up;     // geodetic normal (away from ellipsoid)
    Vec3 east;
    Vec3 north;
};
LocalFrame localFrameAt(double latDeg, double lonDeg, double heightM = 0.0);
Vec3 ecefToLocal(const LocalFrame& f, const Vec3& p);

struct GeodesicSolution {
    double distanceM = 0.0;
    double azimuth1Deg = 0.0;  // forward azimuth at start
    double azimuth2Deg = 0.0;  // forward azimuth at end
    bool converged = false;    // false => spherical authalic fallback used (near-antipodal)
};
GeodesicSolution geodesicInverse(double lat1Deg, double lon1Deg, double lat2Deg, double lon2Deg);
GeoPoint geodesicDirect(double latDeg, double lonDeg, double azimuthDeg, double distanceM);
double greatCircleDistanceM(double lat1Deg, double lon1Deg, double lat2Deg, double lon2Deg);
double metersPerDegreeLat(double latDeg);
double metersPerDegreeLon(double latDeg);
// Exact ellipsoidal area of a latitude/longitude quadrangle (meridians + parallels) [m^2].
double geodesicCellAreaM2(double lat1Deg, double lat2Deg, double lon1Deg, double lon2Deg);
// Signed area of a spherical polygon whose edges are great circles on the authalic sphere [m^2].
double geodesicPolygonAreaM2(const std::vector<GeoPoint>& polygon);

struct GeoBounds {
    double latMinDeg = -90.0, latMaxDeg = 90.0;
    double lonMinDeg = -180.0, lonMaxDeg = 180.0;
};
bool geoBoundsContains(const GeoBounds& b, double latDeg, double lonDeg);

// ---------------------------------------------------------------- deterministic noise / spherical harmonics
uint64_t splitmix64(uint64_t x);
double hashToUnit(uint64_t h);                          // [0,1)
uint64_t hash3i(int64_t x, int64_t y, int64_t z, uint64_t seed);

double gradientNoise3D(const Vec3& p, uint64_t seed);   // Perlin improved noise, ~[-1,1]
double fbm3D(const Vec3& p, uint64_t seed, int octaves, double lacunarity = 2.0, double gain = 0.5);
double ridgedMultifractal3D(const Vec3& p, uint64_t seed, int octaves,
                            double lacunarity = 2.0, double gain = 0.5); // [0,1]

struct HarmonicCoeff {
    int l = 0, m = 0;
    double cosCoeff = 0.0, sinCoeff = 0.0;
};
// Real orthonormal spherical harmonic (m=0: cos only; m>0: cos and sin components combined).
double realSphericalHarmonic(int l, int m, bool sine, const Vec3& u);
// Deterministic random coefficients with amplitude ~ (l+1)^(-spectralSlope), zero-mean (l=0 omitted).
std::vector<HarmonicCoeff> makeHarmonicCoefficients(int maxDegree, double spectralSlope, uint64_t seed);
double synthesizeSphericalHarmonics(const Vec3& u, const std::vector<HarmonicCoeff>& coeffs);

// ---------------------------------------------------------------- cube-sphere tiling & detail signal
struct TileKey {
    uint8_t face = 0;    // 0:+X 1:-X 2:+Y 3:-Y 4:+Z 5:-Z
    uint8_t level = 0;   // quadtree depth
    uint32_t ix = 0;     // [0, 2^level)
    uint32_t iy = 0;
};
bool operator==(const TileKey& a, const TileKey& b);
bool operator!=(const TileKey& a, const TileKey& b);

Vec3 cubeFaceDirection(int face, double s, double t);       // s,t in [-1,1]
Vec3 tileLocalToDirection(const TileKey& key, double u, double v); // u,v in [0,1]
uint64_t hashTileKey(const TileKey& key);
TileKey tileChild(const TileKey& parent, int quadrant);      // quadrant: bit0 = +x, bit1 = +y
TileKey tileParent(const TileKey& child);

struct TileBounds {
    TileKey key;
    Vec3 centerDir;
    Vec3 cornerDirs[4];
    double angularRadiusRad = 0.0;
    double edgeLengthM = 0.0;      // max geodesic edge length on the ellipsoid
    double areaM2 = 0.0;           // surface area on the mean sphere (Gauss quadrature of cube-map Jacobian)
    double latMinDeg = -90.0, latMaxDeg = 90.0; // conservative bounds containing the whole tile
    double lonMinDeg = -180.0, lonMaxDeg = 180.0; // lonMin > lonMax encodes antimeridian wrap
    bool spansAntimeridian = false;
    double geographicScale = 0.0;  // edgeLengthM / R_mean
};
// Bounds from edge + interior + face-centre/pole critical-point sampling (exact latitude extrema;
// polar root tiles reach +/-90 deg; tiles containing a pole span all longitudes).
TileBounds computeTileBounds(const TileKey& key);
double tileAreaM2(const TileKey& key);

struct GeoRegion {
    Vec3 centerDir;
    double radiusM = 0.0;          // geodesic radius on the mean sphere
};
GeoRegion makeGeoRegion(double latDeg, double lonDeg, double radiusM);

struct DetailParams {
    double targetPixels = 96.0;          // screen-space edge budget per tile [px]
    double fovYRad = 1.05;               // vertical field of view (~60 deg)
    double viewportHeightPx = 1080.0;
    double maxViewDistanceM = 4.0e7;
    int minLevel = 0;
    int maxLevel = 18;
    double hashBoostStrength = 0.75;     // deterministic per-tile LOD jitter, |boost| <= 1 level
    double detailBiasStrength = 0.5;     // function-driven refinement driven by proceduralDetailWeight
    bool cullBackfaces = true;
    size_t maxTiles = 4096;
};
struct CameraView {
    Vec3 posEcef;
    Vec3 forward = Vec3(0, 0, -1);
    // These camera optics are read by computeDetailSignal / buildVisibleTiles:
    double fovYRad = 1.05;          // vertical FOV [rad]; <=0 falls back to DetailParams::fovYRad
    double viewportHeightPx = 1080.0; // viewport height [px]; <=1 falls back to DetailParams::viewportHeightPx
    double targetPixelError = 2.0;  // screen-space error tolerance [px]; LOD edge budget scales by targetPixelError/2
                                    // (default 2 px reproduces DetailParams::targetPixels exactly)
    double nearM = 1.0;             // near clip distance [m]; LOD distances are clamped to >= nearM
};
struct DetailSignal {
    TileKey key;
    int baseLevel = 0;          // projected-size LOD level
    int level = 0;              // after deterministic hash boost, clamped
    double hash01 = 0.0;
    double proceduralDetail = 0.0; // continuous point-function detail weight [0,1]
    double priority = 0.0;
    double tileEdgeM = 0.0;
    double sampleSpacingM = 0.0;
    double projectedPixels = 0.0;
    double geographicScale = 0.0;
    bool visible = false;
};

// Continuous (position-only) deterministic detail weight in [0,1]; seamless across all tiles.
double proceduralDetailWeight(const Vec3& u, uint64_t seed);
int selectTileLevelForDistance(double edgeLengthM, double distanceM, const DetailParams& dp);
DetailSignal computeDetailSignal(const TileKey& key, const CameraView& camera,
                                 const DetailParams& dp, uint64_t detailSeed);
// Adaptive quadtree LOD traversal emitting disjoint leaf tiles in deterministic order (priority order).
std::vector<TileKey> buildVisibleTiles(const CameraView& camera, const DetailParams& dp,
                                       uint64_t detailSeed);
// Enumerate same-level tiles covering a geographic region at a level chosen from region radius.
std::vector<TileKey> selectTilesForRegion(const GeoRegion& region, const CameraView& camera,
                                          const DetailParams& dp, uint64_t detailSeed);

// ---------------------------------------------------------------- planet parameters
struct PlanetParams {
    uint64_t seed = 0x5EED10A9E47F3C21ULL;
    uint64_t detailSeed = 0xD37A11E5EED12345ULL;
    double radiusScale = 1.0;           // scales planetary radius in plate kinematics (velocities)
    double targetLandFraction = 0.29;   // sea level set by hypsometric quantile (Earth ~0.292)
    bool quantileSeaLevel = true;
    double seaLevelOffsetM = 0.0;       // used only when quantileSeaLevel == false

    // continent mask (spherical harmonics)
    int continentMaxDegree = 7;
    double continentSpectralSlope = 0.85;
    double oceanCrustFraction = 0.50; // fraction of sphere below mask threshold -> pure oceanic crust
    double cratonFraction = 0.34;     // fraction above mask threshold -> full continental crust

    // plate tectonics
    int plateCount = 14;
    double plateSpeedRadPerMyr = 0.014; // RMS Euler-pole angular rate [rad/Myr]
    double plateBoundaryWidthRad = 0.045;
    double collisionCrustGainKm = 34.0;
    double crustNoiseKm = 1.2;
    double ridgeUpliftKm = 3.2;

    // isostasy (Airy)
    double mantleDensityKgM3 = 3300.0;
    double continentalCrustDensityKgM3 = 2700.0;
    double oceanicCrustDensityKgM3 = 2950.0;
    double continentalCrustThicknessKm = 36.0;
    double oceanicCrustThicknessKm = 7.0;

    // climate / Budyko-Sellers EBM
    double solarConstantWm2 = 1361.0;
    double obliquityDeg = 23.44;
    double eccentricity = 0.0167;
    double albedoWarm = 0.30;
    double albedoIce = 0.62;
    double iceAlbedoStartK = 273.15;
    double iceAlbedoEndK = 263.15;
    double heatCapacityJPerM2K = 1.0e8;
    double ebmTransportD = 0.649;
    double olrA = 203.3;
    double olrB = 2.09;
    double lapseRateKPerM = 0.0065;

    // precipitation
    double windSpeedMps = 7.0;
    double driftWindMps = 1.5;
    double moistureScaleHeightM = 2350.0;
    double orographicEfficiency = 0.35;
    double orographicCoupling = 0.2;
    double moistureDepletionLengthM = 3.0e6;
    double precipitationScale = 1.0;

    // soil / weathering
    double baseSoilDepthM = 0.4;
};

// ---------------------------------------------------------------- climate types
// Koppen-Geiger classes. classifyKoppen implements Peel et al. (2007) Table 1 and sec. 2:
// B aridity is tested first; C: T_hot > 10 C & 0 < T_cold < 18 C; D: T_hot > 10 C & T_cold <= 0 C;
// E: T_hot <= 10 C; A: T_cold >= 18 C;
// s: driest summer month < 40 mm AND < (1/3)*wettest winter month;
// w: driest winter month < (1/10)*wettest summer month; f: neither;
// both s and w satisfied => w if six-month summer precip > winter precip, else s;
// d (D climates only, takes precedence over a/b/c): coldest month <= -38 C.
enum class KoppenClimate : uint8_t {
    Af, Am, Aw,
    BWh, BWk, BSh, BSk,
    Csa, Csb, Csc,
    Cwa, Cwb, Cwc,
    Cfa, Cfb, Cfc,
    Dsa, Dsb, Dsc, Dsd,
    Dwa, Dwb, Dwc, Dwd,
    Dfa, Dfb, Dfc, Dfd,
    ET, EF,
    Count
};
const char* koppenCode(KoppenClimate k);

enum class Biome : uint8_t {
    Ocean, SeaIce, IceCap, Tundra, Taiga, BorealForest, TemperateForest, TemperateGrassland,
    MediterraneanShrub, SemiAridSteppe, Desert, ColdDesert, Savanna, TropicalSeasonalForest,
    TropicalRainforest, Alpine
};
const char* biomeName(Biome b);
Biome biomeFromKoppen(KoppenClimate k, double elevationM);

struct ClimateSummary {
    double latDeg = 0.0, lonDeg = 0.0;
    double elevationM = 0.0;
    double annualTempK = 0.0;
    double annualPrecipM = 0.0;
    double monthlyTempC[12] {};
    double monthlyPrecipMm[12] {};
    double petAnnualM = 0.0;      // Hargreaves reference evapotranspiration
    double aridityIndex = 0.0;    // P / PET
    KoppenClimate koppen = KoppenClimate::EF;
    Biome biome = Biome::Ocean;
};
KoppenClimate classifyKoppen(const double monthlyTempC[12], const double monthlyPrecipMm[12], double latDeg);

// USDA soil texture classes and van Genuchten parameters (Carsel & Parrish 1988, Water Resour. Res. 24(5)).
enum class SoilTexture : uint8_t {
    Sand, LoamySand, SandyLoam, Loam, SiltLoam, Silt,
    SandyClayLoam, ClayLoam, SiltyClayLoam, SandyClay, SiltyClay, Clay, Count
};
const char* soilTextureName(SoilTexture t);
SoilTexture classifySoilTexture(double sandFrac, double clayFrac, double siltFrac);
struct SoilTextureParams {
    double thetaR, thetaS, alphaPerM, nVanGenuchten, ksMps;
    double bulkDensityKgM3;
};
SoilTextureParams soilTextureParams(SoilTexture t);
double vanGenuchtenTheta(const SoilTextureParams& p, double suctionHeadM);

struct SoilProperties {
    SoilTexture texture = SoilTexture::Loam;
    double sandFrac = 0.4, siltFrac = 0.4, clayFrac = 0.2;
    // Heuristic climosequence proxies from PlanetTerrain::soilAt (qualitative pedogenesis
    // parameterisations of precipitation, temperature, slope and clay; NOT measured/calibrated):
    double depthM = 1.0;
    double organicMatterKgKg = 0.02;
    // Physical/hydraulic properties from Carsel & Parrish (1988) table + van Genuchten retention:
    double porosity = 0.43;
    double fieldCapacity = 0.2;     // volumetric water content at 33 kPa suction [-]
    double wiltingPoint = 0.1;      // volumetric water content at 1500 kPa suction [-]
    double saturatedConductivityMps = 2.89e-6;
    double ph = 7.0;                // heuristic proxy (NOT measured; see soilAt comment)
    double bulkDensityKgM3 = 1460.0;
};

// ---------------------------------------------------------------- planet terrain
struct TectonicState {
    Vec3 velocityMperMyr;          // plate velocity at point [m/Myr]
    double divergencePerMyr = 0.0; // surface divergence of velocity [1/Myr]
    double convergencePerMyr = 0.0;// max(0, -divergence) [1/Myr]
    double shearPerMyr = 0.0;      // shear strain-rate magnitude [1/Myr]
    double vorticityPerMyr = 0.0;
    double nearestPlateAngleRad = 0.0;
    double boundaryWeight = 0.0;   // (1 - max softmax weight) in [0,1]
};

struct ErosionParams {
    // Stream power: E [m/yr] = K * A^m * S^n with A [m^2], S = |dz/dl|; K units m^(1-2m)/yr.
    double streamPowerK = 5.0e-6;
    double m = 0.5;
    double n = 1.0;
    double hillslopeDiffusivityM2PerYr = 0.02;
    double talusSlope = 0.7002;          // tan(35 deg), angle of repose for loose talus
    double talusRelaxRate = 0.5;         // fraction of excess relief moved per pass
    int talusPasses = 4;
    double maxIncisionFraction = 0.5;    // max fraction of local relief incised per step (stability)
    double transportCapacityCoeff = 4.0; // capacity relative to local stream-power rate
};

struct ErosionStats {
    double erodedVolumeM3 = 0.0;
    double depositedVolumeM3 = 0.0;
    double exportedVolumeM3 = 0.0;
    double suspendedVolumeM3 = 0.0;
    double thermalRedistributedVolumeM3 = 0.0;
    double thermalFluxSumM3 = 0.0;
    double initialVolumeM3 = 0.0;
    double finalVolumeM3 = 0.0;
    double rmsElevationChangeM = 0.0;
    double maxElevationChangeM = 0.0;
    double meanElevationChangeM = 0.0;
};

struct HeightGrid;

class PlanetTerrain {
public:
    explicit PlanetTerrain(const PlanetParams& params = PlanetParams());

    const PlanetParams& params() const { return p_; }
    double radiusScale() const { return p_.radiusScale; }
    double seaLevelRawM() const { return seaLevelRaw_; } // raw-field datum where elevation = 0

    // ---- solid earth ----
    double harmonicField(const Vec3& u) const;     // unit-variance zero-mean continent field
    double continentalMask(const Vec3& u) const;   // [0,1]
    TectonicState tectonicState(const Vec3& u) const;
    double crustThicknessM(const Vec3& u) const;
    double crustDensityKgM3(const Vec3& u) const;
    double rawElevationM(const Vec3& u) const;     // before sea-level datum subtraction
    double baseElevationM(const Vec3& u) const;    // relative to sea level [m]
    double elevationM(const Vec3& u) const { return baseElevationM(u); }
    double elevationM(double latDeg, double lonDeg) const;
    bool isOcean(const Vec3& u) const { return baseElevationM(u) < 0.0; }
    bool isOcean(double latDeg, double lonDeg) const { return isOcean(geodeticToUnit(latDeg, lonDeg)); }
    double oceanDepthM(const Vec3& u) const;
    double detailNoise(const Vec3& u) const;

    // ---- climate ----
    double dailyMeanInsolationWm2(double latDeg, int dayOfYear) const;
    double solarDeclinationRad(int dayOfYear) const;
    double ebmTemperatureK(double latDeg, int dayOfYear) const;
    double oceanSurfaceTempK(double latDeg, int dayOfYear) const; // EBM table lookup
    double surfaceTemperatureK(const Vec3& u, int dayOfYear) const;
    double annualMeanTemperatureK(const Vec3& u) const;
    double columnWaterVaporM(const Vec3& u) const;  // precipitable water [m]
    double annualPrecipitationMPerYr(const Vec3& u) const;
    double monthlyPrecipitationMPerYr(const Vec3& u, int month) const; // month 0..11
    double zonalPrecipProfile(double latDeg) const; // normalised annual zonal profile (mean 1)
    double orographicPrecipMPerYr(const Vec3& u, double* moistureRemaining = nullptr) const;
    ClimateSummary climateSummary(const Vec3& u) const;
    KoppenClimate classifyKoppenAt(const Vec3& u) const;
    double referenceET0M(const Vec3& u) const;      // Hargreaves annual reference ET [m/yr]
    double openWaterEvaporationMPerYr(const Vec3& u) const; // Priestley-Taylor (1972) open-water evaporation [m/yr]
    SoilProperties soilAt(const Vec3& u) const;

    // ---- streaming / tiles ----
    double elevationOnTile(const TileKey& key, double u, double v) const; // seam-free sampling
    std::vector<TileKey> buildVisibleTiles(const CameraView& cam, const DetailParams& dp) const;
    std::vector<TileKey> selectTilesForRegion(const GeoRegion& region, const CameraView& cam,
                                              const DetailParams& dp) const;
    DetailSignal detailSignal(const TileKey& key, const CameraView& cam, const DetailParams& dp) const;

    // Sample a rectangular lat/lon patch at cell centres (for hydrology/erosion patches).
    HeightGrid extractPatch(const GeoBounds& bounds, int nx, int ny) const;

    // ---- serialization / determinism ----
    // Wire format: magic "TLPL", uint32 version=2, then every field as explicit LITTLE-ENDIAN
    // (byte-swapped on big-endian hosts; IEEE-754 binary64 doubles assumed). Platform independent.
    std::vector<uint8_t> serialize() const;
    static bool deserialize(const std::vector<uint8_t>& bytes, PlanetTerrain& out);
    uint64_t stateHash() const;                 // FNV-1a over serialized (LE) state
    uint64_t sampleHash(int nSamples = 512) const; // hash over fields sampled on a Fibonacci sphere (native byte order)

private:
    struct Plate {
        Vec3 center;       // plate seed centre on unit sphere
        Vec3 eulerAxis;    // unit Euler pole
        double omegaRadPerMyr = 0.0;
        uint64_t id = 0;
    };
    void buildPlates();
    void buildEbmTable();
    void calibrateSeaLevel();
    Vec3 effectiveEulerVector(const Vec3& u, double* maxWeightOut = nullptr) const;
    double rawElevationFromParts(const Vec3& u, double* outContinent, double* outCrustKm) const;
    void zonalPrecipSetup();

    PlanetParams p_;
    std::vector<Plate> plates_;
    std::vector<HarmonicCoeff> continentCoeffs_;
    double harmonicSigma_ = 1.0;
    double maskLo_ = 0.0, maskHi_ = 0.0; // hypsometric quantiles of the harmonic field for crust mask
    double seaLevelRaw_ = 0.0;
    static constexpr int kEbmLat = 64;
    std::vector<double> ebmTable_;      // [365][kEbmLat] surface air temperature [K]
    std::vector<double> ebmAnnualMean_; // [kEbmLat] annual mean temperature [K]
    std::vector<double> ebmLatSin_;     // sin(lat) of cell centres
    std::vector<double> zonalProfile_;  // 721 samples, lat -90..90, area-weighted mean 1.0
    double zonalProfileMean_ = 1.0;
};

// ---------------------------------------------------------------- hydrology & erosion grids
struct HeightGrid {
    int nx = 0, ny = 0;
    double latMinDeg = 0.0, latMaxDeg = 0.0, lonMinDeg = 0.0, lonMaxDeg = 0.0;
    // lonMinDeg > lonMaxDeg encodes an antimeridian-wrapping longitude range: the span is
    // lonMaxDeg - lonMinDeg + 360 (e.g. 170..-170 is 20 degrees). Cell centres are wrapped to [-180,180].
    // makeLatLonGrid, extractPatch, computeHydrology, thermalErosionStep (and droplet/fluvial
    // routines via cell areas) all use this wrapped span consistently.
    std::vector<double> z;       // elevation [m], index = iy*nx + ix (iy = 0 south)
    std::vector<double> areaM2;  // cell area [m^2]

    size_t size() const { return static_cast<size_t>(nx) * static_cast<size_t>(ny); }
    bool empty() const { return nx <= 0 || ny <= 0; }
    double latDegAt(int iy) const;
    double lonDegAt(int ix) const;
    double& at(int ix, int iy) { return z[static_cast<size_t>(iy) * nx + ix]; }
    double at(int ix, int iy) const { return z[static_cast<size_t>(iy) * nx + ix]; }
    double totalVolumeM3() const;
    double totalAreaM2() const;
};
// Build an nx x ny cell-centre grid; supports antimeridian-wrapping longitude bounds (lonMin > lonMax).
HeightGrid makeLatLonGrid(int nx, int ny, double latMinDeg, double latMaxDeg,
                          double lonMinDeg, double lonMaxDeg);

struct HydrologyParams {
    double epsilonM = 1e-4;      // priority-flood gradient floor [m]
    double minSlope = 1e-6;
};
struct HydrologyResult {
    std::vector<double> filledZ;
    std::vector<float> fillDepth;
    std::vector<int> receiver;        // downstream index, -1 = boundary outlet
    std::vector<double> flowDistM;    // distance to receiver [m]
    std::vector<double> slope;        // (filledZ[i] - filledZ[recv]) / dist
    std::vector<double> flowAccumM2;  // contributing area [m^2]
    std::vector<int> strahlerOrder;
    std::vector<int> order;           // cell indices sorted by descending filled elevation
    int outletCount = 0;
    double outletAreaM2 = 0.0;
    double totalCellAreaM2 = 0.0;
    double maxFillDepthM = 0.0;
    bool allDrain = false;
};
void computeHydrology(const HeightGrid& grid, HydrologyResult& out, const HydrologyParams& params = {});
double riverDischargeM3PerYr(const HydrologyResult& hydro, int cell, double runoffMPerYr);

// Fluvial incision + transport-capacity deposition, exact volume accounting in stats.
// `hydro` must have been computed on `grid` from the pre-step surface (receiver/order/slope fields).
void fluvialErosionStep(HeightGrid& grid, const HydrologyResult& hydro, const ErosionParams& p,
                        double dtYears, ErosionStats& stats);
// Hillslope diffusion + talus relaxation (volume conservative; thermalRedistributedVolumeM3).
void thermalErosionStep(HeightGrid& grid, const ErosionParams& p, double dtYears, ErosionStats& stats);
// Particle-based hydraulic erosion (Mei et al. 2007) with unit-cell droplet steps; exact volume accounting.
// The per-step erosion cap is maxStepFraction (0.2%) of the local drop so that ~1 droplet per cell gives
// physically scaled incision on metre-resolution DEMs; capacityK scales sediment capacity per unit drop.
void hydraulicDropletErosion(HeightGrid& grid, int numDroplets, uint64_t seed,
                             double capacityK = 0.002, double erodeRate = 0.3,
                             double depositRate = 0.8, double evapRate = 0.01,
                             double gravity = 4.0, ErosionStats* stats = nullptr);
void applyUplift(HeightGrid& grid, double upliftMPerYr, double dtYears);
void computeErosionChangeStats(const HeightGrid& before, const HeightGrid& after, ErosionStats& stats);
// Fill ErosionStats volume bookkeeping: initialVolumeM3 / finalVolumeM3 and change statistics.
void finalizeErosionStats(const HeightGrid& before, const HeightGrid& after, ErosionStats& stats);

} // namespace tl::phys
