#pragma once
#include "core/math.h"
#include "world/shore_state.h"
#include "world/surface_region.h"
#include <vector>
#include <memory>
#include <string>

namespace tl {

struct Boulder {
    float x, z;
    float rx, ry, rz;
    float rot;
    uint32_t seed;
    int subdiv;
};

struct CameraPreset {
    std::string name;
    float x, z;
    float eyeHeight;   // above terrain
    float yawDeg;      // 0 = looking toward -Z (ocean)
    float pitchDeg;
    float fovDeg;
    double sunElDeg;
    double sunAzDeg;
    double time;       // wave time snapshot
};

struct PlanetStream;
class SurfaceRivers;
struct SurfaceFrame;
namespace phys { class PlanetTerrain; }
// Coordinates are local metres in the currently loaded sector. Positive
// discharge enters at the inland (+Z) grid edge and flows seaward (-Z).
struct RiverChart {
    int outlet = -1, order = 0;
    double mouthLat = 0, mouthLon = 0, catchmentM2 = 0, dischargeM3s = 0;
    double mouthX = 0, sourceX = 0, sourceZ = 0, widthM = 0, depthM = 0;
    double velocityMps = 0, slope = 0, sourceDxDz = 0, phaseRad = 0;
    double centerX(double z) const;              // local channel centre
    double widthAt(double z) const;              // water surface width
    double depthAt(double x) const;              // depth at sourceZ
    double fluxM2s(double x) const;              // volume rate per metre
    double fluxM3s(double x0,double x1) const;   // integrated boundary flow
};

struct PlanetSite {
    int32_t tileX=0,tileZ=0;
    F4 basis{1,0,0,1},offset{};
    double aridity=0;
    double coastLat = 0, coastLon = 0;
    double annualTempC = 0, annualRainM = 0, gravity = 9.81;
    double convergencePerMyr = 0, sandFraction = 0, peakRunoffM3Yr = 0;
    std::string biome, soil;
    RiverChart river;
    std::shared_ptr<const SurfaceRivers> courses;
};

struct World {
    static constexpr int HM = 1024;
    static constexpr float HM_MIN = -512.0f;
    static constexpr float HM_SPAN = 1024.0f;
    std::vector<float> heights; // HM*HM
    std::vector<Boulder> boulders;
    std::vector<CameraPreset> presets;
    // Canonical shore/material/rock state (see world/shore_state.h + world/rock_gen.cpp).
    std::vector<MaterialRec> materials;   // 32 entries
    std::vector<RockClast> clasts;        // settled fragments, replayed with the region
    std::vector<RockRec> rocks;           // up to 64 boulders
    std::vector<uint8_t> matTex;          // 1024x640 RGBA8 (SWASH grid): matId, flags, d50 class, manning mul
    uint32_t seed = 1337;
    // Preserve the reference beach and derive independent deterministic streams
    // for terrain, stone and vegetation on other maps.
    uint32_t variation() const { return seed ^ 1337u; }

    void generate(uint32_t s);
    // The anchor and sector identify this terrain window without serializing heights.
    static constexpr int sectorWidth = 128;
    bool isPlanet = false;
    double latitude = 0, longitude = 0;
    int64_t planetSector = 0;
    PlanetSite site;
    std::shared_ptr<PlanetStream> planetStream;
    std::vector<float> shoreSamples;
    bool generatePlanet(uint32_t s, double latitudeDeg, double longitudeDeg,
                        int64_t sector = 0, bool river = false);
    bool generateSurface(uint32_t s,double latitudeDeg,double longitudeDeg,int64_t region=0);
    bool surfaceMode() const { return isPlanet && surfaceRegionValid(planetSector); }
    const phys::PlanetTerrain* planet() const;
    bool chartFrame(SurfaceFrame& frame) const;
    bool riverMode() const { return isPlanet && site.river.outlet>=0; }
    const SurfaceRivers* rivers() const { return site.courses.get(); }
    bool loadSector(int64_t sector);
    void finishTerrain();
    float heightAt(float x, float z) const;
    float heightAtRaw(float x, float z) const; // procedural function
    float shoreZ(float x) const;
    V3 normalAt(float x, float z) const;
    float slope(float x, float z) const;
    // Canonical queries for audio/footsteps/rendering.
    int materialIndexAt(float x, float z) const;
    const MaterialRec& materialRec(int idx) const;
    float rockTopAt(float x, float z) const;  // max solid boulder top above terrain (or -1e30)

    // sunlight direction pointing toward the sun, from degrees above horizon / azimuth (0 = -Z, positive = +X)
    static V3 sunDirection(double elDeg, double azDeg);
    // camera basis from yaw/pitch; yaw 0 looks toward -Z, positive turns toward +X
    static void cameraBasis(float yawDeg, float pitchDeg, V3& fwd, V3& right, V3& up);
};

} // namespace tl
