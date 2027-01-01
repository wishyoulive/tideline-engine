#pragma once
#include "gpu/vk.h"
#include "gpu/triangle_scene.h"
#include "render/target_budget.h"
#include "render/radiometry.h"
#include "render/grip_mesh.h"
#include "render/shadow_clipmaps.h"
#include "render/sun_pages.h"
#include "audio/rock_mesh.h"
#include "audio/moving_mesh.h"
#include "audio/contact_sources.h"
#include "world/world.h"
#include "world/rock_dynamics.h"
#include "core/math.h"
#include "core/detail.h"
#include "physics/engine/range_workers.h"
#include "sim/coast_contract.h"
#include "sim/coast_checkpoint.h"
#include "sim/atmosphere.h"
#include "sim/pore_state.h"
#include "sim/impulse_tiles.h"
#include "sim/wave_timestep.h"
#include "sim/surf_water.h"
#include "sim/coast_world.h"
#include "sim/coast_gpu_support.h"
#include "physics/engine/foliage.h"
#include "physics/engine/woody_contact.h"
#include "render/canopy_upload.h"
#include "render/forest_draw.h"
#include "render/ground_draw.h"
#include "physics/engine/root_water.h"
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace tl {
struct SurfaceTransfer;

// UBO layout: 78 float4 slots, must match shaders/common.slang FrameUB exactly.
// 0..26 = legacy slots, 27..31 = W5 p13..p17 (quality/clouds/flare), 32..35 = reflection VP rows,
// 36..58 = shared WaveUB (hdr[3], compA[10], compB[10], 368 B), 59..60 = p18..19 (water optics, precipitation, wind).
// 61..63 = outer shadow projection offsets, scale and texel pitch.
// 64 = atmosphere, 65..74 = CIE band weights, 75..77 = water transport and refraction.
struct UboData { float f[78][4]; };
struct WaveUboData { float f[23][4]; };

struct CameraState {
    V3 pos{0,2,15};
    float yawDeg = -3.0f;
    float pitchDeg = -7.5f;
    float fovDeg = 56.0f;
};

struct UiImage;
struct Checkpoint;
namespace phys { struct Player; struct PlayerEnvironment; }
struct CampAccess {
    int shelter=-1,fire=-1;
    double timber=0, fuel=0, rainKg=0;
};

class Renderer {
public:
    Gpu* gpu = nullptr;
    World* world = nullptr;
    int W = 1280, H = 720;
    int RW = 0, RH = 0;      // reflection target size
    int VW = 0, VH = 0;      // 3D scene size. UI and final quantisation stay at W,H.
    bool stagedPost = false, belowCloudBase = false;
    bool stagedBounce = false;
    int BW = 0, BH = 0;      // bloom target size
    int requestedShadow = 0;  // remember failed requests so a fallback is stable
    int SH = 2048;           // shadow map size
    int particleCount = sceneParticles;

    // public state for main / console
    bool skyDirty = true;
    bool shadowDirty = true;
    bool headless = true;
    double lastGpuMs = 0.0;
    // Per-pass GPU timestamp breakdown (ms): 0 swash,1 sky-gen/particles,2 reflection,3 main,4 bloom,5 post,6 total
    double lastPassMs[7]{};

    bool init(Gpu& g, World& w, int width, int height, const std::string& shotPath, bool headlessMode, bool benchmark=false);
    void shutdown();
    bool resizeTargets(int width, int height);
    void setShadowSize(int size);
    void simParticles(const CameraState& cam, double time, float dt);
    // Foliage weather coupling (live physics / interactive fills this every frame).
    bool weatherCoupled() const;
    const Atmosphere& atmosphere() const { return air; }
    Precipitation precipitationNow() const;
    void setFoliageWeather(const phys::fol::FoliageWeather& w){ foliageWeather = w; foliageWeatherExternal = true; }
    void initFoliage();
    bool restoreTerrain(const Checkpoint& session,bool newChart=false);
    void rebuildFoliageMesh();
    void uploadFoliageBuffers();
    uint32_t prepareHeldOrgan(uint32_t gpuNode);
    void stepFoliage(double time, float dt);
    void prepareDetail(const CameraState& cam);
    std::vector<phys::fol::DetachedPart>& harvestedParts(){ return foliage.detached; }
    bool carry(phys::fol::DetachedPart&,const CameraState&,V3 velocity,const phys::Player&,double dt);
    void clearGrip();
    const phys::GripPose& gripPose() const { return grip.pose; }
    int harvestNear(float x, float z, float vx, float vz); // E key harvest/detach foliage organ
    // Player interaction state (walk mode): feet world position, velocity, and a 0..1
    // footstep impulse (non-zero on the frame a foot lands). Feeds the particle emission
    // and swash wading kernels; zero in headless --shot so the deterministic baseline holds.
    void setPlayerInteraction(V3 feetPos, V3 velocity, float footImpulse);
    // Stamp a persistent sand footprint / compaction imprint into the deformation map
    // (world x,z in metres, yawRad = walking direction, strength 0..1, wetness 0..1).
    bool stampFootprint(float worldX, float worldZ, float yawRad, float strength, float wetness);
    int footprintStampCount() const { return footprintStamps; }
    // Swash shallow-water simulation (compute kernel swash_step_main, ping-pong RGBA32F state/bed).
    void initSwash(const std::string& mode, float seaLevel, double startTime=0);
    void stepSwash(double time, float dt);
    // Batched swash stepping: compute substep count, then record ALL substeps into one command
    // buffer (no per-substep queue submits / waits). Updates swashCur; caller refreshes scene
    // descriptors before drawing.
    int swashSubstepsFor(float dt);
    void recordSwashCompute(VkCommandBuffer cmd, double time, float dt, int nsub);
    bool dumpSim(const std::string& prefix);
    bool swashReady() const { return swashInited; }
    double swashInitialVolume() const { return simInitVolume; }
    const WaveTimestep& waveTimestep() const { return waveStep; }
    AcousticRockMesh rockAudioMesh;
    const AcousticGeometry* acousticMotion(float time);
    phys::Hydrology& hydrologyState() { return catchment; }
    const phys::Hydrology& hydrologyState() const { return catchment; }
    phys::SceneQuery sceneQuery();
    phys::Surface surfaceAt(double x, double z) const;
    const phys::Impact& lastImpact() const { return foliage.motion.strongest; }
    ContactSources contacts;
    size_t waterProbeCount() const { return probes.size(); }
    const float* shoreAudioTiles() const { return coastBackend == 1 && swTileShoreValid ? swTileShoreData.data() : nullptr; }
    SurfWater surfWaterAt(float x, float z) const;
    bool headlessAudio = false; // allow offline rendering with live acoustic source data
    const SwashAudioStats& swashAudioStats() const { return swAudio; }
    const WaveUboData& waveField() const { return waveData; }
    bool cameraUnderwater() const { return lastCamUnder; }
    bool rayLightingActive() const { return rays.active; }
    uint64_t rayBytes() const { return rays.scene.residentBytes(); }
    uint64_t rayBuilds() const { return rays.builds; }
    const ForestDraw& forestView() const { return forest; }
    const GroundDraw& groundCover() const { return undergrowth; }
    float cameraUnderDepth() const { return lastCamDepth; }
    bool renderFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels = nullptr);
    bool saveLdrPng(const std::string& path);
    bool saveReflDebugPng(const std::string& path);
    void regenerateSky();
    bool streamPlanet(CameraState& cam, Checkpoint* session=nullptr);
    bool travelTo(CameraState& cam,Checkpoint& session,double latitude,double longitude);
    bool captureSession(Checkpoint&, const CameraState&, double time);
    bool restoreSession(Checkpoint&,bool newRegion=false);
    const char* strikeRock(Checkpoint&, const CameraState&);
    std::span<const PoreSite> rockPores() const {return pores;}
    bool restoreRockStrikes(const Checkpoint&);
    const RockMotionState& rockMotion() const {return settlement.state();}
    std::span<const phys::RoundBody> movingClasts() const { return clasts; }
    const char* useTool(Checkpoint&, const CameraState&, char action);
    CampAccess campAccess(const Checkpoint&,const CameraState&,bool rain=false) const;
    double carriedOrgans() const;
    const char* useProvision(Checkpoint&,const CameraState&,int action);
    void advanceCamp(Checkpoint&,const CameraState&,double dt,phys::PlayerEnvironment&,double bodyY);
    void updateFieldwork(Checkpoint&, double dt);

    // ---- windowed presentation ----
    bool initSwapchain(VkSurfaceKHR surface, int width, int height);
    bool resizeSwapchain(int width, int height);
    void shutdownSwapchain();
    bool presentFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels = nullptr);
    bool hasSwapchain() const { return swapchainReady; }
    bool swapchainOutOfDate() const { return swapOutOfDate; }
    VkFormat swapchainFormat() const { return swapFormat; }
    VkExtent2D swapchainExtent() const { return swapExtent; }
    std::string pendingShotPath;      // if non-empty during presentFrame -> also renders offscreen LDR post; call saveScreenshot(path) afterwards
    bool saveScreenshot(const std::string& path);
    bool preferNoVsync = false;
    bool deferTargetResize = false;   // coalesce render-size changes during an F1 drag
    VkSurfaceKHR vkSurface = VK_NULL_HANDLE;
    int frameInFlight = 0;
    UiImage* uiImage = nullptr;       // W x H RGBA8; uploaded when dirty (ignored if size != W,H)

private:
    // Original height only at edited survey points in the current window.
    std::map<uint32_t,float> pristineHeights;
    void seedCanopy();
    bool enterRegion(CameraState&,Checkpoint*,const SurfaceTransfer&,bool relocate);
    // images & buffers
    Img heightTex, skyLut, hdr, depthImg, reflImg, reflDepth, shadowImg, bloomA, bloomB, ldrImg, dummy16, dummyR32, dummy8, uiTex;
    Img postScene;
    SkyLayers layers;
    Img skyMain, skyMirror;
    VkFramebuffer fbSkyMain=VK_NULL_HANDLE,fbSkyMirror=VK_NULL_HANDLE;
    VkPipeline pipeSkyLayer=VK_NULL_HANDLE, pipeSkyResolve=VK_NULL_HANDLE;
    VkPipeline pipeSkyProcedural=VK_NULL_HANDLE, pipeLayerProcedural=VK_NULL_HANDLE;
    VkPipeline pipeSkyLocal=VK_NULL_HANDLE, pipeLayerLocal=VK_NULL_HANDLE;
    VkPipeline skyPipeline(bool layer) const;
    bool hasClouds=false, proceduralSky=false, localSky=false;
    bool renderSkyLayer(VkCommandBuffer cmd, bool mirror);
    Img swashTex[2], bedTex[2];   // ping-pong RGBA32F: state (h,qx,qy,F) and bed (wet,sed,stranded,0)
    Img foamTex[2], foamAuxTex[2]; // ping-pong RGBA32F foam population (Ft,Fr,Gb,Nb) + aux (dx,dz,Ns,age)
    Img swashElevTex;            // R32F grid-resolution terrain elevation (+ rock obstacles for swash)
    Img matTex;                  // static canonical material texture (RGBA8 1024x640)
    phys::Hydrology catchment;
    phys::RootWater rootWater;
    Img catchmentTex, surfaceTex, mineralTex;
    std::vector<F4> mineralPixels;
    Buf catchmentStaging;
    bool catchmentDirty = false;
    bool initCarbonate();
    void advanceCatchment(double dt);
    void advanceFrameCatchment(double dt);
    void classifyGround(int i, float x, float z);
    void uploadCatchment(VkCommandBuffer cmd);
    Img shoreTex[2];             // ping-pong canonical shore state RGBA32F: wetness, dz, compaction, armouring
    Img cloudNoiseTex;           // 512^2 RGBA8 tileable 2D cloud weather/cirrus noise
    Img dropletPhaseTex;         // Angular response of gamma-distributed liquid droplets
    Atmosphere air;
    bool climateDirty=true, climateStaged=false;
    double airClock=0,airWater=0,airHeat=0;
    // The local weather and catchment share a 100 ms tick. Keep all
    // discharges when a single long frame advances more than one tick.
    std::array<phys::Hydrology::Fallout,10> fallout{};
    size_t falloutCount=0;
    // Two stacked 8³ bricks. Extinction and updrafts in the first,
    // diffuse photon flux and angular integral in the second.
    Img climateTex;
    V3 lightGridSun{};
    int lightGridSweeps=-1;
    double lightGridG=.85;
    int requestedLightSweeps() const;
    double dropletRadiusM() const;
    Buf climateStaging;
    Atmosphere::Forcing airForcing() const;
    void resetAtmosphere();
    void advanceAtmosphere(double dt);
    void stageAtmosphere(double catchmentDt=-1);
    void uploadAtmosphere(VkCommandBuffer cmd);
    Img cloudShapeTex;           // 64^3 RGBA8 tileable 3D cloud shape/billow/detail volume
    Buf terrainVB, terrainIB, oceanVB, oceanIB, rockVB, rockIB;
    RockDynamics settlement;
    GravelGeometry gravel;
    float rockMargin=0;
    void advanceRocks(double dt);
    void publishRockPoses(uint64_t moved);
    Buf particlesBuf;
    // Small fractured bodies have their own dynamic vertex stream. They are
    // excluded from the static triangle BVH to avoid collisions with themselves.
    struct ShelterVertex { V3 p,n,uvWet,info; };
    static_assert(sizeof(ShelterVertex)==48);
    std::vector<ShelterVertex> shelterVertices;
    std::vector<uint32_t> shelterIndices;
    bool shelterUpload=false;
    Buf shelterVB,shelterIB;
    phys::Grip grip;
    GripMesh handMesh;
    Buf handVB,handIB;
    bool handUpload=false;
    void stageHands(double wetness);
    void restoreGrip(const CameraState&,const phys::Player&);
    Buf poreUbo;
    std::vector<PoreSite> pores;
    double poreTime=0;
    void initPores(const Checkpoint* saved=nullptr);
    void publishPores();
    void advancePores(double dt,const phys::Hydrology::Forcing&);
    phys::GasBoundary poreBoundary(size_t,int&,const phys::Hydrology::Forcing&);
    void transferPoreLiquid(int i,const phys::GasFlux&,double);
    void stageShelters(Checkpoint&,double);
    void uploadActors();
    void drawActors(VkCommandBuffer,bool depthOnly);

    Buf clastVB;
    std::vector<phys::RoundBody> clasts;
    std::vector<float> clastRest;
    std::vector<uint32_t> clastFirst;
    void addClastBodies(size_t first);
    void rebuildClasts();
    void updateClasts(bool force=false);
    void drawClasts(VkCommandBuffer cmd);
    void advanceLooseBodies(double dt);
    static constexpr int sunViews=SunClipmaps::count+SunPages::maxUpdates;
    Buf uboMain, uboReflect, uboShadow[sunViews], uboPost, uboSky, uboBloomPre, uboBloomH, uboBloomV, uboSim, uboSwash, uboShore, uboFoam;
    Buf waveUbo;                 // 368 B shared WaveUB for GPU coast boundary
    Buf impulseBuf;
    ImpulseTiles impulseTiles;
    uint32_t swashUboStride = 256;
    Buf worldDataBuf;            // SSBO: MaterialRec[32] + RockRec[64]
    WaveUboData waveData{};
    float shortWaveVariance = 0.0f; // optical bands omitted by shallow-water displacement
    float waveKey[8] = {-999.0f,-999.0f,-999.0f,-999.0f,-999.0f,-999.0f,-999.0f,-999.0f};
    VkSampler sampClamp = VK_NULL_HANDLE, sampSky = VK_NULL_HANDLE, sampNoise = VK_NULL_HANDLE, sampShadow = VK_NULL_HANDLE;
    // GPU timestamp query pool (per-pass performance diagnostics; gracefully disabled if unsupported)
    VkQueryPool tsPool = VK_NULL_HANDLE;
    bool tsValid = false;
    uint32_t tsBits = 0;
    float tsPeriodNs = 0.0f;
    bool tsPending = false;
    int perfFrameCounter = 0;
    // The first seven timestamps and their log fields stay compatible with
    // earlier benchmarks. Fine timestamps are enabled on demand since they
    // may change scheduling, particularly on tile-based architectures.
    enum Stamp : uint32_t {
        Clipmaps=7, Pages, ReflectedGeometry, WaterDepth, Ground, Rocks, Canopy,
        Water, Sky, ScenePost, MirrorLayer, MainLayer, StampCount
    };
    bool breakdown=false;
    struct CpuTimes {
        double start=0, vegetation=0, prepare=0, acquire=0, record=0, wait=0;
    } cpu;
    void beginProfile();
    void mark(VkCommandBuffer cmd,Stamp s){ if(breakdown) tsWrite(cmd,s); }
    // Player footprint / sand deformation map (RGBA8 state: depression, compaction, wet imprint, rim)
    static constexpr int FOOTPRINT_RES = 2048;
    struct FootprintBounds {
        int x0 = FOOTPRINT_RES, z0 = FOOTPRINT_RES, x1 = -1, z1 = -1;
    } footprintDirty;
    Img footprintImg;
    Buf footprintStaging;
    Buf coastStage[5]; // save transfers and compatibility upload
    Buf displayCells;  // one mapped struct per CPU fluid cell
    VkDescriptorSetLayout displayLayout=VK_NULL_HANDLE;
    VkPipelineLayout displayPipeLayout=VK_NULL_HANDLE;
    VkDescriptorSet dsetDisplay=VK_NULL_HANDLE;
    VkPipeline pipeDisplay=VK_NULL_HANDLE;
    std::unique_ptr<CoastWorldSim> coast;
    int coastBackend = 0;          // 0 = CPU CoastalSim fallback, 1 = GPU compute backend
    bool gpuCoastReady = false;
    // GPU tile reduction for audio: 32x20 RGBA32F tiles, triple-buffered 10 KB readback (~20 Hz)
    Img swashTilesImg;
    Img swashTilesShoreImg;
    // Sparse copies of the actual conserved fields at the player and loose bodies.
    static constexpr int patchSide=CoastCheckpoint::patchSide, patchCells=CoastCheckpoint::patchCells,
                         maxPatches=CoastCheckpoint::maxPatches;
    using Probe=CoastCheckpoint::Probe;
    std::vector<Probe> probes, pendingProbes;
    std::vector<F4> probeData;
    Buf probeBuffer;
    Buf waveSignals;
    WaveTimestep waveStep;
    void recordProbes(VkCommandBuffer cmd);
    void consumeProbes();
    Buf swTileReadBuf[3];
    Buf swTileShoreBuf[3];
    int swTileWrite = 0;
    int swTilePending = -1;
    double swTileAccum = 0.0;
    std::vector<float> swTileShoreData; // per-tile mean wetness, bed dz, wet+foam proxy
    std::vector<SurfWaterSum> swTileWater;
    bool swTileShoreValid = false;
    SwashAudioStats swAudio;
    uint32_t precipitationCount = 0;
    bool lastCamUnder = false;
    float lastCamDepth = 0.0f;
    std::vector<uint8_t> footprintCpu;
    int footprintStamps = 0;

    // meshes
    detail::View detailView;
    struct DetailStats {
        unsigned gridTriangles=0, fullTriangles=0, lod[3]{}, leafGroups[2]{};
    } detailStats;
    struct Batch {
        uint32_t first, count;
        float x, z, halfX, halfZ;
        float y=0, halfY=0;
        uint32_t reduced[2]{}, reducedSize[2]{};
        float error[2]{};
        int level[2+SunClipmaps::count]{}; // independent view histories
    };
    std::vector<Batch> terrainBatches, oceanBatches, rockBatches;
    std::vector<float> terrainX, terrainZ;
    struct RayLighting {
        TriangleScene scene;
        VkDescriptorSetLayout binding=VK_NULL_HANDLE;
        VkPipelineLayout layout=VK_NULL_HANDLE;
        VkDescriptorPool pool=VK_NULL_HANDLE;
        VkDescriptorSet set=VK_NULL_HANDLE;
        VkPipeline pipeline=VK_NULL_HANDLE;
        V3 origin{};
        uint64_t budget=0,builds=0;
        bool requested=false,dirty=true,active=false,failed=false;
        unsigned settling=0;
    } rays;
    void prepareRayLighting(const CameraState& cam);
    bool createRayPipeline();
    void destroyRayLighting();
    static constexpr int gridTile=32;
    void updateTerrainErrors(int changed=-1);
    uint32_t terrainIndexCount = 0, oceanIndexCount = 0, rockIndexCount = 0;
    // Procedural cellular foliage
    phys::fol::FoliageSystem foliage;
    phys::fol::WoodyContact wood,campWood;
    bool withinReach(const CameraState&,V3 target,double limit) const;
    ForestDraw forest;
    GroundDraw undergrowth;
    std::unique_ptr<phys::RangeWorkers> simWorkers;
    int requestedWorkers=-1;
    phys::fol::FoliageWeather foliageWeather{};
    bool foliageWeatherExternal = false;
    bool foliageReady = false;
    double foliageAccum = 0.0;
    std::vector<phys::CoastalParams::Reaction> reactions;
    std::vector<phys::fol::FoliageLocalEnv> foliageLocals;
    uint64_t foliageMeshVersion = 0;
    uint32_t foliageIndexCount = 0, foliageVertexCount = 0;
    // Organ vertices stay in plant/node order. The two index streams
    // instead follow spatial bins, whose order can change at every edit.
    struct FoliageOrgan {
        struct Key {
            uint32_t node,plant,seed,leaf;
            phys::fol::NodeKind kind;
            phys::fol::LeafShape shape;
            uint32_t length,width;
            bool operator==(const Key&) const = default;
        } key;
        // A rest frame matters only for roots. Keep it out of the tens
        // of thousands of leaf records in a typical forest.
        struct Root {
            uint32_t collar,tip,x,z;
            std::array<uint64_t,4> rest;
            bool operator==(const Root&) const = default;
        };
        uint32_t vertexEnd,first,count,coarseFirst,coarseCount,partEnd;
        float reach,kgM2;
    };
    std::vector<FoliageOrgan> foliageCache;
    std::vector<FoliageOrgan::Root> foliageRoots;
    bool cachedAcoustics=false;
    struct FoliageDrawRange {
        float cx=0, cy=0, cz=0, radius=0, plantRadius=0;
        int level[2]{};
        bool visible=false;
        uint32_t first=0, count=0, coarseFirst=0, coarseCount=0;
        uint32_t tubeFirst[2]{}, tubeCount[2]{}; // stems, branches
    };
    VkDeviceSize foliageInstanceOffset = 0;
    uint32_t tubeIndexFirst[2]{}, tubeIndexCount[2]{};
    std::vector<FoliageDrawRange> foliageRanges;
    std::vector<uint32_t> foliagePlantRange;
    uint32_t foliageNodeCap = 0, foliagePlantCap = 0;
    canopy::Upload canopyUpload;
    MovingMesh movingAudio;
    uint32_t audioHeldNode=UINT32_MAX;
    std::vector<float> audioBed,audioBedTop;
    void cacheAcousticBed(std::span<const float> data,int x0=0,int z0=0,int width=SWASH_NX);
    // Inspection geometry shares the plant pipeline and a single node
    // pose. Cache it across frames, including pauses and inventory changes.
    Buf pickedVB,pickedIB;
    std::array<uint32_t,6> pickedKey{};
    uint32_t pickedIndexCount=0;
    bool pickedActive=false;
    Buf foliageVB, foliageIB, foliageNodeBuf, foliagePlantBuf;

    // descriptor layouts & pipeline layouts
    VkDescriptorSetLayout sceneLayout = VK_NULL_HANDLE, simLayout = VK_NULL_HANDLE, skyGenLayout = VK_NULL_HANDLE,
                          bloomLayout = VK_NULL_HANDLE, postLayout = VK_NULL_HANDLE, swashLayout = VK_NULL_HANDLE, shoreLayout = VK_NULL_HANDLE,
                          tileLayout = VK_NULL_HANDLE;
    VkPipelineLayout scenePipeLayout = VK_NULL_HANDLE, simPipeLayout = VK_NULL_HANDLE, skyGenPipeLayout = VK_NULL_HANDLE,
                     bloomPipeLayout = VK_NULL_HANDLE, postPipeLayout = VK_NULL_HANDLE, swashPipeLayout = VK_NULL_HANDLE, shorePipeLayout = VK_NULL_HANDLE,
                     fusedCoastLayout = VK_NULL_HANDLE, tilePipeLayout = VK_NULL_HANDLE;
    VkDescriptorPool descPool = VK_NULL_HANDLE;
    VkDescriptorSet dsetShadow[sunViews]{}, dsetReflect = VK_NULL_HANDLE, dsetMain = VK_NULL_HANDLE,
                      dsetSim = VK_NULL_HANDLE, dsetSky = VK_NULL_HANDLE,
                      dsetBloomPre = VK_NULL_HANDLE, dsetBloomH = VK_NULL_HANDLE, dsetBloomV = VK_NULL_HANDLE,
                      dsetPost = VK_NULL_HANDLE, dsetResolve = VK_NULL_HANDLE, dsetSwash[2] = {VK_NULL_HANDLE, VK_NULL_HANDLE},
                      dsetShore[2] = {VK_NULL_HANDLE, VK_NULL_HANDLE}, dsetTiles = VK_NULL_HANDLE;

    // render passes & framebuffers
    VkRenderPass shadowRP = VK_NULL_HANDLE, reflRP = VK_NULL_HANDLE, mainRP = VK_NULL_HANDLE, ldrRP = VK_NULL_HANDLE;
    VkFramebuffer fbShadow = VK_NULL_HANDLE, fbRefl = VK_NULL_HANDLE, fbMain = VK_NULL_HANDLE, fbLdr = VK_NULL_HANDLE;

    // pipelines
    VkPipeline pipeWeave=VK_NULL_HANDLE,pipeGrip=VK_NULL_HANDLE;
    VkPipeline pipeTerrainAir = VK_NULL_HANDLE, pipeTerrainMirror = VK_NULL_HANDLE;
    VkPipeline pipeSky = VK_NULL_HANDLE, pipeTerrain = VK_NULL_HANDLE, pipeRock = VK_NULL_HANDLE, pipeDepth = VK_NULL_HANDLE, pipeTerrainDepth = VK_NULL_HANDLE,
               pipeOcean = VK_NULL_HANDLE, pipeOceanCover = VK_NULL_HANDLE, pipeParticles = VK_NULL_HANDLE, pipePost = VK_NULL_HANDLE,
               pipeBloomPre = VK_NULL_HANDLE, pipeBloomH = VK_NULL_HANDLE, pipeBloomV = VK_NULL_HANDLE,
               pipeSkyGen = VK_NULL_HANDLE, pipeSim = VK_NULL_HANDLE, pipeSwash = VK_NULL_HANDLE, pipeShore = VK_NULL_HANDLE,
               pipeFusedCoast = VK_NULL_HANDLE, pipeCoastTiles = VK_NULL_HANDLE, pipeFoliage = VK_NULL_HANDLE, pipeFoliageDepth = VK_NULL_HANDLE;

    // swapchain (windowed)
    bool swapchainReady = false;
    bool swapOutOfDate = false;
    bool swapFormatSrgb = false;
    VkSwapchainKHR swapchain = VK_NULL_HANDLE;
    VkFormat swapFormat = VK_FORMAT_B8G8R8A8_UNORM;
    VkExtent2D swapExtent{};
    VkPresentModeKHR swapPresentMode = VK_PRESENT_MODE_FIFO_KHR;
    std::vector<VkImage> swapImages;
    std::vector<VkImageView> swapViews;
    std::vector<VkFramebuffer> swapFbs;
    VkRenderPass swapRP = VK_NULL_HANDLE;
    VkPipeline pipeSwapPost = VK_NULL_HANDLE;
    VkPipeline pipeBelowPost = VK_NULL_HANDLE, pipeBelowScene = VK_NULL_HANDLE, pipeBelowSwap = VK_NULL_HANDLE;
    VkRenderPass postSceneRP = VK_NULL_HANDLE;
    VkFramebuffer fbPostScene = VK_NULL_HANDLE;
    VkFramebuffer fbBounce = VK_NULL_HANDLE;
    VkPipeline pipeBounce = VK_NULL_HANDLE;
    VkPipeline pipePostScene = VK_NULL_HANDLE, pipeResolve = VK_NULL_HANDLE, pipeSwapResolve = VK_NULL_HANDLE;
    VkSemaphore semAcquire = VK_NULL_HANDLE;
    std::vector<VkSemaphore> semRender;
    VkFence fence = VK_NULL_HANDLE;
    VkCommandBuffer frameCmd = VK_NULL_HANDLE, presentCmd = VK_NULL_HANDLE;
    Buf uiStaging;
    bool everPresented = false;
    std::string shotPath;

    // sun/shadow state computed per frame
    float clipMain[4][4]{}, clipRefl[4][4]{};
    V4 sunDirIntensity{}, sunColor{};
    radiometry::Sunlight spectrum{5772};
    double spectrumK=5772;
    std::array<double,4> lastOptics{-1,-1,-1,-1};
    radiometry::Water waterLight{18,35,0.018,0.0044};
    std::array<double,4> lastSun{0,0,0,-1};
    radiometry::RGB incident{};
    void refreshOptics();
    V3 lightDir{};
    SunClipmaps shadows;
    SunPages sunPages;
    Img sunPageAtlas;
    Buf sunPageTable;
    VkFramebuffer fbSunPages=VK_NULL_HANDLE;
    bool pagesRequested=false;
    void configureSunPages(int requested);
    int shadowCasters=-1;
    unsigned shadowMask=0;
    float seaLevel = 0.0f, mirrorHeight = 0.0f;
    Buf riverVB{}, riverIB{};
    uint32_t riverIndexCount = 0;
    VkPipeline pipeRiver = VK_NULL_HANDLE;
    bool rebuildRiver();
    void drawRiver(VkCommandBuffer cmd) const;

    // swash sim state
    int swashCur = 0;
    bool swashInited = false;
    // Far offshore the spectral surface owns buoyancy and displacement.
    // Tide can vary by five metres, so leave a full shelf transition zone.
    bool openOcean = false;
    bool dryWaterGrids = false; // both ping-pong copies are empty
    bool canSkipOcean(const SwashParams& sp) const;
    float waterClock = 0, minimumTerrain = 0;
    bool shoreMirrored = false;
    SwashInitMode swashInitMode = SwashInitMode::Beach;
    double simInitVolume = 0.0;
    double simMinBed = 0.0;
    uint32_t simFrame = 0;
    int swashSubstepWarned = 0;
    uint64_t coastValidationFails = 0;
    V3 playerFeet{};
    V3 playerVel{};
    float playerSpeed = 0.0f;
    float playerFootImpulse = 0.0f;

    // helpers
    void createImages(int width, int height);
    void destroyImages();
    void createSizeDependentImages();
    void destroySizeDependentImages(bool keepWindow = false);
    uint64_t autoBudget = 0;
    uint32_t budgetFrame = 0;
    AdaptiveScale adaptive;
    bool allowFeedback=false;
    double submittedMs=0;
    bool configureScale(int width,int height);
    bool updateTargets(double fallbackMs);
    TargetPlan targetPlan(int width, int height, int shadow = 0) const;
    bool targetsReady() const;
    void createSizeFramebuffers();
    void createWindowImages();
    void destroyWindowImages();
    bool createSwapExchange(int width, int height);
    bool createSwapRenderResources();
    bool createSwapObjects(int width, int height);
    void destroySwapObjects();
    void cmdScene(VkCommandBuffer cmd, const CameraState& cam, double time, float dt, bool advanceParticles);
    void tsWrite(VkCommandBuffer cmd, uint32_t idx);
    void tsReadback();
    void uploadCloudVolumes();
    void cmdBloom(VkCommandBuffer cmd);
    void cmdPostLdr(VkCommandBuffer cmd);
    void cmdPostScene(VkCommandBuffer cmd);
    void drawPost(VkCommandBuffer cmd, VkRenderPass pass, VkFramebuffer fb, VkExtent2D extent,
                  VkPipeline pipe, VkDescriptorSet set, bool srgb=false);
    void cmdPostSwap(VkCommandBuffer cmd, uint32_t imageIndex);
    void cmdUploadUi(VkCommandBuffer cmd, int rows);
    void cmdUploadFootprints(VkCommandBuffer cmd);
    void createRenderPasses();
    void createPipelines();
    void createDescriptorSets();
    void writeDescriptors();
    void writeSwashDescriptors();
    void writeShoreDescriptors();
    void writeSceneSwashDescriptors();
    void writeFoamSceneDescriptors();
    void recordGpuCoastCompute(VkCommandBuffer cmd, double time, float dt, int nsub);
    void uploadSwashTextures(const std::vector<float>& state, const std::vector<float>& bed,
                             const std::vector<float>& foam, const std::vector<float>& foamAux);
    void startCpuFallback(const char* reason);
    bool initCoastDisplay();
    bool fillCoastStaging();
    float displayElevation(int x,int z) const;
    void recordCoastDisplay(VkCommandBuffer cmd);
    void uploadCoastSnapshotImmediate();
    void recordCoastUpload(VkCommandBuffer cmd);
    void generateMeshes(bool rocksOnly = false);
    void uploadWorldData();
    void refreshRocks();
    void refreshBed(float cx,float cz,float radius);
    void refreshGround(float cx,float cz,bool all=false);
    void uploadHeightmap(int changed=-1);
    void initParticles();
    void updateUboBuffers(const CameraState& cam, double time, float dt);
    void refreshWaveField();
    void writeWaveUbo();
    float evalWaveHeightCpu(float x, float z, float t, float depth) const;
    bool captureCoast(CoastCheckpoint&);
    bool restoreCoast(const CoastCheckpoint&);
    bool ensureCoastStage();
    void releaseCoastStage();
    void recordCoastTiles(VkCommandBuffer cmd, double time, float dt);
    void consumeCoastTiles();
    void cmdGenerateSky(VkCommandBuffer cmd);
    void cmdParticles(VkCommandBuffer cmd, bool compute, double time, float dt);
    void buildClipMatrices(const CameraState& cam);
    int resolvedQuality() const;
    void setCommon(UboData& d, const CameraState& cam, double time, float dt, int passMode, int pw, int ph, V3 camPosOverride);
    void computeBloomAndPost(VkCommandBuffer cmd, bool swapchainTarget);
};

// Minimal RGBA8 UI overlay generated by CPU (stroke font / console / HUD)
struct UiImage {
    int w = 0, h = 0;
    std::vector<uint8_t> pixels;
    bool dirty = true;
    int dirtyRows = 0;  // Positive values limit the upload to the top rows. Zero uploads the full image.
};

} // namespace tl
