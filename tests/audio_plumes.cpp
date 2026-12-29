// CPU-only checks for measured water, propagation and the realtime handoff.
#include "audio/acoustics.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <thread>
#include <vector>

using namespace tl;
using namespace tl::acoustics;

namespace {
constexpr float listener[3]{0,-1,0};
constexpr int sr = 48000;
constexpr float pi = 3.14159265358979323846f;

void check(bool ok, const char* name) {
    if (!ok) {
        std::fprintf(stderr,"FAIL %s\n",name);
        std::exit(1);
    }
}

SurfWater bubbles(float radius=0.00025f, float number=8e6f) {
    return SurfWater{1,0,number,(4*pi/3)*number*radius*radius*radius,2,2};
}

struct Transect {
    int calls = 0;
    float x = 6, width = 0.4f;
    SurfWater patch = bubbles();
    static SurfWater sample(void* context, float x, float) {
        auto& t = *static_cast<Transect*>(context);
        ++t.calls;
        return std::abs(x-t.x)<t.width ? t.patch : SurfWater{1};
    }
};

AcousticScene sceneWith(Transect& transect) {
    AcousticScene s;
    s.waterAt = Transect::sample;
    s.waterUser = &transect;
    s.heightAt = [](void*,float,float) { return -7.0f; };
    s.surfSourceCount = 2;
    s.surfSources[0] = {-12,0,0,1,-1,{1}};
    s.surfSources[1] = { 12,0,0,1,-1,{1}};
    s.listenerWater = {1};
    return s;
}

PropSnapshot trace(const AcousticScene& scene, float yaw=0) {
    PropSnapshot sn;
    check(buildPropagationSnapshot(scene,listener,yaw,sn),"valid scene");
    return sn;
}

void checkPlume() {
    Transect t;
    auto s = sceneWith(t);
    auto sn = trace(s);
    check(t.calls==2*(kPlumeSegments-1),"fixed sample count");
    check(sn.plumeCount==1 && sn.surfCount==2,"one spatially resolved plume");
    const auto& p = sn.plumes[0];
    check(std::abs(p.depthM-1)<1e-6f && std::abs(p.radiusM-0.00025f)<1e-8f,"emitter radius and pressure");
    check(p.gainR>p.gainL && p.delayR<p.delayL &&
          std::abs(0.5f*(p.delayR+p.delayL)*sn.speedOfSound-6)<1e-5f,"emitter travel and head delay");
    const float c = sn.speedOfSound;
    for (int b=0; b<kBands; ++b) {
        const float f = kBandCenterHz[b], n = 0.5f*t.patch.submergedPerM2;
        const double r = f/minnaertFreq(p.radiusM,0.5f);
        const double k = 2*pi*f/c;
        const auto coupled = k*k+4.0*pi*n*p.radiusM*r*r/
            std::complex<double>(1-r*r,-r/minnaertQ(p.radiusM,c));
        const float alpha = float(std::sqrt(coupled).imag());
        check(std::abs(alpha-bubbleExtinctionNpPerM(f,p.radiusM,n,0.5f,c))<1e-5f,
              "amplitude loss agrees with complex wavenumber");
        const float expected = std::min(2.f,alpha)*std::hypot(12.f,1.f)/kPlumeSegments;
        check(std::abs(sn.surf[1].bubbleLossNp[b]-expected)<1e-5f,"integrated plume attenuation");
        check(sn.surf[0].bubbleLossNp[b]==0,"clear ray stays clear");
    }
    check(sn.surf[1].bubbleLossNp[3]>sn.surf[1].bubbleLossNp[0],"high frequency screening");
    const auto turn = trace(s,pi);
    check(turn.plumes[0].gainL>turn.plumes[0].gainR && turn.plumes[0].delayL<turn.plumes[0].delayR,
          "listener rotation reverses arrival");
    std::printf("Plume at 6 m, losses %.6f to %.6f Np, ear delay %.3f ms\n",
                sn.surf[1].bubbleLossNp[0],sn.surf[1].bubbleLossNp[3],1000*(p.delayL-p.delayR));
    t.patch.coverage = 0;
    auto dry = trace(s);
    check(dry.plumeCount==0 && dry.surf[1].bubbleLossNp[3]==0,"dry patch has no bubbles");
    t.patch = bubbles();
    t.patch.depthM = std::numeric_limits<float>::quiet_NaN();
    const auto invalid = trace(s);
    check(std::isfinite(invalid.surf[1].bubbleLossNp[3]) && invalid.plumeCount==0,"bad data falls back");
    s.listenerDepthM = 0;
    t.calls = 0;
    check(!trace(s).underwater && !t.calls,"local wave trough avoids unnecessary underwater samples");
    s.listenerDepthM = 0.6f;
    check(trace(s).underwater,"local wave overrides tide");
}

void checkEdges() {
    Transect t;
    auto s = sceneWith(t);
    s.waterAt = nullptr;
    s.surfSources[0].water = {};
    s.surfSources[1].water = {0};
    check(std::abs(trace(s).offshoreMix-0.5f)<1e-6f,"a dry source preserves offshore events elsewhere");
    s.surfSources[1].water = {};
    const auto sea = trace(s);
    SurfWaterSum full{1,1,1e6,1e5,0.0001,0.5,2};
    s.surfSources[1].water = full.mean(surfWaterEdgeWeight(0));
    auto edge = trace(s);
    check(edge.surf[1].gain[1][1]==sea.surf[1].gain[1][1] && edge.offshoreMix==1,
          "outer boundary matches the sea model");
    float last = 1;
    for (int i=1; i<=128; ++i) {
        s.surfSources[1].water = full.mean(surfWaterEdgeWeight(float(i)/128));
        const auto now = trace(s);
        check(now.offshoreMix<last && last-now.offshoreMix<0.006f,"monotone measurement blend");
        last = now.offshoreMix;
    }
    check(std::abs(last-0.5f)<1e-6f,"full measurement after one tile");
    double previous = 0, worst = 0;
    for (int step=0; step<=420; ++step) {
        float range = 31+step*0.1f;
        AcousticScene coast;
        coast.heightAt = s.heightAt;
        coast.surfSourceCount = 6;
        for (int i=0; i<6; ++i)
            coast.surfSources[i] = {float((i+1)/2)*(i%2 ? -16 : 16),0,-range,1,-1,{}};
        blendOffshoreSurf(coast,0,0,0,1);
        int n = coast.surfSourceCount;
        check(n>=3 && n<=6,"emitter budget");
        double power = 0;
        for (int i=0; i<n; ++i) power += std::pow(coast.surfSources[i].strength,2)/n;
        check(std::abs(power-1)<1e-6,"equal source power across handover");
        auto snapshot = trace(coast);
        double energy = 0;
        for (int i=0; i<n; ++i)
            for (const auto& ear : snapshot.surf[i].gain)
                for (float gain : ear) energy += gain*gain;
        if (previous>0) worst = std::max(worst,std::abs(energy/previous-1));
        previous = energy;
    }
    std::printf("Largest direct energy change per 10 cm %.3f%%\n",100*worst);
    check(worst<0.04,"continuous offshore handover");
}

std::vector<float> render(AcousticScene scene, int chunk, bool doublePublish=false) {
    AudioEngine engine;
    check(engine.init(sr,0x59ace),"init");
    AudioParams params;
    params.underwater = 1;
    params.underwaterDepth = 1;
    params.windSpeed = params.waveEnergy = 0;
    engine.updateParams(params);
    if (doublePublish) engine.updateAcousticScene(scene,listener,pi);
    engine.updateAcousticScene(scene,listener,0);
    constexpr int frames = sr*4;
    std::vector<float> samples(2*frames);
    for (int i=0; i<frames; i+=chunk)
        engine.renderOffline(samples.data()+i*2,std::min(frames-i,chunk));
    return samples;
}

void checkAudio() {
    Transect t;
    t.x = 2;
    t.width = 2;
    auto s = sceneWith(t);
    const auto noisy = render(s,sr*4);
    check(noisy==render(s,113,true),"callback size and two rapid publishes preserve exact audio");
    t.patch = {1};
    const auto clear = render(s,128);
    double power[2]{};
    for (size_t i=2*sr; i<noisy.size(); ++i) {
        const double d = noisy[i]-clear[i];
        power[i%2] += d*d;
    }
    std::printf("Isolated right plume energy L %.7g R %.7g\n",power[0],power[1]);
    check(power[1]>1e-6 && power[1]>2*power[0],"audible bubbles on the measured side");
}

void checkMotion() {
    Transect t;
    auto s = sceneWith(t);
    s.surfSourceCount = 1;
    s.surfSources[0] = {0,0,0,1,-1,{1}};
    s.listenerDepthM = 0;
    const float centre[]{0,0,0};
    PropSnapshot colocated;
    check(buildPropagationSnapshot(s,centre,0,colocated) && colocated.surfCount==1 &&
          colocated.surf[0].gain[0][3]==colocated.surf[0].gain[1][3],"centre crossing stays audible");

    AudioEngine still, turn;
    AudioParams params;
    params.camVelX = 11;
    s.surfSources[0].x = 18;
    const float air[]{0,1.6f,0};
    std::vector<float> samples(sr*2);
    for (auto* engine : {&still,&turn}) {
        check(engine->init(),"motion init");
        engine->updateParams(params);
        engine->updateAcousticScene(s,air,0);
        engine->renderOffline(samples.data(),sr);
    }
    turn.updateAcousticScene(s,air,pi);
    float first[64], expected[64];
    still.renderOffline(expected,32);
    turn.renderOffline(first,32);
    double difference = 0, reference = 0;
    for (int i=0; i<64; ++i) {
        difference += std::pow(first[i]-expected[i],2);
        reference += expected[i]*expected[i];
    }
    std::printf("First 32 frames of a 180 degree turn, relative RMS change %.5f\n",
                std::sqrt(difference/reference));
    check(difference<0.001*reference,"previous Doppler delay survives listener rotation");
    turn.updateAcousticScene(s,air,0);
    turn.renderOffline(first,32);
    check(turn.acousticSurfCount()==1,"publication during fade");
}

void checkStress() {
    Transect t;
    t.width = 100;
    auto s = sceneWith(t);
    s.surfSourceCount = kMaxSurfSrc;
    for (int i=0; i<kMaxSurfSrc; ++i)
        s.surfSources[i] = {float(i*4-10),0,-6,1,-1,t.patch};
    AudioEngine engine;
    check(engine.init(),"stress init");
    AudioParams params;
    params.underwater = 1;
    params.underwaterDepth = 1;
    params.camVelX = 9;
    engine.updateParams(params);
    engine.updateAcousticScene(s,listener,0);
    constexpr int frames = sr*2;
    std::vector<float> output(frames*2);
    const auto begin = std::clock();
    engine.renderOffline(output.data(),frames);
    std::printf("Six-source stereo CPU %.2f ms per simulated second\n",
                500.*(std::clock()-begin)/CLOCKS_PER_SEC);
    std::atomic<bool> go{false};
    std::thread producer([&] {
        while (!go.load()) std::this_thread::yield();
        for (int i=0; i<512; ++i) {
            s.surfSourceCount = 1+i%6;
            engine.updateAcousticScene(s,listener,i%2 ? pi : 0);
        }
    });
    go.store(true);
    for (int i=0; i<frames; i+=64) {
        engine.renderOffline(output.data()+2*i,64);
        check(engine.acousticSurfCount()>=1 && engine.acousticSurfCount()<=6 &&
              engine.acousticUnderwater() && std::isfinite(engine.acousticRt60()),"concurrent telemetry");
    }
    producer.join();
    for (float x : output) check(std::isfinite(x) && std::abs(x)<=1,"finite stereo during rapid turns");
}
} // namespace

int main() {
    checkPlume();
    checkEdges();
    checkAudio();
    checkMotion();
    checkStress();
    std::puts("PASS plume transport, hearing direction, edge continuity, offline replay and scene publication");
}
