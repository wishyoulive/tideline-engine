// Offline test for measured spatial surf. See docs/SURF_SOUND.md.
#include "audio/acoustics.h"
#include <cassert>
#include <cstdio>
#include <limits>
#include <vector>

using namespace tl;
using namespace tl::acoustics;

static std::vector<float> render(const AcousticScene& scene, const float listener[3]) {
    AudioEngine engine;
    engine.init(48000,0x9c153);
    AudioParams params;
    params.foam=0.2f;
    params.underwater=1;
    params.underwaterDepth=1;
    engine.updateParams(params);
    engine.updateAcousticScene(scene,listener,0);
    std::vector<float> samples(48000*2);
    engine.renderOffline(samples.data(),48000);
    double energy=0;
    for(float v: samples) { assert(std::isfinite(v)); energy+=v*v; }
    assert(energy>0);
    return samples;
}

int main() {
    SurfWaterSum wet{1024,512,512e6,512e5,0.0512,128,1024};
    SurfWaterSum mixed;
    mixed.add(wet,0.5).add({1024},0.5);
    auto sample=mixed.mean();
    assert(sample.valid() && sample.coverage==0.25f && sample.tkeM2S2==0.25f);
    assert(sample.depthM==2 && sample.surfacePerM2==1e6f && sample.submergedPerM2==1e5f);
    assert(std::abs(sample.radiusM()-0.00062035f)<1e-7f);
    mixed.surface=std::numeric_limits<double>::quiet_NaN();
    assert(!mixed.mean().valid());
    AcousticScene scene;
    scene.heightAt=[](void*,float,float){return -6.0f;};
    scene.surfSourceCount=2;
    scene.surfSources[0]={-6,0,-2,1};
    scene.surfSources[1]={ 6,0,-2,1};
    scene.surfSources[0].water={1};
    scene.surfSources[1].water=sample;
    scene.listenerWater={1};
    const float listener[3]={0,-1,0};
    PropSnapshot out{};
    assert(buildPropagationSnapshot(scene,listener,0,out));
    assert(out.surfCount==2 && out.measuredWater && out.eventPan>0);
    assert(out.surf[0].popRateHz==0 && out.surf[0].bubbleRateHz==0);
    assert(out.surf[1].popRateHz>0 && out.surf[1].bubbleRateHz>0);
    const auto noisy=render(scene,listener);
    assert(noisy==render(scene,listener));
    scene.surfSources[1].water.tkeM2S2=0;
    PropSnapshot calm{};
    assert(buildPropagationSnapshot(scene,listener,0,calm));
    assert(calm.surf[1].popRateHz<out.surf[1].popRateHz);
    assert(calm.surf[0].gain[0][1]==out.surf[0].gain[0][1]);
    assert(calm.surf[1].gain[0][1]<out.surf[1].gain[0][1]);
    assert(noisy!=render(scene,listener));
    scene.listenerWater=sample;
    assert(buildPropagationSnapshot(scene,listener,0,out));
    assert(out.bubbleExtinction[3]>0);
    std::puts("PASS wet-cell weighting, emitter direction and TKE, bubble size, local extinction, deterministic stereo");
}
