// Near-field surf at a moving listener, including peaks between 48 kHz samples.
#include "audio/audio.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <vector>

namespace {
using namespace tl;
using Samples = std::vector<float>;
constexpr int rate = 48000;
constexpr double pi = std::numbers::pi;
void check(bool ok,const char* what) {
    if (!ok) {
        std::fprintf(stderr,"FAIL %s\n",what);
        std::exit(1);
    }
}

Samples walk(float wave,float foam,int chunk) {
    AudioEngine engine;
    check(engine.init(rate,0x14d742),"initialization");
    AcousticScene scene;
    scene.heightAt = [](void*,float,float){return -2.0f;};
    scene.surfSourceCount=6;
    for(int k=0;k<6;k++) scene.surfSources[k] = {3.f*k-7.5f,0,-1,1};
    AudioParams p;
    p.windSpeed=scene.windSpeed=4;
    p.waveEnergy=wave;
    p.foam=scene.foam=foam;
    p.shoreFlow=wave;
    p.camVelX=1;
    engine.updateParams(p);
    Samples samples(2*rate*4);
    constexpr int visit = rate/8;
    for(int i=0;i<4*rate;i+=visit) {
        float pos[]{-2.f+float(i)/rate,1.65f,0};
        engine.updateAcousticScene(scene,pos,0.3f*pos[0]);
        for(int j=0;j<visit;j+=chunk) {
            engine.renderOffline(&samples[2*(i+j)],std::min(visit-j,chunk));
        }
    }
    return samples;
}

// Approximate reconstruction on three extra phases with a windowed sinc.
double peak4x(const Samples& s) {
    constexpr int n=16;
    double peak=0;
    for(float v:s) peak=std::max(peak,std::abs(double(v)));
    for(int phase=1;phase<=3;++phase) {
        double norm=0;
        std::array<double,2*n> h{};
        for(int j=0;j<2*n;++j) {
            double x=pi*(j+1-n-0.25*phase);
            h[j]=std::sin(x)/x*(0.5+0.5*std::cos(x/n));
            norm+=h[j];
        }
        for(int i=0;i+4*n<=int(s.size());++i) {
            double v=0;
            for(int j=0;j<2*n;++j) v+=h[j]*s[i+2*j];
            peak=std::max(peak,std::abs(v/norm));
        }
    }
    return peak;
}

// Average power around a frequency over 10 ms windows in both ears.
double band(const Samples& s,int hz) {
    double power=0;
    constexpr int n=rate/100;
    for(int offset=-200;offset<=200;offset+=100) {
        double k=2*std::cos(2*pi*(hz+offset)/rate);
        for(int base=2*rate;base<int(s.size());base+=2*n) {
            for(int ear:{0,1}) {
                double a=0,b=0;
                for(int j=0;j<n;j++) {
                    double t=s[base+ear+2*j]+k*a-b;
                    b=a;
                    a=t;
                }
                power+=a*a+b*b-k*a*b;
            }
        }
    }
    return power;
}

double rms(const Samples& s) {
    double sum=0;
    for(size_t i=2*rate;i<s.size();++i) sum+=s[i]*s[i];
    return std::sqrt(sum/(s.size()-2*rate));
}
}

int main() {
    auto shore=walk(1.2f,0.65f,480);
    check(shore==walk(1.2f,0.65f,137),"callback size invariance while turning");
    auto calm=walk(0.2f,0.05f,480);
    auto storm=walk(2.8f,1.8f,480);
    double level=rms(shore),normalPeak=peak4x(shore),stormPeak=peak4x(storm);
    double crossover=band(shore,3800)/std::sqrt(band(shore,2500)*band(shore,5700));
    double hiss=band(shore,13500)/band(shore,2000);
    std::printf("RMS calm %.4f surf %.4f storm %.4f, reconstructed peaks %.4f %.4f, "
                "crossover %.4f, high/mid %.4f\n",rms(calm),level,rms(storm),
                normalPeak,stormPeak,crossover,hiss);
    check(level>0.035 && level<0.21,"room for other sounds in the surf mix");
    check(level>2*rms(calm) && rms(storm)>1.25*level,"wave energy increases loudness");
    check(normalPeak<0.98 && stormPeak<1,"headroom across resampling phases");
    check(crossover>0.45 && crossover<2,"no cancellation around the upper crossover");
    check(hiss>0.002 && hiss<0.28,"airborne detail without a white-noise shelf");
}
