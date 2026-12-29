// Black-box impulses through the public mixer. Matched ambience removes
// unrelated wind, surf and spontaneous bubble events from every measurement.
#include "audio/audio.h"
#include "audio/contact_sources.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

namespace {
using namespace tl;
using Samples=std::vector<float>;
constexpr unsigned sr=48000, frames=12000;

void check(bool ok,const char* what){
    if(!ok){
        std::fprintf(stderr,"FAIL %s\n",what);
        std::exit(1);
    }
}

Samples render(const std::vector<ContactSound>& contacts,unsigned chunk=frames,bool other=false){
    AudioEngine audio;
    check(audio.init(sr,9876),"offline engine");
    if(other){
        audio.triggerThunder(0.01f,0.55f,-0.25f);
        audio.triggerFootstep(FootstepSurface::Wading);
    }
    for(auto c:contacts) audio.triggerContact(c);
    Samples samples(frames*2);
    for(unsigned k=0;k<frames;k+=chunk)
        audio.renderOffline(samples.data()+2*k,std::min(chunk,frames-k));
    for(float f:samples) check(std::isfinite(f) && std::abs(f)<=0.951f,"finite bounded mix");
    return samples;
}

Samples signal(ContactSound c){
    static const auto ambience=render({});
    auto s=render({c});
    for(size_t i=0;i<s.size();++i) s[i]-=ambience[i];
    return s;
}

double power(const Samples& s,int ear=-1){
    double p=0;
    for(size_t k=ear==1?1:0;k<s.size();k+=ear<0?1:2) p+=s[k]*s[k];
    return p;
}

double brightness(const Samples& s){
    double p=0;
    for(size_t k=2;k<s.size();++k){
        const double delta=s[k]-s[k-2];
        p+=delta*delta;
    }
    return p/power(s);
}

// Spectral line energy at a measured resonance, after initial grain noise.
double line(const Samples& s,double hz){
    double re=0,im=0;
    for(unsigned i=384;i<4096;++i){
        double angle=6.283185307179586*hz*i/sr;
        re+=s[2*i]*std::cos(angle);
        im+=s[2*i]*std::sin(angle);
    }
    return re*re+im*im;
}

unsigned arrival(const Samples& s){
    for(unsigned i=0;i<frames;++i)
        if(std::abs(s[2*i])+std::abs(s[2*i+1])>1e-6) return i;
    return frames;
}

void propagation(){
    ContactSound c{ContactMaterial::Rock,1,1,0,3.43f,0.75f};
    auto near=signal(c);
    check(arrival(near)==480,"10 ms direct delay");
    check(std::abs(power(near,1)/power(near,0)-7)<0.001,"equal-power right pan");
    c.pan=-0.75f;
    auto left=signal(c);
    check(std::abs(power(left,0)/power(left,1)-7)<0.001,"equal-power left pan");
    c.soundSpeedMps=686;
    check(arrival(signal(c))==240,"propagation speed");
    c.distanceM*=2;
    auto far=signal(c);
    double spread=power(left)/power(far);
    check(arrival(far)==480 && spread>3.95 && spread<4.1,"inverse-square spreading");
    c.occlusion=1;
    auto blocked=signal(c);
    check(power(blocked)<0.04*power(far) && brightness(blocked)<brightness(far),"occlusion loss");
    std::printf("Arrival %u samples, doubled range energy ratio %.4f, screened %.5f\n",
                arrival(near),spread,power(blocked)/power(far));
}

void materials(){
    ContactSound c{ContactMaterial::Timber,0.01f,1};
    auto timber=signal(c);
    c.workJ*=4;
    const double workRatio=power(signal(c))/power(timber);
    check(workRatio>3.96 && workRatio<4.01,"pressure squared tracks small impact work");
    c.workJ=0.01f;
    c.sizeM=std::sqrt(2.f);
    auto longPole=signal(c);
    check(line(timber,190.5)>30*line(timber,95.25) &&
          line(longPole,95.25)>30*line(longPole,190.5),"beam inverse-square bending frequency");
    c={ContactMaterial::Rock,1,1.5662f};
    auto stone=signal(c);
    c.sizeM*=0.5f;
    auto chip=signal(c);
    check(line(stone,1000)>100*line(stone,2000) && line(chip,2000)>100*line(chip,1000),
          "stone half-wavelength scales with diameter");
    c.material=ContactMaterial::Sand;
    auto sand=signal(c);
    check(power(sand)>0.01 && line(chip,2000)>40*line(sand,2000),"loose material without stone mode");
    for(auto material:{ContactMaterial::Timber,ContactMaterial::Rock,ContactMaterial::Sand}){
        c={material,1,0.85f};
        auto dry=signal(c);
        c.wetness=1;
        auto wet=signal(c);
        check(brightness(wet)<brightness(dry) && power(wet)<power(dry),"wet damping");
        std::printf("Material %d wet/dry energy %.3f, brightness %.3f\n",
                    int(material),power(wet)/power(dry),brightness(wet)/brightness(dry));
    }
}

void queue(){
    ContactSound good{ContactMaterial::Timber,200,2,0.4f,4,-0.3f};
    std::vector<ContactSound> bad;
    for(float x:{-1.f,std::numeric_limits<float>::infinity(),std::numeric_limits<float>::quiet_NaN()}){
        for(auto field:{&ContactSound::workJ,&ContactSound::sizeM,&ContactSound::distanceM,
                        &ContactSound::soundSpeedMps}){
            auto c=good;
            c.*field=x;
            bad.push_back(c);
        }
    }
    for(auto field:{&ContactSound::wetness,&ContactSound::pan,&ContactSound::occlusion}){
        auto c=good;
        c.*field=std::numeric_limits<float>::quiet_NaN();
        bad.push_back(c);
    }
    bad.push_back({});
    bad.push_back({ContactMaterial(20),1,1});
    check(render(bad)==render({}),"invalid impulses do not enter the mixer");
    bad.push_back(good);
    check(render(bad)==render({good}),"rejected inputs leave seed and queue unchanged");
    std::vector<ContactSound> events{good,{ContactMaterial::Rock,0.4f,0.3f},
                                   {ContactMaterial::Sand,1,0.12f,0.2f,3}};
    check(render(events,37,true)==render(events,frames,true),"stable across callback sizes and existing events");
    ContactSound distant{ContactMaterial::Sand,0.05f,1,0,150};
    std::vector<ContactSound> crowded(8,distant);
    check(render(crowded,61,true)==render({},frames,true),"waiting voices leave other sources unchanged");
    crowded.push_back(good);
    check(render(crowded)!=render({}),"close impact replaces a quiet pending voice");
    crowded.assign(128,{ContactMaterial::Rock,1e20f,0.01f});
    check(render(crowded,79)==render(crowded),"bounded deterministic overflow");
}
} // namespace

int main(){
    using namespace tl;
    ContactSources events;
    events.emit({{1,2,3},ContactMaterial::Rock,0,1,0});
    check(events.pending().empty(),"silent contact ignored");
    for(int i=1;i<=12;++i) events.emit({{4,1,0},ContactMaterial::Rock,float(i),2,0.35f});
    check(events.pending().size()==8,"bounded game-thread source buffer");
    for(auto& e:events.pending()) check(e.workJ>=5,"retain strongest work");
    auto rock=events.pending()[0];
    events.clear();
    check(events.pending().empty(),"sources consumed only once");
    AcousticScene sc;
    auto path=localContact(sc,rock,{0,1,0},{1,0,0},20);
    check(path.distanceM==4 && path.pan==1 && path.occlusion==0,"right-side direct path");
    sc.heightAt=[](void*,float x,float){return x>=1 && x<=3 ? 3.f : 0.f;};
    auto screened=localContact(sc,rock,{0,1,0},{-1,0,0},-10);
    check(screened.pan==-1 && screened.occlusion>0.5f && screened.soundSpeedMps<path.soundSpeedMps,
          "terrain screening and cold air");
    sc.listenerDepthM=1;
    sc.seaLevel=2;
    check(localContact(sc,rock,{0,1,0},{1,0,0},10).soundSpeedMps>1400,"submerged path");
    propagation();
    materials();
    queue();
    std::puts("PASS material contacts, work, propagation, handoff and deterministic offline mixing");
}
