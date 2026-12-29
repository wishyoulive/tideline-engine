#include "render/radiometry.h"
#include "physics/engine/spectral_rt.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl::radiometry;
namespace srt=tl::phys::srt;
int main(){
    std::array<double,Sunlight::count> white{};
    white.fill(1.);
    double worst=0;
    for(double temp : {1800.,3000.,4900.,5772.,7500.,12000.,20000.}){
        Sunlight light(temp);
        RGB rgb=light.transmit(white);
        const auto [X,Y,Z]=srt::cieXYZBlackbody(temp);
        RGB ref{3.2406*X-1.5372*Y-0.4986*Z,-.9689*X+1.8758*Y+.0415*Z,
                .0557*X-.2040*Y+1.0570*Z};
        for(int c=0;c<3;++c)
            worst=std::max(worst,std::abs(rgb[c]-std::max(0.,ref[c]/Y)));
        assert(light.transmit({})==RGB{});
        if(temp==5772.){
            printf("Sun %.4f %.4f %.4f\n",rgb[0],rgb[1],rgb[2]);
            assert(rgb[0]>rgb[1] && rgb[1]>rgb[2]);
        }
    }
    printf("Ten bands vs unbinned CIE integral %.3g\n",worst);
    assert(worst<1e-5);
    // Austin & Halikas measurements from Quan & Fry table 1.
    assert(std::abs(seaIndex(20,0,589.3)-1.33299)<3e-5);
    assert(std::abs(seaIndex(20,34.998,589.3)-1.33938)<3e-5);
    assert(std::abs(seaIndex(0,0,546.1)-1.33544)<3e-5);
    assert(std::abs(seaIndex(30,34.998,643.8)-1.33666)<3e-5);
    assert(seaIndex(100,255,550)==seaIndex(30,35,550));
    Water sea(18,35,0.018,0.0044),clear(18,0,0,0),dark(18,35,0.09,0.0044);
    for(int c=0;c<3;++c){
        printf("Channel %d n %.6f c %.6f Kd %.6f Rrs %.6f\n",c,sea.index[c],sea.beam[c],
               sea.diffuse[c],sea.reflectance[c]);
        assert(sea.diffuse[c]>sea.beam[c] && sea.beam[c]>clear.beam[c] && clear.beam[c]>0);
        assert(sea.reflectance[c]>dark.reflectance[c] && sea.reflectance[c]<0.11);
        assert(sea.index[c]>clear.index[c]);
    }
    assert(sea.index[0]<sea.index[1] && sea.index[1]<sea.index[2]);
    assert(sea.reflectance[0]<sea.reflectance[1] && sea.reflectance[1]<sea.reflectance[2]);
    puts("PASS solar spectrum, seawater index, dispersion, extinction and reflectance");
}
