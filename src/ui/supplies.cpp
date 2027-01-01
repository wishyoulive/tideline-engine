#include "ui/supplies.h"
#include "ui/ui.h"
#include "sim/checkpoint.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace tl {
namespace {
template<class... T>
std::string label(const char* format,T... args){
    char buf[80];
    std::snprintf(buf,sizeof(buf),format,args...);
    return buf;
}
int percent(double f){ return int(std::round(100*std::clamp(f,0.,1.))); }
}

Supplies describeSupplies(const Checkpoint& s,const CampAccess& a,double carriedKg){
    const auto& p=s.player;
    const auto& v=p.vessel;
    const auto& q=v.contents;
    const auto& w=s.work;
    Supplies b;
    b.water=percent(p.usableWaterKg()/p.waterCapacity);
    b.energy=percent(p.energyJ/p.fuelCapacity);
    b.edge=percent(w.edge);
    b.condition=p.illness.severity>.035 ? label("Unwell %d%%",percent(p.illness.severity)) :
        p.chill>.55 ? "Shivering" : p.fatigue>.46 ? "Tired" : p.wetness>.55 ? "Soaked" :
        p.usableWaterKg()<.7 ? "Thirsty" : p.energyJ<1.2e6 ? "Hungry" : w.sheltered ? "Sheltered" : "Steady";
    const auto kg=w.load()+v.mass()+carriedKg;
    b.load=s.survival ? label("%.2f / 25 kg",kg) : label("%.2f kg",kg);
    b.materials=label("Timber %.2f kg   Sand %.2f kg",w.timber,w.sand);
    b.level=v.level;
    b.heating=v.heating;
    if(v.level){
        b.fill=percent(q.mass()/v.capacityKg());
        b.ice=percent(q.iceKg/v.capacityKg());
        b.amount=label("%.0f / %.0f g",1000*q.mass(),1000*v.capacityKg());
        b.warning=q.tempC>52 || q.salinity()>15 || q.untreated>.2;
        const char* quality=q.tempC>52 ? "Hot" : q.salinity()>15 ? "Salty" :
            q.untreated>.2 ? "Untreated" : q.iceKg>.001 ? "Slush" : q.salinity()>1 ? "Brackish" : "Fresh";
        if(!q.waterKg) b.liquid=q.iceKg ? label("Frozen   %.0f C",q.tempC) :
            v.hasResidue() ? "Dry residue    5 to clear" : "Empty    2 to scoop water";
        else b.liquid=label("%.0f C    %.1f g/kg    %s",q.tempC,q.salinity(),quality);
    } else {
        b.liquid=s.survival ? "Fell trees with H for timber" : "Free crafting in sandbox";
    }
    b.nearShelter=a.shelter>=0;
    b.nearFire=a.fire>=0;
    b.stock=b.nearShelter ? label("%.2f kg wood   %.0f g rain",a.timber,1000*a.rainKg) : "No shelter in reach";
    b.fire=b.nearFire ? label("%.2f kg fuel",a.fuel) : "No fire nearby";
    return b;
}

void drawSupplies(UiCanvas& cv,const Supplies& p){
    if(!cv.img) return;
    constexpr int width=217,height=207;
    const int w=cv.img->w,h=cv.img->h;
    const int scale=std::max(1,std::min({w/470,(h-42)/(height+10),std::max(2,h/316)}));
    if(w<width || h<height){
        cv.textShadow(3,3,1,"I  Close pack",240,247,243);
        return;
    }
    const int x=std::max(0,w-(width+10)*scale);
    const int y=std::max(0,h-(height+10)*scale-30);
    struct Ink{ uint8_t r,g,b; };
    constexpr Ink paper{234,242,230},mint{130,221,197},muted{161,184,188},amber{255,193,115};
    auto box=[&](int a,int b,int u,int v,Ink color,int alpha=255){
        cv.rect(x+a*scale,y+b*scale,u*scale,v*scale,color.r,color.g,color.b,uint8_t(alpha));
    };
    auto text=[&](int a,int b,const std::string& line,Ink c,bool right=false){
        int px=x+a*scale-(right ? cv.textW(scale,line) : 0);
        cv.text(px,y+b*scale,scale,line,c.r,c.g,c.b);
    };
    auto action=[&](int a,int b,int n,const char* name,bool active=true){
        box(a,b-2,11,11,active ? mint : muted,active ? 240 : 98);
        text(a+3,b,std::to_string(n),active ? Ink{9,40,41} : paper);
        text(a+16,b,name,active ? paper : muted);
    };
    box(1,2,width,height,{3,10,14},85);
    box(0,0,width,height,{8,24,29},231);
    box(0,0,width,2,mint);
    text(10,10,"FIELD PACK",mint);
    text(207,10,"I  CLOSE",muted,true);
    box(10,23,197,1,muted,70);
    text(10,30,p.condition,p.condition.starts_with("Unwell") ? amber : paper);
    text(207,30,p.load,paper,true);
    auto gauge=[&](int a,const char* name,int value){
        text(a,44,name,muted);
        text(a+61,44,std::to_string(value)+"%",paper,true);
        box(a,54,61,2,muted,75);
        box(a,54,(61*value+50)/100,2,value<=30 ? amber : mint);
    };
    gauge(10,"Water",p.water);
    gauge(78,"Food",p.energy);
    gauge(146,"Edge",p.edge);
    text(10,63,p.materials,paper);
    box(5,76,207,42,{55,107,111},90);
    text(10,82,p.level==2 ? "CANTEEN" : p.level==1 ? "BOWL" : "NO VESSEL",mint);
    text(207,82,p.amount,paper,true);
    box(10,94,197,3,muted,80);
    box(10,94,(197*p.fill+50)/100,3,p.heating ? amber : mint);
    box(10,94,(197*p.ice+50)/100,3,paper);
    text(10,105,p.liquid,p.warning ? amber : paper);
    action(10,125,1,p.level==2 ? "Upgraded" : p.level==1 ? "Lid 0.60 kg" : "Bowl 0.35 kg",p.level<2);
    action(113,125,2,"Scoop",p.level);
    action(10,140,3,"Drink",p.level);
    action(113,140,4,p.heating ? "Stop heating" : "Heat",p.level && (p.nearFire || p.heating));
    action(10,155,5,"Empty",p.level);
    action(113,155,8,"Wring roof",p.level && p.nearShelter);
    box(10,165,197,1,muted,70);
    action(10,172,6,"Store wood",p.nearShelter);
    action(113,172,7,"Take wood",p.nearShelter);
    text(10,186,p.stock,p.nearShelter ? mint : muted);
    text(10,197,p.fire,p.nearFire ? amber : muted);
    text(207,197,p.heating ? "Heating" : "J roof   K fire",p.heating ? amber : muted,true);
}
} // namespace tl
