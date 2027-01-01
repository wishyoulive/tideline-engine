#pragma once
#include <string>

namespace tl {
struct Checkpoint;
struct CampAccess;
struct UiCanvas;

// Store only displayed values. A sub-gram change should not require
// uploading a new full-resolution UI texture.
struct Supplies {
    int water=0, energy=0, edge=0, level=0, fill=0, ice=0;
    bool nearShelter=false, nearFire=false, heating=false, warning=false;
    std::string condition,load,materials,amount,liquid,stock,fire;
    bool operator==(const Supplies&) const = default;
};
Supplies describeSupplies(const Checkpoint&,const CampAccess&,double carriedKg);
void drawSupplies(UiCanvas&,const Supplies&);
} // namespace tl
