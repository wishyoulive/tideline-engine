#pragma once
// Resource transfers for harvested plant storage tissues. These are
// gameplay coefficients. The organ already owns the dry and wet masses.
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

// A single step's open-system budget. Incoming energy comes only from
// absorbed dry matter. Salt is a solute and never becomes usable water.
struct NutritionFlux {
    double starchKg=0, lipidKg=0, proteinKg=0, residueKg=0;
    double solventKg=0, sweatKg=0, saltOutKg=0, clearanceWaterKg=0, spillWaterKg=0;
    double demandJ=0, spentJ=0, spillJ=0;

    static constexpr double starchJkg=16.7e6, lipidJkg=37.6e6, proteinJkg=16.7e6;
    double absorbedJ() const {
        return starchKg*starchJkg+lipidKg*lipidJkg+proteinKg*proteinJkg;
    }
    double dryOutKg() const { return starchKg+lipidKg+proteinKg+residueKg; }
    double waterOutKg() const { return sweatKg+clearanceWaterKg+spillWaterKg; }
    NutritionFlux& operator+=(const NutritionFlux& q){
        starchKg+=q.starchKg; lipidKg+=q.lipidKg;
        proteinKg+=q.proteinKg; residueKg+=q.residueKg;
        solventKg+=q.solventKg; sweatKg+=q.sweatKg;
        saltOutKg+=q.saltOutKg; clearanceWaterKg+=q.clearanceWaterKg;
        spillWaterKg+=q.spillWaterKg;
        demandJ+=q.demandJ; spentJ+=q.spentJ; spillJ+=q.spillJ;
        return *this;
    }
};

struct Digestion {
    // The first three stores are subsets of stomachFoodKg. Unlabelled dry
    // mass is starch so old saves have exactly their original fuel value.
    double lipidKg=0, proteinKg=0, residueKg=0;
    double saltLoadKg=0; // absorbed salt awaiting clearance
    static constexpr double clearanceRatio=39; // kg solvent per kg solute

    struct Profile {
        double lipid,protein,fibre;
    };
    static Profile profile(fol::LeafShape shape){
        using Shape=fol::LeafShape;
        switch(shape){
            case Shape::CoconutCluster: return {0.43,0.08,0.17};
            case Shape::PineCone:       return {0.29,0.22,0.19};
            case Shape::SedgeSpike:
            case Shape::SeedHead:       return {0.04,0.13,0.11};
            // Flower clusters have no storage cells. Keep any unclassified
            // dry reserve already present on a legacy item as starch.
            default: return {};
        }
    }

    double labelledKg() const { return lipidKg+proteinKg+residueKg; }
    double starchKg(double dry) const { return std::max(0.,dry-labelledKg()); }
    double pendingJ(double dry) const {
        return starchKg(dry)*NutritionFlux::starchJkg+
               lipidKg*NutritionFlux::lipidJkg+proteinKg*NutritionFlux::proteinJkg;
    }

    void ingest(fol::LeafShape shape,double dry,double spoilage){
        auto food=profile(shape);
        // The depleted fraction no longer supplies fuel. It has the same
        // mass and takes up space until it leaves with the pulp fibre.
        double available=dry*(1-spoilage*spoilage);
        lipidKg+=food.lipid*available;
        proteinKg+=food.protein*available;
        residueKg+=(dry-available)+food.fibre*available;
    }

    // Exact first-order emptying of each compartment during dt. The salt
    // path has two stages and a water-limited final transfer.
    NutritionFlux release(double dt,double& dry,double& wet,double& salt){
        NutritionFlux out;
        auto fraction=[dt](double tau){return -std::expm1(-dt/tau);};
        auto remove=[&](double& mass,double tau){
            const double amount=mass*fraction(tau);
            mass-=amount;
            return amount;
        };
        double starch=starchKg(dry);
        out.starchKg=remove(starch,540);
        out.proteinKg=remove(proteinKg,720);
        out.lipidKg=remove(lipidKg,1200);
        out.residueKg=remove(residueKg,2100);
        dry=starch+labelledKg();

        constexpr double liquidTime=75,clearanceTime=180;
        const double liquid=fraction(liquidTime), clearance=fraction(clearanceTime);
        const double absorbed=salt*liquid;
        // For stomach salt S and absorbed salt A, dS/dt=-S/L and
        // dA/dt=S/L-A/C. Only the amount actually flushed leaves A.
        const double retained=salt*(liquid-clearance)*clearanceTime/(clearanceTime-liquidTime);
        out.saltOutKg=saltLoadKg*clearance+std::clamp(absorbed-retained,0.,absorbed);
        saltLoadKg+=absorbed;
        out.solventKg=(wet-salt)*liquid;
        wet*=1-liquid;
        salt*=1-liquid;
        return out;
    }

    void clearSalt(double& water,NutritionFlux& out){
        out.saltOutKg=std::min({out.saltOutKg,saltLoadKg,water/clearanceRatio});
        out.clearanceWaterKg=std::min(water,out.saltOutKg*clearanceRatio);
        water-=out.clearanceWaterKg;
        saltLoadKg-=out.saltOutKg;
    }
};
} // namespace tl::phys
