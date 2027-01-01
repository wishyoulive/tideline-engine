#include "sim/atmosphere.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace tl;
namespace {
namespace w = tl::phys::w3d;
using Salt = MarineAerosol;
using Model = Salt::Model;
constexpr int n = Salt::side, mid = Atmosphere::mid*(n+1);
constexpr Salt::Source off{0};
using Fallout = std::array<double,Salt::columns>;

Model marine(int column = mid) {
    w::WeatherConfig cfg;
    cfg.nx = cfg.ny = cfg.nz = n;
    cfg.dx = cfg.dy = Atmosphere::dx;
    cfg.dz = Atmosphere::dz;
    cfg.spectrumRain = true;
    cfg.surfaceType.assign(n*n,0);
    cfg.surfaceType[column] = 1;
    Model a(cfg);
    a.initializeReferenceState(.8,true);
    std::fill(a.u.begin(),a.u.end(),10.);
    return a;
}

void check(const Salt& s) {
    const auto b = s.budget();
    assert(std::abs(b.residualKg()) < 1e-10*std::max(1e-12,b.initialKg+b.emittedKg));
    assert(std::abs(b.wetKgM2-b.heldWetKgM2-b.suppliedWetKgM2) < 1e-15);
    for (int i = 0; i < Salt::cells; ++i) {
        const auto& c = s.cell(i);
        assert(c.air >= 0 && c.cloud >= 0 && c.falling >= 0);
    }
}

void sources() {
    auto a = marine();
    Salt s;
    s.initialize(a,{});
    const auto initial = s.budget().initialKg;
    // Evaluate the source spectrum directly as an independent reference
    // for the bulk mass emission constant at 10 m/s.
    double flux = 0;
    for (int i = 0; i < 4096; ++i) {
        const double dr = 9./4096, r = 1 + (i+.5)*dr;
        const double b = (.38-std::log10(r))/.65;
        const double source = 1.373*std::pow(10.,3.41)*std::pow(r,-3.)*(1+.057*std::pow(r,1.05))
                            * std::pow(10.,1.19*std::exp(-b*b));
        flux += dr*source*4*w::kPi/3*2160*std::pow(.5e-6*r,3);
    }
    assert(std::abs(initial/(flux*21600*Atmosphere::area)-1) < 1e-6);
    s.step(a,{},2,Fallout{});
    assert(std::abs(s.budget().emittedKg/(2*flux*Atmosphere::area)-1) < 1e-6);
    check(s);
    s.initialize(a,{17.5,.5,.5});
    assert(std::abs(s.budget().initialKg/initial-.125) < 1e-12);
    for (auto source : {off,Salt::Source{35,0},Salt::Source{35,1,1}}) {
        s.initialize(a,source);
        s.step(a,source,10,Fallout{});
        assert(s.budget().initialKg == 0 && s.budget().emittedKg == 0);
        assert(s.optics(a).opticalDepth == 0);
    }
    std::fill(a.u.begin(),a.u.end(),0.);
    s.initialize(a,{});
    assert(s.budget().initialKg == 0);
}

void transport() {
    auto a = marine(n-1);
    Salt s;
    s.initialize(a,{});
    s.step(a,off,10,Fallout{});
    assert(s.cell(0).air > 0 && s.cell(1).air == 0);
    assert(std::abs(s.cell(0).air/s.cell(n-1).air - 1./9) < 1e-10); // periodic 0.1 Courant
    check(s);
    std::fill(a.u.begin(),a.u.end(),0.);
    std::fill(a.kh.begin(),a.kh.end(),25.);
    s.step(a,off,10,Fallout{});
    assert(s.cell(1).air > 0 && s.cell(n).air > 0 && s.cell(3*n*n).air > 0);
    std::fill(a.u.begin(),a.u.end(),300.);
    std::fill(a.v.begin(),a.v.end(),-250.);
    std::fill(a.w.begin(),a.w.end(),60.);
    for (int i = 0; i < 30; ++i) {
        s.step(a,off,12,Fallout{});
        check(s);
    }
}

void phases() {
    auto a = marine();
    Salt start;
    start.initialize(a,{});
    std::fill(a.u.begin(),a.u.end(),0.);
    auto humid = start, dry = start;
    const auto haze = start.optics(a);
    const double moistFall = humid.step(a,off,10,Fallout{});
    std::fill(a.qv.begin(),a.qv.end(),0.);
    const auto clear = start.optics(a);
    assert(haze.saltUgM3 == clear.saltUgM3 && haze.extinction > clear.extinction &&
           haze.opticalDepth > clear.opticalDepth && clear.extinction > 0);
    assert(moistFall > dry.step(a,off,10,Fallout{}));
    check(dry);

    // No ground fallout yet. A cloud aloft and falling drops activate
    // and collect aerosol, then move it into the layer below.
    const int upper = mid+n*n;
    a.qc[upper] = .0004;
    a.cloudDrops[upper] = 5e7;
    a.qr[upper] = .002;
    auto s = start;
    s.step(a,off,10,Fallout{});
    assert(s.cell(upper).cloud > 0 && s.cell(mid).falling > 0 && s.budget().wetKg == 0);
    check(s);
    a.qc[upper] = a.qr[upper] = 0;
    const double freeBefore = s.budget().airborneKg;
    s.step(a,off,1,Fallout{});
    const auto after = s.budget();
    assert(after.cloudKg == 0 && after.fallingKg == 0 && after.airborneKg > freeBefore);
    check(s);

    for (bool snow : {false,true}) {
        auto test = start;
        a.qr[mid] = snow ? 0 : .0015;
        a.qs[mid] = snow ? .0015 : 0;
        a.surfacePrecip[mid] = 0;
        test.step(a,off,10,Fallout{});
        assert(test.cell(mid).falling > 0 && test.budget().wetKg == 0);
        a.surfacePrecip[mid] = 1e-14;
        test.step(a,off,10,Fallout{});
        assert(test.budget().wetKgM2 == Salt::maxLoading*1e-14);
        a.surfacePrecip[mid] = .01;
        test.step(a,off,10,Fallout{});
        const double wet = test.budget().wetKgM2;
        assert(wet > 1e-13 && test.deliverWet(.25) == .25*wet);
        assert(std::abs(test.deliverWet(1)-.75*wet) < 1e-20 && test.budget().heldWetKgM2 == 0);
        check(test);
    }
}

void integrated() {
    Atmosphere::Site site;
    site.base = 325;
    site.nuclei = 18e6;
    site.airC = 24;
    site.seaC = 29;
    site.humidity = 1;
    site.cover = .95;
    Atmosphere::Forcing f;
    f.seaC = 29;
    f.rate = 3600;
    Atmosphere a,b;
    a.init(site,f);
    assert(a.now.saltUgM3 > 0 && a.now.aerosolExtinction > 0);
    double dry = 0, wet = 0;
    constexpr double dt = 1./600;
    for (int i = 0; i < 160; ++i) {
        assert(a.advance(dt,f));
        dry += a.now.drySalt*dt;
        wet += a.now.wetSalt*dt;
        assert(a.now.drySalt >= 0 && a.now.wetSalt >= 0);
        assert(a.now.wetSalt <= Salt::maxLoading*(a.now.liquid+a.now.snow)+1e-15);
        if (i == 90) {
            assert(a.aerosolBudget().heldWetKgM2 > 0);
            assert(b.restore(a.snapshot()));
        }
        if (i > 90) {
            assert(b.advance(dt,f));
            assert(a.snapshot() == b.snapshot());
            assert(a.now.aerosolOpticalDepth == b.now.aerosolOpticalDepth);
        }
    }
    const auto totals = a.aerosolBudget();
    assert(std::abs(totals.residualKg()) < 1e-10 && totals.wetKg > 0 && totals.dryKg > 0);
    assert(std::abs(totals.dryKgM2-dry) < 1e-17 && dry > 0);
    assert(std::abs(totals.suppliedWetKgM2-wet) < 1e-17 && wet > 0);
    assert(std::abs(totals.heldWetKgM2+wet-totals.wetKgM2) < 1e-17);
    const auto original = a.snapshot();
    constexpr std::size_t v1 = 10896;
    assert(original.front() == 2 && original.size() == v1+2+Salt::stateSize && original.size() <= 16384);
    auto reject = [&](const std::vector<double>& data) {
        assert(!a.restore(data) && a.snapshot() == original);
    };
    auto bad = original;
    bad.back() = std::numeric_limits<double>::quiet_NaN();
    reject(bad);
    bad = original;
    bad[v1+2] *= .5; // unbalanced initial source
    reject(bad);
    bad = original;
    bad[v1+9] += .01; // impossible wet queue
    reject(bad);
    bad = original;
    bad.pop_back();
    reject(bad);
    bad.resize(v1);
    reject(bad);
    bad.front() = 1;
    Atmosphere legacy;
    assert(legacy.restore(bad) && legacy.aerosolBudget().initialKg == 0 && legacy.now.saltUgM3 == 0);
    assert(legacy.model().snapshot() == a.model().snapshot());
    assert(legacy.advance(dt,f) && a.advance(dt,f));
    assert(legacy.model().snapshot() == a.model().snapshot() && legacy.aerosolBudget().emittedKg > 0);
    std::printf("960 s, salt dry %.8g kg wet %.8g kg residual %.3g kg, saved %zu values\n",
                totals.dryKg,totals.wetKg,totals.residualKg(),original.size());
}
} // namespace

int main() {
    sources();
    transport();
    phases();
    integrated();
    std::puts("PASS marine sources, conservative transport, wet/dry transfer, dose limits, restart and migration");
}
