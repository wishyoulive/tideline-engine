#include "app/camera.h"
#include "core/params.h"

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <algorithm>
#include <cmath>

namespace tl {

void CameraCtl::resetFromParams(Params& P){
    walkMode = P.getf("camera.walkMode", 0.0f) > 0.5f;
    walkSpeed = std::max(0.05f, P.getf("camera.walkSpeed", 3.2f));
    runSpeed  = std::max(0.05f, P.getf("camera.runSpeed", 7.0f));
    flySpeed  = std::max(0.05f, P.getf("camera.flySpeed", 9.0f));
    lookSens  = std::max(0.001f, P.getf("camera.lookSens", 0.10f));
    eyeHeight = std::max(0.1f, P.getf("camera.eyeHeight", 1.70f));
    vel = V3{0,0,0};
}

void CameraCtl::update(const InputState& in, float dt, const World& world, CameraState& cam, Params& P, float walkingFactor){
    if(dt < 0.0f) dt = 0.0f;
    if(dt > 0.25f) dt = 0.25f;

    // ---- live params (console-editable every frame)
    const float pWalk = P.getf("camera.walkSpeed", walkSpeed);
    const float pRun  = P.getf("camera.runSpeed", runSpeed);
    const float pFly  = P.getf("camera.flySpeed", flySpeed);
    const float pSens = P.getf("camera.lookSens", lookSens);
    const float pEye  = P.getf("camera.eyeHeight", eyeHeight);
    const bool  pWalkMode = P.getf("camera.walkMode", walkMode ? 1.0f : 0.0f) > 0.5f;
    walkSpeed = std::max(0.05f, pWalk);
    runSpeed  = std::max(0.05f, pRun);
    flySpeed  = std::max(0.05f, pFly);
    lookSens  = std::max(0.001f, pSens);
    eyeHeight = std::max(0.1f, pEye);
    if(pWalkMode != walkMode){
        walkMode = pWalkMode;
        vel = V3{0,0,0};
    }
    if(in.keyPressed['F']){
        walkMode = !walkMode;
        P.set("camera.walkMode", walkMode ? 1.0 : 0.0, false);
        vel = V3{0,0,0};
    }

    // ---- mouse look
    cam.yawDeg   += (float)in.mouseDX * lookSens;
    cam.pitchDeg -= (float)in.mouseDY * lookSens;
    cam.pitchDeg = clampf(cam.pitchDeg, -89.0f, 89.0f);
    while(cam.yawDeg > 180.0f) cam.yawDeg -= 360.0f;
    while(cam.yawDeg < -180.0f) cam.yawDeg += 360.0f;

    // ---- FOV (wheel, +/- keys, console render.fov)
    float fov = P.getf("render.fov", cam.fovDeg);
    if(fov <= 0.0f) fov = cam.fovDeg;
    if(in.wheel != 0.0f) fov = clampf(fov - in.wheel * 2.0f, 20.0f, 110.0f);
    if(in.keyDown[VK_OEM_PLUS] || in.keyDown[VK_ADD])     fov = clampf(fov + 30.0f * dt, 20.0f, 110.0f);
    if(in.keyDown[VK_OEM_MINUS] || in.keyDown[VK_SUBTRACT]) fov = clampf(fov - 30.0f * dt, 20.0f, 110.0f);
    fov = clampf(fov, 20.0f, 110.0f);
    if(std::fabs(fov - P.getf("render.fov", fov)) > 1e-4f) P.set("render.fov", fov, true);
    cam.fovDeg = fov;

    // ---- movement
    const float mx = (in.keyDown['D'] ? 1.0f : 0.0f) - (in.keyDown['A'] ? 1.0f : 0.0f);
    const float mz = (in.keyDown['W'] ? 1.0f : 0.0f) - (in.keyDown['S'] ? 1.0f : 0.0f);
    const float my = (in.keyDown[VK_SPACE] ? 1.0f : 0.0f) - ((in.keyDown[VK_CONTROL] || in.keyDown['C']) ? 1.0f : 0.0f);
    const bool run = in.keyDown[VK_SHIFT];
    const float yaw = radians(cam.yawDeg);
    const V3 fwdH { std::sin(yaw), 0.0f, -std::cos(yaw) };
    const V3 rightH{ std::cos(yaw), 0.0f,  std::sin(yaw) };

    if(!walkMode){
        V3 fwd, right, up;
        World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
        (void)up;
        V3 wish = fwd * mz + right * mx + V3{0.0f, 1.0f, 0.0f} * my;
        if(length(wish) > 1e-4f) wish = normalize(wish);
        const float spd = flySpeed * (run ? flyBoost : 1.0f);
        const V3 target = wish * spd;
        const float k = 1.0f - std::exp(-10.0f * dt);
        vel = vel + (target - vel) * k;
        cam.pos = cam.pos + vel * dt;
    } else {
        V3 wish = fwdH * mz + rightH * mx;
        if(length(wish) > 1e-4f) wish = normalize(wish);
        const float spd = (run ? runSpeed : walkSpeed) * walkingFactor;
        const V3 target = wish * spd;
        const float k = 1.0f - std::exp(-14.0f * dt);
        V3 vh{ vel.x, 0.0f, vel.z };
        vh = vh + (target - vh) * k;
        vel = V3{ vh.x, 0.0f, vh.z };
        cam.pos.x += vel.x * dt;
        cam.pos.z += vel.z * dt;
        const float ground = world.heightAt(cam.pos.x, cam.pos.z);
        const float sea = P.getf("ocean.tide", 0.0f);
        const float targetY = std::max(ground, sea) + eyeHeight;
        const float kg = 1.0f - std::exp(-groundRate * dt);
        cam.pos.y = cam.pos.y + (targetY - cam.pos.y) * kg;
    }

    if(in.keyPressed['R']) vel = V3{0,0,0};

    // ---- domain clamp (keeps terrain/shadow focus valid; fly mode may dive under the sea surface)
    cam.pos.x = clampf(cam.pos.x, -280.0f, 280.0f);
    cam.pos.z = clampf(cam.pos.z, -130.0f, 290.0f);
    const float minY = world.heightAt(cam.pos.x, cam.pos.z) + 0.15f;
    cam.pos.y = clampf(cam.pos.y, minY, 320.0f);
}

} // namespace tl
