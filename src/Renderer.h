#pragma once

#include "raylib.h"
#include "Vec2.h"

class Simulation;

// Per-frame numbers shown in the on-screen overlay.
struct FrameStats {
    int particleCount = 0;
    int maxParticles = 0;
    int fps = 0;
    double stepMs = 0.0;  // smoothed wall-clock time of one sim.step()
    bool paused = false;
    bool gravityDown = true;
    float viscosity = 0.0f;
    float stiffness = 0.0f;
    int substeps = 0;
};

// Owns everything screen-related: the world -> screen transform and drawing.
// The simulation knows nothing about pixels.
class Renderer {
public:
    Renderer(int screenWidth, int screenHeight, float worldWidth, float worldHeight);

    // Phase 1 view: each particle as a small circle, coloured by speed.
    void drawDebug(const Simulation& sim) const;
    void drawOverlay(const FrameStats& stats) const;

    // Outline of the push radius around the cursor while right-dragging.
    void drawPushIndicator(Vec2 worldPos, float radius) const;

    Vector2 worldToScreen(Vec2 world) const;
    Vec2 screenToWorld(Vector2 screen) const;
    float worldToScreenLength(float metres) const { return metres * scale_; }

private:
    float scale_;    // pixels per metre
    Vector2 origin_; // screen position of world (0, 0), i.e. bottom-left
    float worldWidth_;
    float worldHeight_;
};
