#include "Renderer.h"

#include <algorithm>

#include "Simulation.h"

Renderer::Renderer(int screenWidth, int screenHeight, float worldWidth, float worldHeight)
    : worldWidth_(worldWidth), worldHeight_(worldHeight) {
    // Uniform scale that fits the whole world in the window, then centre it.
    scale_ = std::min(screenWidth / worldWidth, screenHeight / worldHeight);
    const float usedW = worldWidth * scale_;
    const float usedH = worldHeight * scale_;
    origin_ = {(screenWidth - usedW) * 0.5f, screenHeight - (screenHeight - usedH) * 0.5f};
}

Vector2 Renderer::worldToScreen(Vec2 world) const {
    // World y points up; screen y points down, so flip.
    return {origin_.x + world.x * scale_, origin_.y - world.y * scale_};
}

Vec2 Renderer::screenToWorld(Vector2 screen) const {
    return {(screen.x - origin_.x) / scale_, (origin_.y - screen.y) / scale_};
}

void Renderer::drawPushIndicator(Vec2 worldPos, float radius) const {
    DrawCircleLinesV(worldToScreen(worldPos), worldToScreenLength(radius), Fade(RAYWHITE, 0.5f));
}

void Renderer::drawDebug(const Simulation& sim) const {
    // Container outline.
    const Vector2 topLeft = worldToScreen({0.0f, worldHeight_});
    DrawRectangleLinesEx({topLeft.x, topLeft.y, worldWidth_ * scale_, worldHeight_ * scale_},
                         2.0f, DARKGRAY);

    const float radiusPx = worldToScreenLength(sim.params().particleRadius);
    // Speed that maps to the "hottest" colour. ~3 m/s is a fast splash at
    // this scale; anything faster saturates.
    constexpr float kColourMaxSpeed = 3.0f;

    for (const Particle& p : sim.particles()) {
        const float t = std::min(length(p.vel) / kColourMaxSpeed, 1.0f);
        // Hue 220 (blue) when slow -> 0 (red) when fast.
        const Color c = ColorFromHSV(220.0f * (1.0f - t), 0.85f, 1.0f);
        DrawCircleV(worldToScreen(p.pos), radiusPx, c);
    }
}

void Renderer::drawOverlay(const FrameStats& stats) const {
    constexpr int x = 10;
    constexpr int fontSize = 18;
    constexpr int lineH = 22;
    constexpr int lines = 7;
    int y = 10;

    DrawRectangle(5, 5, 290, lines * lineH + 10, Fade(BLACK, 0.6f));
    DrawText(TextFormat("Particles: %d / %d", stats.particleCount, stats.maxParticles), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("FPS: %d", stats.fps), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("Sim step: %.3f ms", stats.stepMs), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("Substeps: %d", stats.substeps), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("Viscosity [ ]: %.2f", stats.viscosity), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("Stiffness - =: %.0f", stats.stiffness), x, y, fontSize, RAYWHITE); y += lineH;
    DrawText(TextFormat("Gravity: %s%s", stats.gravityDown ? "down" : "up",
                        stats.paused ? "   [PAUSED]" : ""),
             x, y, fontSize, RAYWHITE);

    DrawText("LMB pour   RMB drag push   R reset   G gravity   Space pause",
             x, GetScreenHeight() - 26, fontSize, GRAY);
}
