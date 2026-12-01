#include <algorithm>
#include <chrono>

#include "raylib.h"
#include "Renderer.h"
#include "Simulation.h"

namespace {

constexpr int kScreenWidth = 1280;
constexpr int kScreenHeight = 720;

// Physics always advances in fixed 1/120 s steps, regardless of how fast
// frames render. A fixed dt makes the simulation deterministic and its
// stability independent of the frame rate (a variable dt would let one slow
// frame inject a huge step and blow the fluid up).
constexpr float kFixedDt = 1.0f / 120.0f;

// If a frame takes very long (window drag, breakpoint), don't try to catch
// up on all of it. Otherwise we'd run many steps, making the next frame slow
// too: the "spiral of death". Dropping the time is the lesser evil.
constexpr float kMaxFrameTime = 0.25f;

}  // namespace

int main() {
    SetConfigFlags(FLAG_MSAA_4X_HINT | FLAG_VSYNC_HINT);
    InitWindow(kScreenWidth, kScreenHeight, "SPH Water");

    Simulation sim;
    Renderer renderer(kScreenWidth, kScreenHeight, sim.params().worldWidth,
                      sim.params().worldHeight);

    float accumulator = 0.0f;
    bool paused = false;
    double smoothedStepMs = 0.0;

    while (!WindowShouldClose()) {
        // ---- Input -------------------------------------------------------
        if (IsKeyPressed(KEY_R)) sim.reset();
        if (IsKeyPressed(KEY_G)) sim.flipGravity();
        if (IsKeyPressed(KEY_SPACE)) paused = !paused;

        // ---- Fixed-timestep simulation ----------------------------------
        // The accumulator banks real elapsed time; we spend it in exact
        // kFixedDt chunks. The leftover (< kFixedDt) carries to next frame.
        if (!paused) {
            accumulator += std::min(GetFrameTime(), kMaxFrameTime);
            while (accumulator >= kFixedDt) {
                const auto t0 = std::chrono::steady_clock::now();
                sim.step(kFixedDt);
                const auto t1 = std::chrono::steady_clock::now();

                const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                // Exponential moving average so the number is readable.
                smoothedStepMs = smoothedStepMs * 0.95 + ms * 0.05;

                accumulator -= kFixedDt;
            }
        }

        // ---- Render ------------------------------------------------------
        FrameStats stats;
        stats.particleCount = static_cast<int>(sim.particles().size());
        stats.fps = GetFPS();
        stats.stepMs = smoothedStepMs;
        stats.paused = paused;
        stats.gravityDown = sim.params().gravity.y < 0.0f;

        BeginDrawing();
        ClearBackground({18, 20, 28, 255});
        renderer.drawDebug(sim);
        renderer.drawOverlay(stats);
        EndDrawing();
    }

    CloseWindow();
    return 0;
}
