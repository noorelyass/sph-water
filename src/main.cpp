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

// Second guard against the same spiral: never run more than this many
// physics steps per rendered frame. If the physics is slower than real time
// (too many particles, very high stiffness) the sim runs in slow motion
// instead of freezing the app.
constexpr int kMaxStepsPerFrame = 4;

// Live tuning: each key press scales the value by this factor, so the
// controls feel the same across the whole (logarithmic) range.
constexpr float kTuneFactor = 1.25f;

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
        const float frameTime = std::min(GetFrameTime(), kMaxFrameTime);

        // ---- Input -------------------------------------------------------
        if (IsKeyPressed(KEY_R)) sim.reset();
        if (IsKeyPressed(KEY_G)) sim.flipGravity();
        if (IsKeyPressed(KEY_SPACE)) paused = !paused;

        const SimParams& p = sim.params();
        if (IsKeyPressed(KEY_RIGHT_BRACKET)) sim.setViscosity(p.viscosity * kTuneFactor);
        if (IsKeyPressed(KEY_LEFT_BRACKET)) sim.setViscosity(p.viscosity / kTuneFactor);
        if (IsKeyPressed(KEY_EQUAL)) sim.setStiffness(p.stiffness * kTuneFactor);
        if (IsKeyPressed(KEY_MINUS)) sim.setStiffness(p.stiffness / kTuneFactor);

        // Mouse: convert to world units here so the simulation never sees
        // pixels. Mouse velocity comes from this frame's cursor movement.
        const Vec2 mouseWorld = renderer.screenToWorld(GetMousePosition());
        const Vector2 deltaPx = GetMouseDelta();
        const float pxToM = 1.0f / renderer.worldToScreenLength(1.0f);
        const Vec2 mouseVel = frameTime > 0.0f
            ? Vec2{deltaPx.x * pxToM, -deltaPx.y * pxToM} / frameTime  // screen y is down
            : Vec2{0.0f, 0.0f};

        UserInput input;
        input.pouring = IsMouseButtonDown(MOUSE_BUTTON_LEFT);
        input.pourPos = mouseWorld;
        input.pushing = IsMouseButtonDown(MOUSE_BUTTON_RIGHT);
        input.pushPos = mouseWorld;
        input.pushVel = mouseVel;
        sim.setInput(input);

        // ---- Fixed-timestep simulation ----------------------------------
        // The accumulator banks real elapsed time; we spend it in exact
        // kFixedDt chunks. The leftover (< kFixedDt) carries to next frame.
        if (!paused) {
            accumulator += frameTime;
            int steps = 0;
            while (accumulator >= kFixedDt && steps < kMaxStepsPerFrame) {
                const auto t0 = std::chrono::steady_clock::now();
                sim.step(kFixedDt);
                const auto t1 = std::chrono::steady_clock::now();

                const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                // Exponential moving average so the number is readable.
                smoothedStepMs = smoothedStepMs * 0.95 + ms * 0.05;

                accumulator -= kFixedDt;
                ++steps;
            }
            // Hit the step cap: drop the backlog rather than carry it forward.
            if (steps == kMaxStepsPerFrame) accumulator = 0.0f;
        }

        // ---- Render ------------------------------------------------------
        FrameStats stats;
        stats.particleCount = static_cast<int>(sim.particles().size());
        stats.maxParticles = sim.params().maxParticles;
        stats.fps = GetFPS();
        stats.stepMs = smoothedStepMs;
        stats.paused = paused;
        stats.gravityDown = sim.params().gravity.y < 0.0f;
        stats.viscosity = sim.params().viscosity;
        stats.stiffness = sim.params().stiffness;
        stats.substeps = sim.lastSubsteps();

        BeginDrawing();
        ClearBackground({18, 20, 28, 255});
        renderer.drawDebug(sim);
        if (input.pushing) renderer.drawPushIndicator(mouseWorld, sim.params().pushRadius);
        renderer.drawOverlay(stats);
        EndDrawing();
    }

    CloseWindow();
    return 0;
}
