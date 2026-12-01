#pragma once

#include <vector>

#include "Vec2.h"

// One fluid particle. Array-of-structs layout: simple to read and reason
// about. (A struct-of-arrays layout would be friendlier to SIMD; worth
// revisiting once profiling says the physics is memory-bound.)
struct Particle {
    Vec2 pos;  // metres, world space (y points up)
    Vec2 vel;  // metres / second
};

// All tunable physics constants live here so they can be adjusted live and
// reasoned about in one place. Units are SI (metres, seconds); the renderer
// owns the metres -> pixels conversion.
struct SimParams {
    // Container size. 2.56 x 1.44 m maps exactly onto a 1280x720 window at
    // 500 px/m, so one particle spacing (2 cm) is a readable 10 px.
    float worldWidth = 2.56f;
    float worldHeight = 1.44f;

    Vec2 gravity{0.0f, -9.81f};  // m/s^2, Earth gravity

    // Radius used only for wall collisions (half the spawn spacing, so
    // particles touching the wall look like they touch it).
    float particleRadius = 0.01f;

    // Fraction of normal velocity kept after hitting a wall. 1 = perfectly
    // elastic, 0 = dead stop. 0.5 loses energy fast enough to settle without
    // looking like the walls are glue.
    float wallRestitution = 0.5f;

    // Safety clamp. Free fall across the full box height reaches
    // sqrt(2 * 9.81 * 1.44) ~= 5.3 m/s, so 8 m/s never limits normal motion;
    // it only catches blow-ups (which become possible once pressure forces
    // arrive in milestone 2).
    float maxSpeed = 8.0f;

    // Each fixed step is split into this many integration substeps. Smaller
    // dt = more stable; SPH with a stiff equation of state will need it.
    int substeps = 2;
};

class Simulation {
public:
    explicit Simulation(SimParams params = {});

    // Restore the initial particle layout.
    void reset();

    // Advance the simulation by dt seconds (internally split into substeps).
    void step(float dt);

    // Flip gravity between down and up.
    void flipGravity();

    const std::vector<Particle>& particles() const { return particles_; }
    const SimParams& params() const { return params_; }

private:
    void integrate(float dt);
    void resolveWallCollisions();
    void spawnBlock(Vec2 bottomLeft, int cols, int rows, float spacing);

    SimParams params_;
    std::vector<Particle> particles_;
};
