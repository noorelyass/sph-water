#pragma once

#include <vector>

#include "Kernels.h"
#include "Vec2.h"

// One fluid particle. Array-of-structs layout: simple to read and reason
// about. (A struct-of-arrays layout would be friendlier to SIMD; worth
// revisiting once profiling says the physics is memory-bound.)
struct Particle {
    Vec2 pos;              // metres, world space (y points up)
    Vec2 vel;              // metres / second
    Vec2 accel;            // m/s^2, recomputed every substep
    float density = 0.0f;  // kg/m^2 (2D: mass per AREA)
    float pressure = 0.0f; // from the equation of state
};

// All tunable physics constants live here so they can be adjusted live and
// reasoned about in one place. Units are SI (metres, seconds); the renderer
// owns the metres -> pixels conversion.
struct SimParams {
    // Container size. 2.56 x 1.44 m maps exactly onto a 1280x720 window at
    // 500 px/m.
    float worldWidth = 2.56f;
    float worldHeight = 1.44f;

    Vec2 gravity{0.0f, -9.81f};  // m/s^2, Earth gravity

    // Distance between particles in the initial block. Each particle
    // "represents" a spacing x spacing square of water. 4 cm is coarse;
    // it keeps the particle count low enough for the O(N^2) neighbour
    // search. Milestone 4's spatial grid lets us shrink this.
    float particleSpacing = 0.04f;

    // Kernel (smoothing) radius h: how far a particle "sees". 2x spacing
    // gives ~12 neighbours in 2D (pi * 2^2), enough for a smooth density
    // estimate without making every particle talk to half the fluid.
    float smoothingRadius = 0.08f;

    // Rest density rho0 (kg/m^2 in 2D). 1000 echoes water's 1000 kg/m^3; the
    // exact value only sets the units of pressure. Particle mass is derived
    // from it (mass = rho0 * spacing^2), so the initial block starts at rest
    // density instead of exploding or collapsing on frame one.
    float restDensity = 1000.0f;

    // Stiffness k in the equation of state p = k (rho - rho0).
    // For this linear EOS, dp/drho = k, so the simulated speed of sound is
    // c = sqrt(k). Two constraints pull in opposite directions:
    //  * Compressibility: relative compression ~ (v / c)^2, and hydrostatic
    //    compression at depth H is g*H / c^2. Bigger k = less squishy water.
    //  * Stability (CFL): a pressure wave must not cross more than a fraction
    //    of h per substep: dt <= ~0.4 h / c. Bigger k = smaller dt needed.
    // k = 200 -> c ~= 14 m/s. Pool depth ~0.4 m compresses ~2%, and the CFL
    // limit 0.4 * 0.08 / 14 ~= 2.3 ms is above our 1/480 s ~= 2.1 ms substep.
    float stiffness = 200.0f;

    // Dynamic viscosity mu in the Müller viscosity force. Without it, SPH
    // has no way to lose energy: the dam break's potential energy turns into
    // particle jitter and the fluid "boils" forever (measured: kinetic energy
    // stayed flat for 12 s with ~200 particles over 3 m/s).
    // This is far more viscous than real water. In interactive SPH,
    // viscosity doubles as numerical damping for discretisation noise.
    // Measured kinetic energy 12 s after the dam break: mu=1 -> 810,
    // mu=2 -> 607, mu=5 -> 2.6 (at rest). 5 is the lowest value tried that
    // fully settles while still splashing visibly.
    float viscosity = 5.0f;

    // Radius used only for wall collisions: half the spacing, so a particle
    // resting on the floor sits where a packed layer would.
    float particleRadius = 0.02f;

    // Fraction of normal velocity kept after hitting a wall. 1 = perfectly
    // elastic, 0 = dead stop. 0.5 loses energy fast enough to settle without
    // looking like the walls are glue.
    float wallRestitution = 0.5f;

    // Safety clamp. Free fall across the full box height reaches
    // sqrt(2 * 9.81 * 1.44) ~= 5.3 m/s, so 8 m/s never limits normal motion;
    // it only catches pressure blow-ups.
    float maxSpeed = 8.0f;

    // MINIMUM substeps per fixed step. The actual count is
    // max(substeps, CFL-required count), recomputed every step from the
    // current stiffness, so raising k live stays stable (see step()).
    // At the default k = 200 the CFL count is also 4, giving a 1/480 s substep.
    int substeps = 4;

    // CFL safety factor lambda in dt <= lambda * h / c. 0.4 is a common
    // conservative choice for weakly compressible SPH.
    float cflFactor = 0.4f;

    // Hard cap on particle count. With the brute-force O(N^2) neighbour
    // search, ~1000 particles is where the physics stops keeping up with
    // real time on a laptop; milestone 4's grid lifts this.
    int maxParticles = 1000;

    // ---- Mouse interaction ----
    // Pour: particles are emitted every pourInterval seconds, in a short
    // row of pourWidth particles, moving at pourSpeed in the gravity
    // direction. 3 particles / 25 ms = 120 particles/s: a visible stream
    // that fills the remaining budget in a few seconds.
    float pourInterval = 0.025f;
    int pourWidth = 3;
    float pourSpeed = 1.5f;

    // Push: particles within pushRadius of the cursor are pulled toward the
    // mouse's velocity at pushDragRate (1/s, i.e. they reach ~63% of the
    // mouse velocity in 1/25 s) and pushed outward by up to pushRepulsion
    // (m/s^2). Repulsion > g, so holding the mouse still digs a hole.
    // Both fall off linearly to zero at the edge of the radius.
    float pushRadius = 0.25f;
    float pushDragRate = 25.0f;
    float pushRepulsion = 40.0f;

    float particleMass() const { return restDensity * particleSpacing * particleSpacing; }
};

// What the user is doing this frame, in world units. The app writes it; the
// simulation reads it inside step(), so emission/forces happen on the fixed
// timestep (deterministic, independent of frame rate).
struct UserInput {
    bool pouring = false;
    Vec2 pourPos;

    bool pushing = false;
    Vec2 pushPos;
    Vec2 pushVel;  // mouse velocity, m/s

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

    void setInput(const UserInput& input) { input_ = input; }

    // Live tuning. Values are clamped to ranges that stay stable.
    void setViscosity(float mu);
    void setStiffness(float k);

    // Substeps used by the most recent step() (for the overlay).
    int lastSubsteps() const { return lastSubsteps_; }

    const std::vector<Particle>& particles() const { return particles_; }
    const std::vector<Vec2>& boundaryParticles() const { return boundary_; }
    const SimParams& params() const { return params_; }

private:
    // The SPH pipeline, run once per substep, in this order:
    void computeDensityPressure();  // 1. density from neighbours -> pressure
    void computeAccelerations();    // 2. pressure + viscosity + gravity -> accel
    void integrate(float dt);       // 3. semi-implicit Euler
    void resolveWallCollisions();   // 4. safety net: keep particles in the box

    void spawnBlock(Vec2 bottomLeft, int cols, int rows, float spacing);
    void buildBoundary();
    void emitPour(float dt);
    int substepsFor(float dt) const;

    SimParams params_;
    Vec2 initialGravity_;
    SphKernels kernels_;
    std::vector<Particle> particles_;

    // Static "frozen" particles lining the outside of the container
    // (Akinci et al. 2012, "Versatile Rigid-Fluid Coupling for Incompressible
    // SPH"). They take part in density and pressure but never move.
    std::vector<Vec2> boundary_;

    UserInput input_;
    float pourTimer_ = 0.0f;
    int lastSubsteps_ = 0;
};
