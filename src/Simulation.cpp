#include "Simulation.h"

#include <algorithm>
#include <cmath>
#include <random>

Simulation::Simulation(SimParams params)
    : params_(params), initialGravity_(params.gravity), kernels_(params.smoothingRadius) {
    buildBoundary();
    reset();
}

void Simulation::reset() {
    particles_.clear();
    params_.gravity = initialGravity_;  // undo any G-key flips

    // A "dam break": a tall column of water held against the left wall,
    // released at t = 0. The classic SPH test case.
    constexpr int kCols = 20;
    constexpr int kRows = 30;
    const float s = params_.particleSpacing;
    // Start half a spacing from the walls: the boundary lattice sits at
    // -s/2, so the fluid lattice continues it seamlessly and every particle
    // starts at (almost exactly) rest density.
    spawnBlock({0.5f * s, 0.5f * s}, kCols, kRows, s);
}

// Line the OUTSIDE of the container with frozen particles on the same
// lattice as the fluid (spacing s, offset s/2 from each wall).
//
// Why: a fluid particle next to a hard wall has no neighbours on the wall
// side, so its density reads too low ("particle deficiency"). The fluid then
// crushes itself against the floor to make up the missing density, and that
// compressed layer chatters against the wall clamp, pumping energy into the
// fluid. (Measured before this fix: the bottom 4 cm held 2.3x the particles
// of the band above it and the fluid never came to rest.) Boundary particles
// fill in the missing half of the neighbourhood.
//
// Thickness: the kernel reaches h = 2s, so a fluid particle at s/2 from the
// wall can see boundary particles up to 2.5s away; layers at s/2 and 3s/2
// cover that (the next layer, at 5s/2, would be past h).
void Simulation::buildBoundary() {
    boundary_.clear();
    const float s = params_.particleSpacing;
    const float h = params_.smoothingRadius;
    const int layers = static_cast<int>(std::ceil(h / s));
    const int nx = static_cast<int>(std::lround(params_.worldWidth / s));
    const int ny = static_cast<int>(std::lround(params_.worldHeight / s));

    for (int j = -layers; j < ny + layers; ++j) {
        for (int i = -layers; i < nx + layers; ++i) {
            const bool inside = i >= 0 && i < nx && j >= 0 && j < ny;
            if (!inside) boundary_.push_back({(i + 0.5f) * s, (j + 0.5f) * s});
        }
    }
}

void Simulation::spawnBlock(Vec2 bottomLeft, int cols, int rows, float spacing) {
    // Fixed seed: reset is reproducible, which makes debugging and
    // benchmarking repeatable. The small jitter breaks perfect symmetry;
    // a perfectly regular lattice can stack in unnatural columns.
    std::mt19937 rng(42);
    std::uniform_real_distribution<float> jitter(-0.1f * spacing, 0.1f * spacing);

    particles_.reserve(particles_.size() + static_cast<size_t>(cols * rows));
    for (int row = 0; row < rows; ++row) {
        for (int col = 0; col < cols; ++col) {
            Particle p;
            p.pos = bottomLeft + Vec2{col * spacing + jitter(rng),
                                      row * spacing + jitter(rng)};
            particles_.push_back(p);
        }
    }
}

// How many substeps does a step of length dt need to stay stable?
// CFL condition for weakly compressible SPH: subDt <= lambda * h / c, with
// speed of sound c = sqrt(k) for our linear equation of state. So stiffer
// water automatically gets more (smaller) substeps instead of exploding.
int Simulation::substepsFor(float dt) const {
    const float c = std::sqrt(params_.stiffness);
    const float maxSubDt = params_.cflFactor * params_.smoothingRadius / c;
    const int cflSubsteps = static_cast<int>(std::ceil(dt / maxSubDt));
    return std::max({1, params_.substeps, cflSubsteps});
}

void Simulation::step(float dt) {
    const int substeps = substepsFor(dt);
    lastSubsteps_ = substeps;
    const float subDt = dt / static_cast<float>(substeps);
    for (int i = 0; i < substeps; ++i) {
        emitPour(subDt);
        computeDensityPressure();
        computeAccelerations();
        integrate(subDt);
        resolveWallCollisions();
    }
}

void Simulation::flipGravity() {
    params_.gravity = -params_.gravity;
}

void Simulation::setViscosity(float mu) {
    // Below ~0.25 the fluid "boils" (see SimParams::viscosity); above ~50 it
    // behaves like syrup. Explicit viscosity is stable far beyond 50 at our
    // dt (limit ~ 0.125 h^2 rho0 / mu ~= 0.016 s at mu = 50), so the range is
    // about looks, not stability.
    params_.viscosity = std::clamp(mu, 0.25f, 50.0f);
}

void Simulation::setStiffness(float k) {
    // Low k: very squishy, the pool visibly compresses. High k: costs more
    // substeps (CFL); 2000 -> c ~= 45 m/s -> 12 substeps, ~3x the default cost.
    params_.stiffness = std::clamp(k, 50.0f, 2000.0f);
}

// Pour: emit a short row of particles at the cursor, moving along gravity.
// Runs on the substep clock so the emission rate doesn't depend on FPS.
void Simulation::emitPour(float dt) {
    if (!input_.pouring) {
        pourTimer_ = 0.0f;
        return;
    }
    pourTimer_ += dt;
    if (pourTimer_ < params_.pourInterval) return;
    pourTimer_ -= params_.pourInterval;

    const float s = params_.particleSpacing;
    const float r = params_.particleRadius;
    const float g = length(params_.gravity);
    const Vec2 down = g > 0.0f ? params_.gravity / g : Vec2{0.0f, -1.0f};
    const Vec2 across{-down.y, down.x};  // perpendicular to gravity

    for (int k = 0; k < params_.pourWidth; ++k) {
        if (static_cast<int>(particles_.size()) >= params_.maxParticles) return;

        const float offset = (k - 0.5f * (params_.pourWidth - 1)) * s;
        Vec2 pos = input_.pourPos + across * offset;
        pos.x = std::clamp(pos.x, r, params_.worldWidth - r);
        pos.y = std::clamp(pos.y, r, params_.worldHeight - r);

        // Never spawn on top of an existing particle: two particles much
        // closer than the rest spacing give a huge density spike, and the
        // resulting pressure kick launches them across the box.
        const float minDistSq = (0.9f * s) * (0.9f * s);
        bool blocked = false;
        for (const Particle& q : particles_) {
            if (lengthSq(q.pos - pos) < minDistSq) { blocked = true; break; }
        }
        if (blocked) continue;

        Particle p;
        p.pos = pos;
        p.vel = down * params_.pourSpeed;
        particles_.push_back(p);
    }
}

// Density: rho_i = sum_j m * W_poly6(|x_i - x_j|)
//
// Every particle (including itself, j == i, which contributes m * W(0)) is a
// small blob of mass smeared out by the kernel; density at i is how much of
// that smeared mass overlaps i.
//
// This is a brute-force O(N^2) loop: every particle checks every other one.
// Milestone 4 replaces the inner loop with a spatial grid lookup.
void Simulation::computeDensityPressure() {
    const float mass = params_.particleMass();
    const float h2 = kernels_.h2();
    const float k = params_.stiffness;
    const float rho0 = params_.restDensity;

    for (Particle& pi : particles_) {
        float density = 0.0f;
        for (const Particle& pj : particles_) {
            const float r2 = lengthSq(pi.pos - pj.pos);
            if (r2 < h2) density += mass * kernels_.poly6(r2);
        }
        // Boundary particles count as ordinary water mass for density.
        for (const Vec2& b : boundary_) {
            const float r2 = lengthSq(pi.pos - b);
            if (r2 < h2) density += mass * kernels_.poly6(r2);
        }
        pi.density = density;

        // Equation of state (Müller 2003): p = k (rho - rho0).
        // Clamped at 0: negative pressure would PULL particles together.
        // Near the free surface density is naturally low (fewer neighbours),
        // so unclamped it causes clumping and an artificial "stickiness".
        // Real cohesion should come from an explicit surface tension model.
        pi.pressure = std::max(0.0f, k * (density - rho0));
    }
}

// Pressure acceleration (Müller 2003, symmetrised form):
//   a_i = -sum_j m * (p_i + p_j) / (2 rho_i rho_j) * gradW_spiky(x_i - x_j)
//
// Why (p_i + p_j)/2 instead of just p_j: the plain SPH estimate isn't
// symmetric, so i would push j harder than j pushes i, violating Newton's
// third law (momentum isn't conserved and the fluid drifts). Averaging the
// two pressures makes the pair forces equal and opposite.
//
// Viscosity acceleration (Müller 2003):
//   a_i += mu/rho_i * sum_j m * (v_j - v_i) / rho_j * lapW_visc(r)
//
// Each neighbour nudges i's velocity toward its own, weighted by distance.
// The (v_j - v_i) form is already symmetric, so momentum is conserved; only
// RELATIVE motion is damped, so a uniformly moving blob is left alone.
//
// Boundary particles push back with the fluid particle's OWN pressure and
// density ("pressure mirroring", Akinci 2012): p_b = p_i, rho_b = rho_i, so
// (p_i + p_b) / (2 rho_b) = p_i / rho_i. The wall therefore pushes exactly as
// hard as the fluid presses on it. They are left out of viscosity, which
// makes the walls frictionless ("free slip").
void Simulation::computeAccelerations() {
    const float mass = params_.particleMass();
    const float h2 = kernels_.h2();
    const float mu = params_.viscosity;

    for (size_t i = 0; i < particles_.size(); ++i) {
        Particle& pi = particles_[i];
        Vec2 pressureAccel{0.0f, 0.0f};
        Vec2 viscosityAccel{0.0f, 0.0f};

        for (size_t j = 0; j < particles_.size(); ++j) {
            if (i == j) continue;
            const Particle& pj = particles_[j];

            const Vec2 rij = pi.pos - pj.pos;
            const float r2 = lengthSq(rij);
            // Skip far pairs, and exactly-coincident ones (direction undefined).
            if (r2 >= h2 || r2 < 1e-12f) continue;

            const float r = std::sqrt(r2);
            const float sharedPressure = (pi.pressure + pj.pressure) / (2.0f * pj.density);
            pressureAccel -= kernels_.spikyGradient(rij, r) * (mass * sharedPressure);

            viscosityAccel += (pj.vel - pi.vel) *
                              (mass / pj.density * kernels_.viscosityLaplacian(r));
        }

        const float mirroredPressure = pi.pressure / pi.density;
        for (const Vec2& b : boundary_) {
            const Vec2 rib = pi.pos - b;
            const float r2 = lengthSq(rib);
            if (r2 >= h2 || r2 < 1e-12f) continue;
            pressureAccel -= kernels_.spikyGradient(rib, std::sqrt(r2)) * (mass * mirroredPressure);
        }

        // Force per unit area -> acceleration: divide by i's density.
        pi.accel = (pressureAccel + viscosityAccel * mu) / pi.density + params_.gravity;

        // Mouse push (right drag). Not physics, a user-applied body force:
        //  * drag toward the mouse velocity, like a paddle moving through the
        //    water. Because it relaxes v toward a target rather than adding a
        //    fixed force, it cannot pump in unbounded energy.
        //  * outward repulsion, so a stationary cursor still parts the water.
        // Both fade linearly from full strength at the cursor to 0 at the edge.
        if (input_.pushing) {
            const Vec2 fromMouse = pi.pos - input_.pushPos;
            const float d = length(fromMouse);
            if (d < params_.pushRadius) {
                const float falloff = 1.0f - d / params_.pushRadius;
                pi.accel += (input_.pushVel - pi.vel) * (params_.pushDragRate * falloff);
                if (d > 1e-6f) {
                    pi.accel += fromMouse / d * (params_.pushRepulsion * falloff);
                }
            }
        }
    }
}

void Simulation::integrate(float dt) {
    const float maxSpeedSq = params_.maxSpeed * params_.maxSpeed;

    for (Particle& p : particles_) {
        // Semi-implicit (symplectic) Euler: update velocity first, then use
        // the NEW velocity to update position. Plain explicit Euler uses the
        // old velocity and steadily injects energy, so oscillating systems
        // blow up; this ordering keeps energy bounded at the same cost.
        p.vel += p.accel * dt;

        // Velocity clamp: rescale (keeping direction) if too fast.
        const float speedSq = lengthSq(p.vel);
        if (speedSq > maxSpeedSq) {
            p.vel *= params_.maxSpeed / std::sqrt(speedSq);
        }

        p.pos += p.vel * dt;
    }
}

void Simulation::resolveWallCollisions() {
    const float r = params_.particleRadius;
    const float minX = r;
    const float maxX = params_.worldWidth - r;
    const float minY = r;
    const float maxY = params_.worldHeight - r;
    const float e = params_.wallRestitution;

    for (Particle& p : particles_) {
        // Project the particle back inside the box, then reflect the
        // velocity component normal to that wall, scaled by restitution.
        // Only reflect if moving INTO the wall, so a particle that was
        // already pushed out isn't flipped back in on the next substep.
        if (p.pos.x < minX) {
            p.pos.x = minX;
            if (p.vel.x < 0.0f) p.vel.x = -p.vel.x * e;
        } else if (p.pos.x > maxX) {
            p.pos.x = maxX;
            if (p.vel.x > 0.0f) p.vel.x = -p.vel.x * e;
        }

        if (p.pos.y < minY) {
            p.pos.y = minY;
            if (p.vel.y < 0.0f) p.vel.y = -p.vel.y * e;
        } else if (p.pos.y > maxY) {
            p.pos.y = maxY;
            if (p.vel.y > 0.0f) p.vel.y = -p.vel.y * e;
        }
    }
}
