#include "Simulation.h"

#include <random>

Simulation::Simulation(SimParams params) : params_(params) {
    reset();
}

void Simulation::reset() {
    particles_.clear();
    params_.gravity = {0.0f, -9.81f};

    // A "dam break" block of water in the left part of the box.
    constexpr int kCols = 40;
    constexpr int kRows = 30;
    constexpr float kSpacing = 0.02f;  // 2 cm between particle centres
    spawnBlock({0.2f, 0.3f}, kCols, kRows, kSpacing);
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
            p.vel = {0.0f, 0.0f};
            particles_.push_back(p);
        }
    }
}

void Simulation::step(float dt) {
    const int substeps = params_.substeps > 0 ? params_.substeps : 1;
    const float subDt = dt / static_cast<float>(substeps);
    for (int i = 0; i < substeps; ++i) {
        // Milestone 2 will compute density/pressure forces here, before
        // integration. For now the only force is gravity.
        integrate(subDt);
        resolveWallCollisions();
    }
}

void Simulation::flipGravity() {
    params_.gravity = -params_.gravity;
}

void Simulation::integrate(float dt) {
    const float maxSpeedSq = params_.maxSpeed * params_.maxSpeed;

    for (Particle& p : particles_) {
        // Semi-implicit (symplectic) Euler: update velocity first, then use
        // the NEW velocity to update position. Plain explicit Euler uses the
        // old velocity and steadily injects energy, so oscillating systems
        // blow up; this ordering keeps energy bounded at the same cost.
        p.vel += params_.gravity * dt;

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
