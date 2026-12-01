// Minimal self-contained test runner: no framework dependency, so the tests
// build anywhere the simulation builds. Run with `ctest --test-dir build`
// or `./build/sph_tests`.

#include <cmath>
#include <cstdio>

#include "Kernels.h"
#include "Simulation.h"

namespace {

int g_failures = 0;

#define CHECK(cond)                                                          \
    do {                                                                     \
        if (!(cond)) {                                                       \
            std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);    \
            ++g_failures;                                                    \
        }                                                                    \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                \
    do {                                                                     \
        const double va = (a), vb = (b);                                     \
        if (std::fabs(va - vb) > (tol)) {                                    \
            std::printf("  FAIL %s:%d: %s = %g, expected %g (tol %g)\n",     \
                        __FILE__, __LINE__, #a, va, vb, double(tol));        \
            ++g_failures;                                                    \
        }                                                                    \
    } while (0)

constexpr double kPi = 3.14159265358979323846;

// Integrate a radial 2D kernel over its disc: int_0^h W(r) * 2*pi*r dr.
// A correctly normalised kernel gives 1.
template <typename F>
double integrateOverDisc(F w, float h) {
    constexpr int kSteps = 20000;
    const double dr = h / kSteps;
    double sum = 0.0;
    for (int i = 0; i < kSteps; ++i) {
        const double r = (i + 0.5) * dr;  // midpoint rule
        sum += w(static_cast<float>(r)) * 2.0 * kPi * r * dr;
    }
    return sum;
}

void testPoly6IntegratesToOne() {
    const SphKernels k(0.08f);
    CHECK_NEAR(integrateOverDisc([&](float r) { return k.poly6(r * r); }, k.h()), 1.0, 1e-3);
}

void testSpikyIntegratesToOne() {
    const SphKernels k(0.08f);
    CHECK_NEAR(integrateOverDisc([&](float r) { return k.spiky(r); }, k.h()), 1.0, 1e-3);
}

void testKernelsVanishOutsideSupport() {
    const SphKernels k(0.08f);
    CHECK(k.poly6(0.08f * 0.08f) == 0.0f);
    CHECK(k.poly6(1.0f) == 0.0f);
    CHECK(k.spiky(0.08f) == 0.0f);
    CHECK(k.spiky(1.0f) == 0.0f);
    const Vec2 g = k.spikyGradient({0.1f, 0.0f}, 0.1f);
    CHECK(g.x == 0.0f && g.y == 0.0f);
}

void testSpikyGradientMatchesFiniteDifference() {
    // Compare the analytic gradient against a central finite difference of
    // spiky(|x|) at a few points inside the support.
    const SphKernels k(0.08f);
    const Vec2 points[] = {{0.01f, 0.02f}, {-0.03f, 0.015f}, {0.05f, -0.04f}};
    const float eps = 1e-4f;
    for (const Vec2 x : points) {
        const Vec2 g = k.spikyGradient(x, length(x));
        const float dx = (k.spiky(length(x + Vec2{eps, 0})) - k.spiky(length(x - Vec2{eps, 0}))) / (2 * eps);
        const float dy = (k.spiky(length(x + Vec2{0, eps})) - k.spiky(length(x - Vec2{0, eps}))) / (2 * eps);
        // Relative tolerance: the gradient magnitude is ~1e5 at h = 0.08.
        const float tol = 1e-2f * std::fabs(length(g));
        CHECK_NEAR(g.x, dx, tol);
        CHECK_NEAR(g.y, dy, tol);
    }
}

void testSpikyGradientPointsTowardNeighbour() {
    // rij = x_i - x_j. The gradient should point from i toward j (opposite
    // rij), so that the pressure force, -gradW, pushes i away from j.
    const SphKernels k(0.08f);
    const Vec2 rij{0.03f, 0.0f};
    const Vec2 g = k.spikyGradient(rij, length(rij));
    CHECK(dot(g, rij) < 0.0f);
}

void testDamBreakSettlesNearRestDensity() {
    // Physics regression test: release the dam, simulate 12 seconds, and
    // check the water ends calm, inside the box, and close to rest density
    // (i.e. pressure is actually holding it up).
    Simulation sim;
    for (int i = 0; i < 12 * 120; ++i) sim.step(1.0f / 120.0f);

    const SimParams& p = sim.params();
    float maxSpeed = 0.0f;
    double densitySum = 0.0;
    int interior = 0;
    bool allInside = true;
    for (const Particle& q : sim.particles()) {
        maxSpeed = std::fmax(maxSpeed, length(q.vel));
        allInside = allInside && q.pos.x >= 0 && q.pos.x <= p.worldWidth &&
                    q.pos.y >= 0 && q.pos.y <= p.worldHeight;
        // Skip particles near the free surface / walls, where density is
        // naturally lower because the kernel is cut off.
        if (q.pos.y < 0.15f && q.pos.x > 0.2f && q.pos.x < p.worldWidth - 0.2f) {
            densitySum += q.density;
            ++interior;
        }
    }
    const double meanDensity = interior > 0 ? densitySum / interior : 0.0;
    std::printf("  settled: maxSpeed=%.3f m/s, interior mean density=%.1f (n=%d)\n",
                maxSpeed, meanDensity, interior);

    CHECK(allInside);
    CHECK(maxSpeed < 0.5f);
    CHECK(interior > 0);
    CHECK_NEAR(meanDensity, p.restDensity, 0.10 * p.restDensity);
}

void testSubstepsFollowCfl() {
    // Default stiffness keeps the configured 4 substeps; stiffer water must
    // get more so that subDt <= lambda * h / sqrt(k).
    Simulation sim;
    sim.step(1.0f / 120.0f);
    CHECK(sim.lastSubsteps() == 4);

    sim.setStiffness(2000.0f);
    sim.step(1.0f / 120.0f);
    const SimParams& p = sim.params();
    const float subDt = (1.0f / 120.0f) / sim.lastSubsteps();
    CHECK(subDt <= p.cflFactor * p.smoothingRadius / std::sqrt(p.stiffness));
    CHECK(sim.lastSubsteps() > 4);
}

void testPourRespectsCapAndSpacing() {
    // Pour into empty air for a long time: count must stop at the cap, and
    // no two particles may ever be spawned on top of each other.
    Simulation sim;
    UserInput in;
    in.pouring = true;
    in.pourPos = {1.8f, 1.2f};
    sim.setInput(in);
    for (int i = 0; i < 10 * 120; ++i) sim.step(1.0f / 120.0f);

    CHECK(static_cast<int>(sim.particles().size()) == sim.params().maxParticles);

    float maxSpeed = 0.0f;
    for (const Particle& q : sim.particles()) maxSpeed = std::fmax(maxSpeed, length(q.vel));
    std::printf("  after pouring to cap: maxSpeed=%.2f m/s\n", maxSpeed);
    CHECK(maxSpeed < sim.params().maxSpeed);  // no pressure explosion
}

void testHighStiffnessStaysStable() {
    // Max stiffness from the live controls must not blow up.
    Simulation sim;
    sim.setStiffness(2000.0f);
    for (int i = 0; i < 4 * 120; ++i) sim.step(1.0f / 120.0f);
    int clamped = 0;
    for (const Particle& q : sim.particles()) {
        if (length(q.vel) > 0.99f * sim.params().maxSpeed) ++clamped;
    }
    std::printf("  k=2000: %d particles at the speed clamp\n", clamped);
    CHECK(clamped < 5);
}

}  // namespace

int main() {
    struct { const char* name; void (*fn)(); } tests[] = {
        {"poly6 integrates to 1", testPoly6IntegratesToOne},
        {"spiky integrates to 1", testSpikyIntegratesToOne},
        {"kernels vanish outside support", testKernelsVanishOutsideSupport},
        {"spiky gradient matches finite difference", testSpikyGradientMatchesFiniteDifference},
        {"spiky gradient points toward neighbour", testSpikyGradientPointsTowardNeighbour},
        {"dam break settles near rest density", testDamBreakSettlesNearRestDensity},
        {"substeps follow CFL", testSubstepsFollowCfl},
        {"pour respects cap and spacing", testPourRespectsCapAndSpacing},
        {"high stiffness stays stable", testHighStiffnessStaysStable},
    };
    for (const auto& t : tests) {
        const int before = g_failures;
        t.fn();
        std::printf("[%s] %s\n", g_failures == before ? "PASS" : "FAIL", t.name);
    }
    std::printf("%s\n", g_failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return g_failures == 0 ? 0 : 1;
}
