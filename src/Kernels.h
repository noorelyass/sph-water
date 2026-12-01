#pragma once

#include "Vec2.h"

// SPH smoothing kernels from Müller et al. 2003, "Particle-Based Fluid
// Simulation for Interactive Applications", re-normalised for 2D.
//
// A kernel W(r, h) is a weighting function: how much a neighbour at distance
// r contributes to a quantity at this particle. It is zero beyond the
// smoothing radius h and integrates to 1 over its support, so that
// "sum of mass * W" really is a density.
//
// The paper's constants (315/64πh^9 etc.) are for 3D. In 2D we integrate over
// a disc instead of a ball, which gives different constants:
//
//   kernel     | W(r)                     | 3D constant   | 2D constant
//   poly6      | (h^2 - r^2)^3            | 315/(64πh^9)  | 4/(πh^8)
//   spiky      | (h - r)^3                | 15/(πh^6)     | 10/(πh^5)
//   viscosity  | (Laplacian) (h - r)      | 45/(πh^6)     | 40/(πh^5)
//
// Coefficients depend only on h, so they are computed once here instead of
// calling pow() per particle pair.
class SphKernels {
public:
    explicit SphKernels(float h)
        : h_(h),
          h2_(h * h),
          poly6Coeff_(4.0f / (kPi * pow8(h))),
          spikyCoeff_(10.0f / (kPi * pow5(h))),
          spikyGradCoeff_(-30.0f / (kPi * pow5(h))),
          viscLaplacianCoeff_(40.0f / (kPi * pow5(h))) {}

    float h() const { return h_; }
    float h2() const { return h2_; }

    // POLY6: used for DENSITY.
    // Takes r^2 directly, so density needs no sqrt at all. Smooth and flat
    // near r = 0, which gives a stable, low-noise density estimate.
    // Its gradient vanishes at r = 0, which is why it is NOT used for pressure.
    float poly6(float r2) const {
        if (r2 >= h2_) return 0.0f;
        const float d = h2_ - r2;
        return poly6Coeff_ * d * d * d;
    }

    // SPIKY: used for PRESSURE (via its gradient).
    // Sharp peak at r = 0 means its gradient stays strong as particles get
    // close, so pressure keeps pushing them apart instead of letting them
    // clump. (With poly6 the repulsion would fade to zero exactly when
    // particles overlap, the opposite of what we want.)
    float spiky(float r) const {
        if (r >= h_) return 0.0f;
        const float d = h_ - r;
        return spikyCoeff_ * d * d * d;
    }

    // Gradient of spiky w.r.t. particle i's position, given
    // rij = x_i - x_j and r = |rij| (caller already has r, so pass it in).
    // Points from j towards i scaled by a NEGATIVE coefficient, i.e. it points
    // towards j; pressure force uses -gradW, which pushes i away from j.
    Vec2 spikyGradient(Vec2 rij, float r) const {
        if (r >= h_ || r <= 0.0f) return {0.0f, 0.0f};
        const float d = h_ - r;
        return rij * (spikyGradCoeff_ * d * d / r);
    }

    // VISCOSITY kernel Laplacian: used for VISCOSITY.
    // Viscosity is diffusion of velocity, which is a Laplacian term. Müller
    // designed this kernel so its Laplacian, 40/(pi h^5) * (h - r) in 2D, is
    // POSITIVE everywhere inside h. With poly6 or spiky the Laplacian goes
    // negative for close pairs, so "viscosity" would ADD relative velocity
    // and inject energy, the opposite of damping.
    float viscosityLaplacian(float r) const {
        if (r >= h_) return 0.0f;
        return viscLaplacianCoeff_ * (h_ - r);
    }

private:
    static constexpr float kPi = 3.14159265358979323846f;
    static constexpr float pow5(float x) { return x * x * x * x * x; }
    static constexpr float pow8(float x) { const float x2 = x * x; const float x4 = x2 * x2; return x4 * x4; }

    float h_;
    float h2_;
    float poly6Coeff_;
    float spikyCoeff_;
    float spikyGradCoeff_;
    float viscLaplacianCoeff_;
};
