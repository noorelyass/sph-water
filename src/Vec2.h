#pragma once

#include <cmath>

// Minimal 2D vector used by the physics code.
//
// Deliberately independent of raylib's Vector2 so the simulation has no
// dependency on the rendering library (it can be unit-tested headless, and
// the renderer is the only place that converts between the two).
struct Vec2 {
    float x = 0.0f;
    float y = 0.0f;

    constexpr Vec2() = default;
    constexpr Vec2(float x_, float y_) : x(x_), y(y_) {}

    constexpr Vec2 operator+(Vec2 o) const { return {x + o.x, y + o.y}; }
    constexpr Vec2 operator-(Vec2 o) const { return {x - o.x, y - o.y}; }
    constexpr Vec2 operator*(float s) const { return {x * s, y * s}; }
    constexpr Vec2 operator/(float s) const { return {x / s, y / s}; }
    constexpr Vec2 operator-() const { return {-x, -y}; }

    Vec2& operator+=(Vec2 o) { x += o.x; y += o.y; return *this; }
    Vec2& operator-=(Vec2 o) { x -= o.x; y -= o.y; return *this; }
    Vec2& operator*=(float s) { x *= s; y *= s; return *this; }
};

constexpr Vec2 operator*(float s, Vec2 v) { return v * s; }

constexpr float dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }

// Squared length avoids a sqrt; use it for comparisons against r^2.
constexpr float lengthSq(Vec2 v) { return dot(v, v); }

inline float length(Vec2 v) { return std::sqrt(lengthSq(v)); }
