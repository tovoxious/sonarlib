// SPDX-License-Identifier: GPL-3.0-or-later
#include "coat.hpp"

#include <algorithm>

namespace sonar::ninja {
namespace {

// A number from 0 to 1 of a grid point's own, the same on every host.
float own_number(uint32_t x, uint32_t y, uint32_t which) {
    uint32_t h = x * 0x9E3779B1u ^ y * 0x85EBCA77u ^ which * 0xC2B2AE3Du;
    h = (h ^ h >> 15) * 0x2C1B3C6Du;
    h = (h ^ h >> 12) * 0x297A2D39u;
    return static_cast<float>((h ^ h >> 15) >> 8) / 16777215.0f;
}

constexpr uint32_t tufts = 5; // slow waves of longer and shorter across the picture

float tuft(float x, float y) {
    const auto i = static_cast<uint32_t>(x), j = static_cast<uint32_t>(y);
    float s = x - static_cast<float>(i), t = y - static_cast<float>(j);
    s = s * s * (3.0f - 2.0f * s);
    t = t * t * (3.0f - 2.0f * t);
    const auto at = [&](uint32_t a, uint32_t b) { return own_number((i + a) % tufts, (j + b) % tufts, 3); };
    return (at(0, 0) * (1.0f - s) + at(1, 0) * s) * (1.0f - t) + (at(0, 1) * (1.0f - s) + at(1, 1) * s) * t;
}

uint8_t byte_of(float f) { return static_cast<uint8_t>(std::clamp(f, 0.0f, 1.0f) * 255.0f + 0.5f); }

} // namespace

bool hair_picture(Vector<uint8_t>& texels, uint32_t& levels) {
    constexpr uint32_t n = hair_picture_size, hairs = hair_picture_hairs;
    size_t size = 0;
    levels = 0;
    for (uint32_t side = n; side != 0; side /= 2, ++levels)
        size += size_t{side} * side * 4;
    if (!texels.resize(size))
        return false;
    // Each hair's place in its cell, height and shade, worked out once: a texel looks at nine of them, and the picture
    // is made in the middle of a game.
    struct Hair {
        float x, y, height, shade;
    };
    Vector<Hair> all;
    if (!all.resize(size_t{hairs} * hairs))
        return false;
    for (uint32_t y = 0; y < hairs; ++y)
        for (uint32_t x = 0; x < hairs; ++x) {
            const float a = own_number(x, y, 1);
            all[size_t{y} * hairs + x] = {0.5f + (a - 0.5f) * 0.8f, 0.5f + (own_number(x, y, 2) - 0.5f) * 0.8f,
                                          0.55f + 0.45f * own_number(x, y, 0), a};
        }
    uint8_t* out = texels.data();
    for (uint32_t y = 0; y < n; ++y)
        for (uint32_t x = 0; x < n; ++x, out += 4) {
            // The nearest hair, each standing somewhere about the middle of its own cell.
            const float u = (static_cast<float>(x) + 0.5f) * hairs / n, v = (static_cast<float>(y) + 0.5f) * hairs / n;
            const auto cx = static_cast<uint32_t>(u), cy = static_cast<uint32_t>(v);
            float nearest = 9.0f, height = 0.0f, shade = 0.0f;
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const uint32_t hx = (cx + hairs + static_cast<uint32_t>(dx)) % hairs;
                    const uint32_t hy = (cy + hairs + static_cast<uint32_t>(dy)) % hairs;
                    const Hair& hair = all[size_t{hy} * hairs + hx];
                    const float a = u - (static_cast<float>(cx) + static_cast<float>(dx) + hair.x);
                    const float b = v - (static_cast<float>(cy) + static_cast<float>(dy) + hair.y);
                    const float far = a * a + b * b;
                    if (far < nearest) {
                        nearest = far;
                        height = hair.height;
                        shade = hair.shade;
                    }
                }
            // It narrows to its tip, and stands taller within a tuft.
            const float narrow = 1.0f - nearest / (0.66f * 0.66f);
            height *= 0.55f + 0.65f * tuft(u * tufts / hairs, v * tufts / hairs);
            out[0] = out[1] = out[2] = byte_of(0.4f + 0.2f * shade);
            out[3] = byte_of(height * std::max(narrow, 0.0f));
        }
    const uint8_t* from = texels.data();
    for (uint32_t side = n / 2; side != 0; side /= 2) {
        const size_t row = size_t{side} * 2 * 4;
        for (uint32_t y = 0; y < side; ++y)
            for (uint32_t x = 0; x < side; ++x)
                for (uint32_t c = 0; c < 4; ++c) {
                    const uint8_t* q = from + (2 * y) * row + size_t{2} * x * 4 + c;
                    *out++ = static_cast<uint8_t>((q[0] + q[4] + q[row] + q[row + 4] + 2) / 4);
                }
        from += row * 2 * side;
    }
    // Averages lose the tall and the short, and the coat would lie down as it goes away: each smaller picture down to a
    // texel a hair gets the first one's share of every height back, and the next half of it.
    uint32_t first[256] = {};
    for (size_t i = 0; i < size_t{n} * n; ++i)
        ++first[texels[i * 4 + 3]];
    uint8_t* at = texels.data() + size_t{n} * n * 4;
    for (uint32_t side = n / 2; side >= hairs / 2; side /= 2) {
        const size_t count = size_t{side} * side;
        uint32_t own[256] = {};
        for (size_t i = 0; i < count; ++i)
            ++own[at[i * 4 + 3]];
        uint8_t to[256] = {};
        uint64_t below = 0, passed = first[0];
        uint32_t height = 0;
        for (uint32_t h = 0; h < 256; ++h) {
            const uint64_t middle = (2 * below + own[h]) * (size_t{n} * n / count) / 2; // of the texels at this height
            while (height < 255 && passed <= middle)
                passed += first[++height];
            to[h] = static_cast<uint8_t>(side >= hairs ? height : (height + h + 1) / 2);
            below += own[h];
        }
        for (size_t i = 0; i < count; ++i)
            at[i * 4 + 3] = to[at[i * 4 + 3]];
        at += count * 4;
    }
    return true;
}

} // namespace sonar::ninja
