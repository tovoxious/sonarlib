// SPDX-License-Identifier: GPL-3.0-or-later
// The hairs of a rounded model's fur (sl_ninja_smooth_fur): one small picture, the same for every model, that says how
// tall a hair stands at each spot. A layer of the fur keeps the spots whose hair reaches it.
#pragma once

#include <sonar/base/vector.hpp>

#include <cstdint>

namespace sonar::ninja {

constexpr uint32_t hair_picture_size = 512; // texels a side
constexpr uint32_t hair_picture_hairs = 64; // hairs a side

// The picture, RGBA8 with every smaller level after it, and how many levels: a hair's height in alpha, its own
// brightness in red, green and blue, half of 1 in the middle. It repeats. False when out of memory.
bool hair_picture(Vector<uint8_t>& texels, uint32_t& levels);

} // namespace sonar::ninja
