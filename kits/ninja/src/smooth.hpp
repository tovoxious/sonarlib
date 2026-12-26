// SPDX-License-Identifier: GPL-3.0-or-later
// Rounding a compiled chunk model off (sl_ninja_compile_chunk_smooth): Loop subdivision of its surface in the rest
// pose, each new point kept as weights of the original corners and so as parts of their joints.
#pragma once

#include "compile.hpp"

namespace sonar::ninja {

// A model's flag once it is rounded off, beside the compile's own: no caller gives it.
constexpr uint32_t smoothed_flag = 0x80000000u;

enum class Smoothed : uint8_t { done, left, out_of_memory };

// Rounds model off, its sections made and its core meshes not yet: its vertices, parts, indices, joint maps, counts,
// flags and key are replaced. left: nothing to round or a vertex it cannot take, and the model is as it was.
Smoothed smooth_model(sl_ninja_model& model, const sl_ninja_smooth& options);

} // namespace sonar::ninja
