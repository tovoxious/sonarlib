// SPDX-License-Identifier: GPL-3.0-or-later
// Rounding a compiled chunk model off (sl_ninja_compile_chunk_smooth): Loop subdivision of its surface in the rest
// pose, each new point kept as weights of the original corners and so as parts of their joints.
#pragma once

#include "compile.hpp"

namespace sonar::ninja {

// A model's flag once it is rounded off, beside the compile's own: no caller gives it.
constexpr uint32_t smoothed_flag = 0x80000000u;

enum class Smoothed : uint8_t { done, left, out_of_memory, invalid };

// Rounds model off, its sections made and its core meshes not yet: its vertices, parts, indices, joint maps, counts,
// flags, key and shares are replaced. left: nothing to round or a vertex it cannot take, and the model is as it was.
// invalid: a crisp edge or a piece the model does not have or cannot put in place.
Smoothed smooth_model(sl_ninja_model& model, const sl_ninja_smooth& options);

// A model's corners in the rest pose, 3 a corner, as sl_ninja_smooth.crisp_edges numbers them, and its triangles'
// corners, 3 a triangle, for a tool that chooses them. False out of memory or where smooth_model would leave it.
bool smooth_corners(sl_ninja_model& model, Vector<float>& corners, Vector<uint32_t>& triangles);

} // namespace sonar::ninja
