// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#pragma once

#include <functional>

#include "manifold/manifold.h"

namespace manifold {

/**
 * @brief An edge of a mesh, with the triangles on its left and right.
 */
struct MeshEdge {
  vec3 start, end;
  vec3 normal[2];
  int originalID[2];
};

/**
 * @brief Which edges Fillet() rounds, and how.
 */
struct FilletOptions {
  /// True for the edges to round. Without it, all that are sharper than
  /// minSharpAngle.
  std::function<bool(const MeshEdge&)> isChosen;
  /// An edge between two flat facets ends a face if it bends by at least this
  /// many degrees. The ball rolls over the others.
  double minSharpAngle = 40;
  /// Cut straight from one line that the ball touches to the other.
  bool isChamfer = false;
  /// The radius at a point of an edge, in place of the one for all. Close to a
  /// corner where edges meet it stays the same. If corners are too close to
  /// each other for that, they get the smaller one.
  std::function<double(vec3)> radiusAt;
  /// Makes a chamfer without a ball: how far from this point of the edge to
  /// cut, along the face of normal[0] and along that of normal[1].
  std::function<vec2(const MeshEdge&, vec3)> distancesAt;
  /// How finely to divide the round faces.
  CircularQuality quality;
};

/**
 * Rounds edges. A ball rolls along each chosen edge and touches the faces on
 * both sides. At an outside edge all that it cannot reach from within is cut
 * off, and at an inside edge all that it cannot reach from without is filled.
 * If all outside edges are chosen, that is close to shrinking and growing the
 * part by the ball, and for all inside edges to growing and shrinking it. But
 * an edge that leaves through a face is rounded up to there, and walls or gaps
 * that are thinner than the ball stay.
 *
 * The round faces are flat strips, and the edges between them lie on the exact
 * shape. The new faces have originalIDs that the part does not have.
 *
 * @param part The solid with the edges.
 * @param radius The radius of the ball. If it cannot touch both faces of an
 * edge, the result is an invalid Manifold.
 * @param options Which edges to round, and how. By default all that are at
 * least 40 degrees sharp. The radius can change along an edge, and a chamfer
 * can have two distances.
 */
Manifold Fillet(const Manifold& part, double radius,
                const FilletOptions& options = {});

}  // namespace manifold
