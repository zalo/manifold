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

#include <vector>

#include "manifold/manifold.h"

namespace manifold {

/**
 * @brief One step of a loft, ready for Manifold::Sweep(crossSections, path).
 *
 * Point i of each outline always goes to point i of the same outline in the
 * next cross-section.
 */
struct LoftStep {
  std::vector<Polygons> crossSections;
  std::vector<mat3x4> path;
};

/**
 * Finds out which points of each profile become which ones of the next profile.
 * The loft is the union of the sweeps of all steps that this returns.
 *
 * Steps between profiles that already fit together are in one sweep. Others
 * have more points than the profiles, and more cross-sections where something
 * starts or ends on the way. They can also go back from the second profile to
 * the first one, so that both directions of a loft are the same solid.
 *
 * To change what this does, for example for smooth sides, change the
 * cross-sections before they are swept.
 *
 * @param profiles Two or more sets of non-overlapping polygons.
 * @param poses The transform of each profile from the XY plane to its place.
 * @return No steps if nothing has a volume. If there are not as many poses as
 * profiles, or fewer than two, or anything is not finite, a single step without
 * cross-sections, for which Sweep() returns an error.
 */
std::vector<LoftStep> MatchLoft(const std::vector<Polygons>& profiles,
                                const std::vector<mat3x4>& poses);

/**
 * Constructs a manifold that passes through a series of 2D profiles in space,
 * like a wing through its sections. This is the union of the sweeps of all
 * steps of MatchLoft().
 *
 * Each step from one profile to the next has straight sides, so a curve needs
 * enough profiles. A path can cross itself, and is closed if it ends where it
 * starts.
 *
 * The profiles can be of any shape. If two of them hardly differ in more than
 * size and place, the same points are pairs. If not, the outlines are paired by
 * the place, the direction and the length of their parts, keep mirror lines and
 * half turns that both have, and are connected by flat triangles that bend as
 * little as possible. Only where those would cross, the sides are twisted, and
 * divided to be closer than 1% of the size of the profiles. This only looks at
 * the 2D coordinates, so to twist the solid, turn the poses, and by less than
 * 90 degrees for each step. Of two profiles that face opposite ways, one is
 * seen from the back.
 *
 * If one profile has more parts than the other one, each whole part goes to all
 * of those that it becomes, and so do its holes. So where a pipe becomes
 * several ones, its wall has no gap. If a part has more holes on one end, a
 * hole opens to the side, ends at a point on the way, or divides in the middle.
 *
 * There is no exact rule for what a loft has to look like, so what this finds
 * can change with small changes of the profiles, and from one version to the
 * next. If all ways to pair the outlines cross, it takes the one with the
 * fewest crossings. The result is still a valid solid with the right profiles
 * at its ends, but its sides can have folds.
 *
 * A contour of one or two points makes a tip or a ridge, and so does a pose
 * with a scale of zero. A step within a plane adds nothing, so it can be used
 * for a sudden change. If no step has a volume, the result is an empty Manifold
 * with no error.
 *
 * @param profiles Two or more sets of non-overlapping polygons.
 * @param poses The transform of each profile from the XY plane to its place.
 */
Manifold Loft(const std::vector<Polygons>& profiles,
              const std::vector<mat3x4>& poses);
}  // namespace manifold
