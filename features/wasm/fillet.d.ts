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

import type {CircularQuality, Manifold, Vec2, Vec3} from 'manifold-3d';

/**
 * An edge of a mesh, with the normals and originalIDs of the triangles on its
 * left and right.
 */
export type MeshEdge = {
  start: Vec3,
  end: Vec3,
  normal: [Vec3, Vec3],
  originalID: [number, number]
};

export type FilletOptions = {
  /** True for the edges to round. Without it, all sharper ones are. */
  isChosen?: (edge: MeshEdge) => boolean,
  /** In degrees. The default is 40. */
  minSharpAngle?: number,
  /** Cut straight from one line that the ball touches to the other. */
  isChamfer?: boolean,
  /** The radius at a point of an edge, in place of the one for all. */
  radiusAt?: (point: Vec3) => number,
  /**
   * Makes a chamfer without a ball: how far from this point of the edge to cut,
   * along the face of normal[0] and along that of normal[1].
   */
  distancesAt?: (edge: MeshEdge, point: Vec3) => Vec2,
  /** How finely to divide the round faces. */
  quality?: CircularQuality|number
};

declare module 'manifold-3d' {
  interface ManifoldToplevel {
    /**
     * Rounds edges. A ball of this radius rolls along each chosen edge and
     * touches the faces on both sides. At an outside edge all that it cannot
     * reach from within is cut off, and at an inside edge all that it cannot
     * reach from without is filled. If the ball does not fit somewhere, this
     * throws a ManifoldError.
     */
    fillet(part: Manifold, radius: number, options?: FilletOptions): Manifold;
  }
}
