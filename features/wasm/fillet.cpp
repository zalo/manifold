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

#include "manifold/features/fillet.h"

#include <emscripten/bind.h>

// What fillet.js calls. Each function is a pointer into the table, or 0.
namespace {
using namespace manifold;

Manifold FilletWith(const Manifold& part, double radius, uintptr_t isChosen,
                    uintptr_t radiusAt, uintptr_t distancesAt,
                    double minSharpAngle, bool isChamfer,
                    CircularQuality quality) {
  FilletOptions options;
  options.minSharpAngle = minSharpAngle;
  options.isChamfer = isChamfer;
  options.quality = quality;
  if (isChosen != 0) {
    const auto f = reinterpret_cast<int (*)(const MeshEdge&)>(isChosen);
    options.isChosen = [f](const MeshEdge& edge) { return f(edge) != 0; };
  }
  if (radiusAt != 0) {
    const auto f = reinterpret_cast<double (*)(const vec3&)>(radiusAt);
    options.radiusAt = [f](vec3 point) { return f(point); };
  }
  if (distancesAt != 0) {
    const auto f =
        reinterpret_cast<void (*)(vec2&, const MeshEdge&, const vec3&)>(
            distancesAt);
    options.distancesAt = [f](const MeshEdge& edge, vec3 point) {
      vec2 out(0.0);
      f(out, edge, point);
      return out;
    };
  }
  return Fillet(part, radius, options);
}
}  // namespace

EMSCRIPTEN_BINDINGS(manifold_features) {
  emscripten::function("_Fillet", &FilletWith);
}
