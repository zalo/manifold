# Features

Functions that need only the public headers of Manifold, as a library above it.
So far there is one, `Fillet()`.

## Fillet

`Fillet()` rounds or chamfers the edges of a solid. A ball rolls along each
chosen edge and touches the faces on both sides. What it cannot reach is cut off
at an outside edge and filled at an inside edge. Where edges meet, it turns from
one to the next.

Round only the edges around the top:

```cpp
#include "manifold/features/fillet.h"
using namespace manifold;

const Manifold box = Manifold::Cube({40, 30, 20});
FilletOptions top;
top.isChosen = [](const MeshEdge& e) {
  return e.start.z == 20 && e.end.z == 20;
};
const Manifold rounded = Fillet(box, 3, top);
```

Let the radius grow from 2 to 6 along the part:

```cpp
FilletOptions growing = top;
growing.radiusAt = [](vec3 p) { return 2 + p.x / 10; };
const Manifold tapered = Fillet(box, 0, growing);
```

Chamfer with two distances, 5 along the top and 2 down the sides:

```cpp
FilletOptions flat = top;
flat.distancesAt = [](const MeshEdge& e, vec3) {
  return e.normal[0].z > 0.5 ? vec2(5, 2) : vec2(2, 5);
};
const Manifold chamfered = Fillet(box, 0, flat);
```

Without `isChosen`, all edges that are at least 40 degrees sharp are rounded.
`isChamfer` cuts straight between the two lines that the ball touches.

### What it does not solve

- **Crowded corners.** If corners are closer together than the radius, a flap, a
  small spike or a ragged rim can be left. Compared to the exact shape on 243
  sets of edges of random solids, 162 were off by less than 5% of the fillet's
  volume, 46 by 5–15% and 23 by more.
- **A ball that does not fit.** Then the result is an invalid Manifold, not a
  part with holes. That was the case for the other 12.
- **Thin walls and gaps.** The ones that are thinner than the ball stay. For all
  edges at once, `MinkowskiSum` and `MinkowskiDifference` with a ball are exact.
- **Changing sizes at corners.** The radius stays the same close to a corner
  where edges meet.
- **Smooth surfaces.** The round faces are flat strips, as fine as `quality`
  says.
- **Speed.** A box with all edges takes about 12 ms, and each corner where the
  ball turns between more than two faces 20–30 ms more. Some parts with dozens
  of crowded corners take seconds. Manifold has no public function that sweeps a
  ball over an open surface, so this one joins a hull for each flat piece.

## Build

As a part of Manifold, off by default:

```sh
cmake -DMANIFOLD_FEATURES=ON ..
```

Or on its own, for a Manifold that is installed:

```sh
cmake -S features -B build -DCMAKE_PREFIX_PATH=<where Manifold is>
```

Then link `manifold::features`, after `find_package(manifold_features)` if it is
installed.

In a WASM build with this option, the module also has
`fillet(part, radius, options)`, with the same options. The types are in
[fillet.d.ts](wasm/fillet.d.ts). It makes `manifold.wasm` 173 KB larger, 73 KB
after gzip.

## Credit

The method comes from `fillets.py` of
[badcad](https://github.com/wrongbad/badcad), by Kyle Finn (MIT license, see
[fillet.cpp](src/fillet.cpp)).
