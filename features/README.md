# Features

Functions that need only the public headers of Manifold, as a library above it.
So far there is one, `Loft()`.

## Loft

`Loft()` connects 2D profiles in space, like a wing through its sections. It
finds out itself which points become which ones, and `Sweep` makes the solid.

An "F" becomes an "S":

```cpp
#include "manifold/features/loft.h"
using namespace manifold;

const auto at = [](double z) {
  return mat3x4({1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, z});
};
const Polygons f = {{{0, 0}, {1, 0}, {1, 2}, {4, 2}, {4, 3},
                     {1, 3}, {1, 4}, {5, 4}, {5, 5}, {0, 5}}};
const Polygons s = {{{0, 0}, {5, 0}, {5, 3}, {1, 3}, {1, 4}, {5, 4},
                     {5, 5}, {0, 5}, {0, 2}, {4, 2}, {4, 1}, {0, 1}}};
const Manifold part = Loft({f, s}, {at(0), at(5)});
```

Only the pairs of points, to change them or to sweep them yourself:

```cpp
std::vector<Manifold> sweeps;
for (const LoftStep& step : MatchLoft(profiles, poses))
  sweeps.push_back(Manifold::Sweep(step.crossSections, step.path));
const Manifold same = Manifold::BatchBoolean(sweeps, OpType::Add);
```

If one profile has more parts than the other one, each part goes to all of those
that it becomes. A hole can also open to the side or end on the way.

### What it does not solve

- **There is no exact rule for a loft.** What it finds can change with small
  changes of the profiles.
- **Pairings that all cross.** Then it takes the one with the fewest crossings.
  The solid is valid and its ends are right, but its sides can have folds.
- **Thin walls that twist.** Where a square pipe becomes several ones that are
  turned, flat triangles can go through a wall or a gap. Of 960 random pipes
  that branch, 26 had extra holes for this reason.
- **Smooth sides.** Each step from one profile to the next has straight sides.
  For a curve, use more profiles.
- **Speed.** On one core, about 18 ms for two letters, and 40 ms for several
  pipes or rods. A few take almost a second. Most of that is the search for the
  pairs.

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
installed. There is no JS, Python, C or Rust binding for `Loft()` yet.
