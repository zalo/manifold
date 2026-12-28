// Shows three of the known limits of RemoveOverlaps(). From the top folder:
//   g++ -O2 -std=c++17 -Iinclude -Ibuild/include handoff/limits.cpp -o
//   build/limits -Lbuild/src -lmanifold -Wl,-rpath,$PWD/build/src build/limits
//   [number of cubes]
#include <chrono>
#include <cstdio>
#include <cstdlib>

#include "manifold/manifold.h"
using namespace manifold;

// Puts closed solids into one mesh without a Boolean, so they can overlap.
Manifold Together(const std::vector<Manifold>& parts) {
  MeshGL64 all;
  all.numProp = 3;
  for (const Manifold& part : parts) {
    const MeshGL64 in = part.GetMeshGL64();
    const size_t first = all.NumVert();
    all.vertProperties.insert(all.vertProperties.end(),
                              in.vertProperties.begin(),
                              in.vertProperties.end());
    for (const auto v : in.triVerts) all.triVerts.push_back(first + v);
  }
  return Manifold(all);
}

int main(int argc, char** argv) {
  // Tiny parts can get lost, up to a radius of about 100 times the precision,
  // which is 1e-12 of the size for a MeshGL64.
  const Manifold box = Manifold::Cube(vec3(1.0));
  for (const double r : {1e-12, 1e-11, 1e-10, 1e-9}) {
    const Manifold ball = Manifold::Sphere(1, {16}).Scale(vec3(r));
    const Manifold in = Together(
        {box, box.Translate(vec3(0.5)), ball.Translate({2, 2.013, 2.027})});
    printf("ball with a radius of %g: %s\n", r,
           in.RemoveOverlaps().Decompose().size() == 2 ? "kept" : "lost");
  }

  // Slow and large where very many triangles meet in one place, since the
  // inside is made first and dropped later.
  const int num = argc > 1 ? atoi(argv[1]) : 35;
  std::vector<Manifold> cubes;
  for (int i = 0; i < num; ++i)
    cubes.push_back(
        Manifold::Cube(vec3(1.0), true).Rotate(0, 0, i * 90.0 / num));
  const Manifold in = Together(cubes);
  const auto start = std::chrono::steady_clock::now();
  const Manifold out = in.RemoveOverlaps();
  const std::chrono::duration<double> time =
      std::chrono::steady_clock::now() - start;
  printf("%d turned cubes: %zu triangles become %zu in %.2f s\n", num,
         in.NumTri(), out.NumTri(), time.count());
}
