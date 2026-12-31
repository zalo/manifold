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

#include "gtest/gtest.h"

using namespace manifold;

namespace {
// What a fillet of this radius cuts off an edge of 90 degrees, per length, with
// this many flat strips.
double Corner(double radius, int strips) {
  return radius * radius * (1 - strips * std::sin(kHalfPi / strips) / 2);
}

bool IsOutside(const MeshEdge& e) {
  return la::dot(la::cross(e.normal[0], e.normal[1]), e.end - e.start) > 0;
}

bool IsSharp(const MeshEdge& e) {
  return la::dot(e.normal[0], e.normal[1]) < 0.7;
}

void CheckSolid(const Manifold& m, int pieces = 1, int genus = 0) {
  ASSERT_EQ(m.Status(), Manifold::Error::NoError);
  EXPECT_EQ(m.Decompose().size(), pieces);
  EXPECT_EQ(m.Genus(), genus);
}
}  // namespace

TEST(Fillet, OneEdge) {
  const Manifold cube = Manifold::Cube({40, 30, 20});
  FilletOptions options;
  options.quality = {64};
  options.isChosen = [](const MeshEdge& e) {
    return e.start.y == 0 && e.end.y == 0 && e.start.z == 20 && e.end.z == 20;
  };
  const Manifold out = Fillet(cube, 3, options);
  CheckSolid(out);
  EXPECT_NEAR(out.Volume(), 24000 - 40 * Corner(3, 16), 1e-3);
  options.isChamfer = true;
  EXPECT_NEAR(Fillet(cube, 3, options).Volume(), 24000 - 40 * 4.5, 1e-3);

  // An inside edge is filled all the way, up to the faces where it ends.
  const Manifold step = cube + Manifold::Cube({10, 30, 40});
  options.isChamfer = false;
  options.isChosen = [](const MeshEdge& e) {
    return IsSharp(e) && !IsOutside(e);
  };
  const Manifold filled = Fillet(step, 3, options);
  EXPECT_NEAR(filled.Volume(), step.Volume() + 30 * Corner(3, 16), 1e-3);
  const vec3 slant(0.3, 1, 0.5);
  EXPECT_NEAR(Fillet(step.TrimByPlane(slant, 15), 3, options).Volume(),
              filled.TrimByPlane(slant, 15).Volume(), 1e-3);
}

TEST(Fillet, AllEdges) {
  const Manifold cube = Manifold::Cube({40, 30, 20});
  FilletOptions options;
  options.quality = {128};
  const Manifold out = Fillet(cube, 3, options);
  CheckSolid(out);
  // A box, six plates, twelve quarters of a cylinder and a ball.
  const double x = 34, y = 24, z = 14, r = 3;
  const double volume = x * y * z + 2 * r * (x * y + y * z + z * x) +
                        kPi * r * r * (x + y + z) + 4.0 / 3 * kPi * r * r * r;
  EXPECT_NEAR(out.Volume(), volume, 0.002 * (24000 - volume));
  EXPECT_LT(out.Volume(), volume);
}

// The whole edge between two shapes is one closed path.
TEST(Fillet, BetweenShapes) {
  const Manifold a = Manifold::Cylinder(40, 10, -1, {64}, true).AsOriginal();
  const Manifold b =
      Manifold::Cylinder(30, 6, -1, {64}).Rotate(0, 90).AsOriginal();
  const Manifold joint = a + b;
  FilletOptions options;
  options.quality = {64};
  options.isChosen = [](const MeshEdge& e) {
    return e.originalID[0] != e.originalID[1];
  };
  const Manifold out = Fillet(joint, 2, options);
  CheckSolid(out);
  // Growing and shrinking the joint by a finer ball adds 17.3 as well.
  EXPECT_NEAR(out.Volume() - joint.Volume(), 17.3, 0.1);
  // The new faces are one more original, and smooth to touch.
  const MeshGL64 mesh = out.GetMeshGL64();
  EXPECT_EQ(mesh.runOriginalID.size(), 3);
  int sharp = 0;
  options.isChosen = [&](const MeshEdge& e) {
    if (e.originalID[0] != e.originalID[1] && IsSharp(e)) ++sharp;
    return false;
  };
  EXPECT_EQ(Fillet(out, 1, options).NumTri(), out.NumTri());
  EXPECT_EQ(sharp, 0);

  // A seam where two shapes lie flush is flat, so there is nothing to do.
  const Manifold box = Manifold::Cube(vec3(10)).AsOriginal();
  options.isChosen = [&](const MeshEdge& e) {
    return e.originalID[0] != e.originalID[1];
  };
  const auto join = [&](vec3 size) {
    return box + Manifold::Cube(size).Translate({10, 0, 0}).AsOriginal();
  };
  EXPECT_EQ(Fillet(join(vec3(10)), 2, options).Volume(), 2000);
  const Manifold step = Fillet(join({10, 10, 5}), 2, options);
  CheckSolid(step);
  EXPECT_NEAR(step.Volume(), 1500 + 10 * Corner(2, 16), 1e-6);
}

// Inside edges first, and then the outside edges run round them.
TEST(Fillet, InsideAndOutsideMeet) {
  const Manifold part = Manifold::Cube({40, 30, 6}) +
                        Manifold::Cube({16, 12, 14}).Translate({12, 9, 0});
  FilletOptions options;
  options.quality = {64};
  options.isChosen = [](const MeshEdge& e) {
    const vec3 mid = (e.start + e.end) / 2.0;
    return IsSharp(e) && mid.z >= 6 && mid.x > 1 && mid.x < 39 && mid.y > 1 &&
           mid.y < 29;
  };
  const Manifold out = Fillet(part, 2, options);
  CheckSolid(out);
  // Four uprights, the rim, and the foot round the rounded uprights.
  const double k = Corner(2, 16);
  EXPECT_NEAR(out.Volume() - part.Volume(), -4 * 8 * k, 6);
}

// The ball turns round the corner of a wall, which is not the same as two
// fillets that end there.
TEST(Fillet, IsOpenedAndClosed) {
  const Manifold part =
      Manifold::Cube({20, 20, 5}) +
      Manifold::Cube({10, 10, 15}).Rotate(0, 0, 20).Translate({6, 4, 0});
  const Manifold ball = Manifold::Sphere(1.5, {48});
  FilletOptions options;
  options.quality = {48};
  for (const bool isOutside : {false, true}) {
    options.isChosen = [&](const MeshEdge& e) {
      return IsSharp(e) && IsOutside(e) == isOutside;
    };
    const Manifold out = Fillet(part, 1.5, options);
    const Manifold want =
        isOutside ? part.MinkowskiDifference(ball).MinkowskiSum(ball)
                  : part.MinkowskiSum(ball).MinkowskiDifference(ball);
    CheckSolid(out);
    EXPECT_NEAR((out - want).Volume() + (want - out).Volume(), 0,
                0.05 * std::abs(want.Volume() - part.Volume()));
  }
}

// Where solids meet at odd angles, nothing may stick out.
TEST(Fillet, OddCorners) {
  const Manifold part = Manifold::Cube(vec3(10), true).Rotate(45, 75, 0) +
                        Manifold::Cylinder(10, 4, -1, {48}, true)
                            .Rotate(90, 0, 0)
                            .Translate({7, 3, 4});
  const Manifold ball = Manifold::Sphere(1, {48});
  FilletOptions options;
  options.quality = {48};
  options.isChosen = [](const MeshEdge& e) {
    return IsSharp(e) && !IsOutside(e);
  };
  const Manifold out = Fillet(part, 1, options);
  const Manifold want = part.MinkowskiSum(ball).MinkowskiDifference(ball);
  CheckSolid(out);
  EXPECT_NEAR((out - want).Volume() + (want - out).Volume(), 0,
              0.05 * (want.Volume() - part.Volume()));
}

// In a corner that leans a lot the balls can lie behind the end of an edge.
TEST(Fillet, LeaningCorners) {
  const double r = 1.5;
  for (const std::vector<vec3>& points : {std::vector<vec3>{{-9.1, 12.7, 22.3},
                                                            {24.7, -3.9, 0},
                                                            {12.6, 21.6, 0},
                                                            {-20.4, -14.5, 0},
                                                            {-11.7, -22.1, 0}},
                                          std::vector<vec3>{{-1.6, -7.5, 11.8},
                                                            {17.2, 18.1, 0},
                                                            {4.2, 24.6, 0},
                                                            {4.7, -24.6, 0}}}) {
    const Manifold part = Manifold::Hull(points);
    FilletOptions options;
    options.quality = {48};
    options.minSharpAngle = 2;
    const Manifold out = Fillet(part, r, options);
    CheckSolid(out);
    const Manifold ball = Manifold::Sphere(r, {48});
    const Manifold want = part.MinkowskiDifference(ball).MinkowskiSum(ball);
    EXPECT_NEAR((out - want).Volume() + (want - out).Volume(), 0,
                0.02 * (part.Volume() - want.Volume()));
    // No slits or fins: nothing of it is much closer to the shrunk part than r.
    EXPECT_NEAR(out.SurfaceArea(), want.SurfaceArea(),
                0.002 * want.SurfaceArea());
  }
}

TEST(Fillet, ChangingRadius) {
  const Manifold box = Manifold::Cube({40, 30, 20});
  FilletOptions options;
  options.quality = {128};
  options.radiusAt = [](vec3 p) { return 2 + p.x * 6 / 40; };
  options.isChosen = [](const MeshEdge& e) {
    return e.start.y == 0 && e.end.y == 0 && e.start.z == 20 && e.end.z == 20;
  };
  const Manifold ramp = Fillet(box, 0, options);
  CheckSolid(ramp);
  EXPECT_NEAR(ramp.Volume(),
              24000 - 40 * Corner(1, 32) * (8 * 8 + 8 * 2 + 2 * 2) / 3, 1e-2);

  // The ball in a corner has the radius of that corner.
  const Manifold cube = Manifold::Cube(vec3(20));
  options = {};
  options.quality = {64};
  options.radiusAt = [](vec3 p) { return 2 + p.z / 10; };
  const Manifold out = Fillet(cube, 0, options);
  CheckSolid(out);
  options.radiusAt = nullptr;
  for (const double side : {-1, 1}) {
    const auto end = [&](const Manifold& m) {
      return m.TrimByPlane({0, 0, side}, side < 0 ? -1.99 : 16.01);
    };
    const Manifold a = end(out), b = end(Fillet(cube, 3 + side, options));
    EXPECT_NEAR((a - b).Volume() + (b - a).Volume(), 0, 0.01);
  }

  // The same everywhere is the same as one radius.
  const Manifold want = Fillet(cube, 3, options);
  options.radiusAt = [](vec3) { return 3; };
  const Manifold same = Fillet(cube, 0, options);
  EXPECT_NEAR(same.Volume(), want.Volume(), 1e-6);
  EXPECT_NEAR(same.SurfaceArea(), want.SurfaceArea(), 1e-6);
}

TEST(Fillet, TwoDistances) {
  FilletOptions options;
  options.quality = {128};
  double z = 20;  // the height of the edges to cut
  options.isChosen = [&](const MeshEdge& e) {
    const vec3 most = la::max(la::abs(e.start), la::abs(e.end));
    return e.start.z == z && e.end.z == z && IsSharp(e) &&
           la::maxelem(most) < 29;
  };
  // How far to cut level faces, and upright ones.
  vec2 size(5, 2), grow(0.0);
  options.distancesAt = [&](const MeshEdge& e, vec3 p) {
    const vec2 now = size + p.x * grow;
    return std::abs(e.normal[0].z) > 0.5 ? now : vec2(now.y, now.x);
  };
  const auto check = [&](const Manifold& part, double change, double within) {
    const Manifold out = Fillet(part, 0, options);
    CheckSolid(out, 1, part.Genus());
    EXPECT_NEAR(out.Volume() - part.Volume(), change, within);
    return out;
  };

  // One edge of a box. Then both distances grow, or only one, which twists the
  // new face.
  const Manifold box = Manifold::Cube({28, 60, 20});
  const Manifold out = check(box, -28 * 5, 1e-6);
  EXPECT_NEAR(out.TrimByPlane({0, 0, 1}, 19).BoundingBox().min.y, 2.5, 1e-6);
  grow = {5.0 / 28, 2.0 / 28};
  check(box, -28 * 5 * (1 + 2 + 4) / 3.0, 1e-6);
  grow = {0, 2.0 / 28};
  check(box, -28 * 5 * 1.5, 0.1);
  grow = {0, 0};

  // Around a post, its top, and a hole, either way.
  const Manifold post = Manifold::Cylinder(20, 10, -1, {256});
  const Manifold plate = Manifold::Cube({60, 60, 6}).Translate({-30, -30, -6});
  for (const vec2 now : {vec2(5, 2), vec2(2, 5)}) {
    size = now;
    const double ring = kPi * size.x * size.y, off = size.x / 3;
    z = 20;
    check(post, -ring * (10 - off), 0.001 * ring * 10);
    z = 0;
    check(plate + post, ring * (10 + off), 0.001 * ring * 10);
    check(plate - post.Translate({0, 0, -10}), -ring * (10 + off),
          0.001 * ring * 10);
  }

  // Inside and outside corners.
  size = {3, 1.5};
  const Manifold block = Manifold::Cube({20, 16, 14}).Translate({-10, -8, 0});
  check(plate + block, 72 * 2.25 + 4 * 1.5 * 9 / 3, 1e-6);
  z = 14;
  const Manifold ell = block - Manifold::Cube(vec3(20));
  check(ell, -(72 * 2.25 - (5 - 1) * 1.5 * 9 / 3), 1e-6);
}

TEST(Fillet, NothingToDo) {
  const Manifold cube = Manifold::Cube(vec3(10));
  EXPECT_EQ(Fillet(cube, 0).Status(), Manifold::Error::InvalidConstruction);
  EXPECT_EQ(Fillet(cube, -1).Status(), Manifold::Error::InvalidConstruction);
  EXPECT_TRUE(Fillet(Manifold(), 1).IsEmpty());
  for (const double bad : {0.0, -1.0, std::nan(""), HUGE_VAL}) {
    FilletOptions options;
    options.radiusAt = [bad](vec3 p) { return p.x > 5 ? bad : 1; };
    EXPECT_EQ(Fillet(cube, 1, options).Status(),
              Manifold::Error::InvalidConstruction);
    options = {};
    options.distancesAt = [bad](const MeshEdge&, vec3) { return vec2(1, bad); };
    EXPECT_EQ(Fillet(cube, 1, options).Status(),
              Manifold::Error::InvalidConstruction);
  }
  // Nothing is left.
  const Manifold none = Fillet(cube, 20);
  EXPECT_EQ(none.Status(), Manifold::Error::NoError);
  EXPECT_TRUE(none.IsEmpty());
  // Nothing to round.
  EXPECT_EQ(Fillet(Manifold::Sphere(5, {64}), 1).NumTri(),
            Manifold::Sphere(5, {64}).NumTri());
}
