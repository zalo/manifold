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
//
// The method is the one of badcad's fillets.py, and so is the order of the
// functions here: https://github.com/wrongbad/badcad
//
// MIT License, Copyright (c) 2023 Kyle Finn
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

#include "manifold/features/fillet.h"

#include <algorithm>
#include <array>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <tuple>
#include <utility>

/**
 * A ball rolls along the edge and touches the faces on both sides. Where it
 * goes from one flat facet of the mesh to the next, there is a slice: an arc
 * from one contact to the other. The slices make a tool, which is cut off an
 * outside edge or added to an inside edge. For a chamfer, a slice goes straight
 * from one contact to the other.
 */

namespace manifold {
namespace {

// These only keep rounding errors away, in units of the radius. The shape does
// not depend on them.
constexpr double kRound = 1e-6;     // closer than this is the same place
constexpr double kFine = 1e-4;      // nobody sees anything smaller
constexpr size_t kMostLines = 400;  // on crumpled faces it takes too long
constexpr double kOverlap = .004;   // how far a tool goes on past the faces
constexpr double kParallelEnd = 1e-3;
constexpr double kFlat = 0.98;   // where a fillet is hardly there
constexpr double kMostGrow = 2;  // of a ball that clips tools
constexpr double kReach = 10;  // how far it goes on past an end, before the cut
constexpr double kParallel = 1 - 1e-10;
constexpr int kMostRounds = 4;
constexpr double kSteady = 3;     // most that a corner takes of its edges
constexpr double kUneven = .1;    // of the size: how deep a fold may be
constexpr double kThin = 1e-4;    // depth of a sheet
constexpr double kSliver = 1e-9;  // too thin for a normal of its own
constexpr double kInf = std::numeric_limits<double>::infinity();

int Next(int h) { return h % 3 == 2 ? h - 2 : h + 1; }
int Prev(int h) { return h % 3 == 0 ? h + 2 : h - 1; }

vec3 Unit(vec3 v) { return v / std::max(la::length(v), 1e-300); }

double Angle(double cosine) { return math::acos(la::clamp(cosine, -1.0, 1.0)); }

vec3 Slerp(vec3 a, vec3 b, double t) {
  const double w = Angle(la::dot(a, b));
  return w < kRound ? a
                    : (math::sin((1 - t) * w) * a + math::sin(t * w) * b) /
                          math::sin(w);
}

// How far along the line from a to a + d is nearest to x, from 0 to 1.
double Along(vec3 a, vec3 d, vec3 x) {
  return la::clamp(la::dot(x - a, d) / std::max(la::dot(d, d), 1e-300), 0.0,
                   1.0);
}

vec3 NearestInTriangle(const mat3& tri, vec3 x) {
  const vec3 normal = la::cross(tri[1] - tri[0], tri[2] - tri[0]);
  vec3 nearest = x - la::dot(x - tri[0], normal) /
                         std::max(la::dot(normal, normal), 1e-300) * normal;
  double least = kInf;
  bool isInside = la::dot(normal, normal) > 0;
  for (const int i : {0, 1, 2})
    isInside &=
        la::dot(la::cross(tri[(i + 1) % 3] - tri[i], x - tri[i]), normal) >= 0;
  for (const int i : {0, 1, 2}) {
    if (isInside) break;
    const vec3 d = tri[(i + 1) % 3] - tri[i];
    const vec3 p = tri[i] + Along(tri[i], d, x) * d;
    if (la::length(p - x) >= least) continue;
    least = la::length(p - x);
    nearest = p;
  }
  return nearest;
}

// The shortest vector whose products with up to four rows are nearest to b.
// Directions in which the rows hardly differ are left alone.
vec3 LeastSquares(const vec3* rows, const double* b, int n, double rcond) {
  vec4 col[3] = {vec4(0.0), vec4(0.0), vec4(0.0)};
  vec4 rhs(0.0);
  for (int i = 0; i < n; ++i) {
    for (const int j : {0, 1, 2}) col[j][i] = rows[i][j];
    rhs[i] = b[i];
  }
  // One-sided Jacobi rotations make the columns orthogonal.
  mat3 v = la::identity;
  for (int sweep = 0; sweep < 30; ++sweep) {
    bool isDone = true;
    for (const int p : {0, 1, 2}) {
      const int q = (p + 1) % 3;
      const double pq = la::dot(col[p], col[q]);
      const double pp = la::dot(col[p], col[p]), qq = la::dot(col[q], col[q]);
      if (std::abs(pq) <= 1e-16 * std::sqrt(pp * qq) || pq == 0) continue;
      isDone = false;
      const double zeta = (qq - pp) / (2 * pq);
      const double t =
          (zeta < 0 ? -1 : 1) / (std::abs(zeta) + std::sqrt(1 + zeta * zeta));
      const double c = 1 / std::sqrt(1 + t * t), s = c * t;
      const vec4 old = col[p];
      col[p] = c * old - s * col[q];
      col[q] = s * old + c * col[q];
      const vec3 oldV = v[p];
      v[p] = c * oldV - s * v[q];
      v[q] = s * oldV + c * v[q];
    }
    if (isDone) break;
  }
  double most = 0;
  for (const vec4& c : col) most = std::max(most, la::length(c));
  vec3 x(0.0);
  for (const int j : {0, 1, 2}) {
    if (la::length(col[j]) <= rcond * most) continue;
    x += la::dot(col[j], rhs) / la::dot(col[j], col[j]) * v[j];
  }
  return x;
}

// The nearest list that never goes down.
void MakeOrdered(std::vector<double>& values) {
  std::vector<std::pair<double, int>> blocks;
  for (const double v : values) {
    blocks.push_back({v, 1});
    while (blocks.size() > 1 &&
           blocks[blocks.size() - 2].first > blocks.back().first) {
      const auto [b, q] = blocks.back();
      blocks.pop_back();
      const auto [a, p] = blocks.back();
      blocks.back() = {(a * p + b * q) / (p + q), p + q};
    }
  }
  size_t i = 0;
  for (const auto& [v, count] : blocks)
    for (int k = 0; k < count; ++k) values[i++] = v;
}

// The facet that a contact is in, or the two whose crease it is on. None where
// the face has ended.
struct Contact {
  int count = 0;
  int facet[2] = {-1, -1};

  bool Has(int f) const {
    return (count > 0 && facet[0] == f) || (count > 1 && facet[1] == f);
  }
  bool operator==(const Contact& other) const {
    return count == other.count && facet[0] == other.facet[0] &&
           facet[1] == other.facet[1];
  }
  bool Shares(const Contact& other) const {
    return (count == 0 && other.count == 0) || other.Has(facet[0]) ||
           other.Has(facet[1]);
  }
};

struct Slice {
  vec3 p, tan;  // a place on the edge, and the way that the edge goes there
  vec3 c;       // the center of the ball
  double r;     // its radius
  vec3 at[2];   // its contacts with the faces on the left and on the right
  vec3 out[2];  // without a ball: the ways out of the faces there
  double along[2] = {0, 0};     // how far they are from the edge, on the face
  bool isOn[2] = {true, true};  // or past the end of the face
  Contact contact[2];
  double bulge = 0;       // how far the faces go beyond a straight line
  std::vector<vec3> arc;  // from one contact to the other
  vec3 way = vec3(0.0);   // where the ball goes next
};

std::vector<Slice> Backwards(std::vector<Slice> slices) {
  std::reverse(slices.begin(), slices.end());
  for (Slice& s : slices) {
    s.tan = -s.tan;
    std::swap(s.at[0], s.at[1]);
    std::reverse(s.arc.begin(), s.arc.end());
  }
  return slices;
}

// How far the ball has come at each slice.
std::vector<double> Lengths(const std::vector<Slice>& slices) {
  std::vector<double> lengths = {0};
  for (size_t i = 1; i < slices.size(); ++i)
    lengths.push_back(lengths.back() +
                      la::length(slices[i].c - slices[i - 1].c));
  return lengths;
}

// The slice that far on, or before the first one, and the way that the ball
// goes there.
Slice AtLength(const std::vector<Slice>& slices, double x) {
  Slice s = slices[0];
  if (x <= 0) {
    for (vec3* v : {&s.c, &s.at[0], &s.at[1]}) *v += x * s.tan;
    for (vec3& v : s.arc) v += x * s.tan;
    s.way = s.tan;
    return s;
  }
  const std::vector<double> lengths = Lengths(slices);
  const int j =
      la::clamp(int(std::lower_bound(lengths.begin(), lengths.end(), x) -
                    lengths.begin()),
                1, int(lengths.size()) - 1);
  s = slices[j - 1];
  const Slice& t = slices[j];
  const double u =
      (x - lengths[j - 1]) / std::max(lengths[j] - lengths[j - 1], 1e-300);
  const vec3 c = s.c;
  s.p = la::lerp(s.p, t.p, u);
  s.c = la::lerp(s.c, t.c, u);
  s.r += (t.r - s.r) * u;
  for (const int i : {0, 1}) s.at[i] = la::lerp(s.at[i], t.at[i], u);
  if (s.arc.size() != t.arc.size()) s.arc.clear();
  for (size_t i = 0; i < s.arc.size(); ++i)
    s.arc[i] = la::lerp(s.arc[i], t.arc[i], u);
  s.bulge = std::max(s.bulge, t.bulge);
  s.way = Unit(t.c - c);
  return s;
}

// How far three points are from a straight line, if the middle one is at t.
double OffLine(const vec3 (&a)[3], const vec3 (&b)[3], const vec3 (&c)[3],
               double t) {
  double off = 0;
  for (const int i : {0, 1, 2})
    off = std::max(off, la::maxelem(la::abs(la::lerp(a[i], c[i], t) - b[i])));
  return off;
}

double SignedVolume(const std::vector<vec3>& verts,
                    const std::vector<ivec3>& tris) {
  double volume = 0;
  for (const ivec3& t : tris)
    volume +=
        la::dot(verts[t[0]] - verts[0],
                la::cross(verts[t[1]] - verts[0], verts[t[2]] - verts[0]));
  return volume / 6;
}

Manifold ClosedMesh(const std::vector<vec3>& verts,
                    const std::vector<ivec3>& tris) {
  MeshGL64 mesh;
  mesh.numProp = 3;
  for (const vec3& v : verts)
    for (const int i : {0, 1, 2}) mesh.vertProperties.push_back(v[i]);
  const bool isInverted = SignedVolume(verts, tris) < 0;
  for (const ivec3& t : tris)
    for (const int i : {0, 1, 2})
      mesh.triVerts.push_back(t[isInverted ? 2 - i : i]);
  return Manifold(mesh);
}

template <typename T>
void Append(std::vector<T>& to, const std::vector<T>& from) {
  for (const T& x : from) to.push_back(x);
}

// The radius twice, or the distances on the left and right of an edge.
bool IsSize(vec2 size) {
  return size.x > 0 && size.y > 0 && std::isfinite(size.x + size.y);
}

struct Choices {
  double radius;  // the largest there is, and only a unit where it changes
  double sharp;   // the cosine of the least angle of an edge
  double uneven;  // folds within a face that are no deeper do not count
  int segments;   // of a full circle
  bool isChamfer;
  bool hasDistances;  // and no ball
  // By a halfedge of the part and a point of it, if not the same everywhere.
  std::function<vec2(int, vec3)> sizeAt;
};

// Joins numbers from 0 to n - 1 into groups.
class Groups {
 public:
  explicit Groups(size_t n) : up_(n) { std::iota(up_.begin(), up_.end(), 0); }

  int Find(int i) {
    while (up_[i] != i) i = up_[i] = up_[up_[i]];
    return i;
  }
  void Join(int i, int j) {
    i = Find(i);
    j = Find(j);
    up_[std::max(i, j)] = std::min(i, j);
  }

 private:
  std::vector<int> up_;
};

// The triangles of a manifold, which share their verts. Side i of triangle t is
// halfedge 3 * t + i.
struct Surface {
  MeshGL64 mesh;
  std::vector<vec3> verts;
  std::vector<int> start, twin;  // of each halfedge
  std::vector<vec3> normal;      // of each triangle
  std::vector<int> run;          // of each triangle, in the mesh

  explicit Surface(const Manifold& part);

  size_t NumTri() const { return start.size() / 3; }
  int End(int h) const { return start[Next(h)]; }
  bool IsForward(int h) const { return start[h] < End(h); }
  mat3 Tri(int t) const {
    return mat3(verts[start[3 * t]], verts[start[3 * t + 1]],
                verts[start[3 * t + 2]]);
  }
  int OriginalID(int t) const { return mesh.runOriginalID[run[t]]; }
  MeshEdge Edge(int h) const {
    const int t = h / 3, u = twin[h] / 3;
    return {verts[start[h]],
            verts[End(h)],
            {normal[t], normal[u]},
            {OriginalID(t), OriginalID(u)}};
  }
  std::vector<int> Shells() const;
  std::pair<int, int> Shape() const;
};

Surface::Surface(const Manifold& part)
    : mesh(part.GetMeshGL64()),
      twin(mesh.triVerts.size(), -1),
      normal(mesh.NumTri()),
      run(mesh.NumTri()) {
  std::vector<int> index(mesh.NumVert());
  std::iota(index.begin(), index.end(), 0);
  for (size_t i = 0; i < mesh.mergeFromVert.size(); ++i)
    index[mesh.mergeFromVert[i]] = mesh.mergeToVert[i];
  // Leave out the merged ones, but keep the order.
  std::vector<int> newVert(index.size(), -1);
  for (size_t v = 0; v < index.size(); ++v) {
    if (index[v] != static_cast<int>(v)) continue;
    newVert[v] = verts.size();
    verts.push_back(mesh.GetVertPos(v));
  }
  for (const auto v : mesh.triVerts) start.push_back(newVert[index[v]]);
  std::vector<std::array<int, 3>> sides;
  for (int h = 0; h < static_cast<int>(start.size()); ++h)
    sides.push_back({std::min(start[h], End(h)), std::max(start[h], End(h)),
                     IsForward(h) ? h : ~h});
  std::sort(sides.begin(), sides.end());
  // The backward ones come first, and as many forward ones after them.
  for (size_t i = 0, j = 0; i < sides.size(); i = j) {
    while (j < sides.size() && sides[j][0] == sides[i][0] &&
           sides[j][1] == sides[i][1])
      ++j;
    for (size_t k = 0; k < (j - i) / 2; ++k) {
      const int a = ~sides[i + k][2], b = sides[j - 1 - k][2];
      twin[a] = b;
      twin[b] = a;
    }
  }
  for (size_t i = 0; i + 1 < mesh.runIndex.size(); ++i)
    for (size_t t = mesh.runIndex[i] / 3; t < mesh.runIndex[i + 1] / 3; ++t)
      run[t] = i;
  // A sliver has the normal of the triangle on its longest side.
  std::vector<int> next(NumTri(), -1);
  for (size_t t = 0; t < NumTri(); ++t) {
    const mat3 p = Tri(t);
    const vec3 cross = la::cross(p[1] - p[0], p[2] - p[0]);
    normal[t] = Unit(cross);
    double longest = 0;
    int side = 0;
    for (const int i : {0, 1, 2}) {
      const double length = la::length(p[(i + 1) % 3] - p[i]);
      if (length <= longest) continue;
      longest = length;
      side = i;
    }
    if (la::length(cross) < kSliver * longest * longest)
      next[t] = twin[3 * t + side] / 3;
  }
  for (size_t t = 0; t < NumTri(); ++t) {
    int u = t;
    for (int i = 0; i < 10 && next[u] >= 0; ++i) u = next[u];
    normal[t] = normal[u];
  }
}

// The closed surface that each vert is in.
std::vector<int> Surface::Shells() const {
  Groups groups(verts.size());
  for (size_t h = 0; h < start.size(); ++h) groups.Join(start[h], End(h));
  std::vector<int> shell(verts.size());
  for (size_t v = 0; v < shell.size(); ++v) shell[v] = groups.Find(v);
  return shell;
}

// The number of closed surfaces, and of tunnels through them.
std::pair<int, int> Surface::Shape() const {
  const std::vector<int> shell = Shells();
  int count = 0;
  for (size_t v = 0; v < shell.size(); ++v)
    count += shell[v] == static_cast<int>(v);
  const int chi =
      static_cast<int>(verts.size()) - static_cast<int>(NumTri()) / 2;
  return {count, count - chi / 2};
}

// The triangles of a part, their neighbors, and which edges end a face: its
// walls.
class Net {
 public:
  // The faces from one wall at a vert to the next.
  struct Sector {
    int first, last;
    std::vector<int> tris;
  };

  Net(const Surface& surface, const std::vector<int>& source,
      const Choices& choices);

  vec3 Pos(int vert) const { return surface.verts[vert]; }
  int Start(int h) const { return surface.start[h]; }
  int End(int h) const { return surface.End(h); }
  int Twin(int h) const { return surface.twin[h]; }
  vec3 Dir(int h) const { return Unit(Pos(End(h)) - Pos(Start(h))); }
  mat3 Tri(int t) const { return surface.Tri(t); }
  size_t NumHalfedge() const { return surface.start.size(); }
  std::vector<int> At(int v) const;
  std::vector<int> WallsAt(int v) const;
  std::vector<std::pair<double, double>> Blocked(int h, double reach) const;
  std::optional<std::array<int, 2>> Smooth(int v) const;
  std::vector<Sector> Sectors(int v) const;
  std::vector<std::pair<std::vector<int>, bool>> Paths() const;
  std::vector<int> Route(int f, int g) const;
  std::pair<const int*, const int*> Shared(int f, int g) const;
  bool Same(int f, int g) const {
    return f == g || la::dot(normal[f], normal[g]) > kParallel;
  }
  bool Linked(const Contact& x, const Contact& y) const;
  bool EndsAt(int h, const std::array<int, 2>& verts) const {
    for (const int v : verts)
      for (const int w : wallEnds[h])
        if (v >= 0 && v == w) return true;
    return false;
  }

  const Surface& surface;
  // The halfedge of the first part that each chosen one comes from, or -1.
  const std::vector<int> source;
  // How far along each halfedge the ball lies that is in the corner before it.
  std::vector<double> reach;
  // The radius that does not change near its start, and how far, or 0.
  std::vector<vec2> steady;
  const double radius, cosSharp;
  std::vector<int> facet;                                 // of each triangle
  std::vector<vec3> n;                                    // of each triangle
  std::vector<vec3> normal, point;                        // of each facet
  std::vector<char> chosen, sharp, wall, crease, convex;  // of each halfedge
  std::vector<std::array<int, 2>> wallEnds;

 private:
  double Depth(int h) const;
  void FollowCreases();
  void FindEnds();

  std::vector<int> vertHalfedge_;
  std::vector<int> trisByFacet_, firstTri_;     // the triangles of each facet
  std::vector<int> sharedEdges_, firstShared_;  // halfedges by facet and twin
  std::vector<int> rims_, firstRim_;  // those that end a facet, by facet
  std::vector<std::vector<int>> nextTo_;
};

// Sorts items by a key from 0 to n - 1, and gives where each key starts.
template <typename F>
std::vector<int> GroupBy(std::vector<int>& items, size_t n, F key) {
  std::vector<int> first(n + 1, 0);
  for (const int i : items) ++first[key(i) + 1];
  std::partial_sum(first.begin(), first.end(), first.begin());
  std::vector<int> next(first.begin(), first.end() - 1), sorted(items.size());
  for (const int i : items) sorted[next[key(i)]++] = i;
  items = std::move(sorted);
  return first;
}

Net::Net(const Surface& surface, const std::vector<int>& source,
         const Choices& choices)
    : surface(surface),
      source(source),
      reach(source.size(), 0),
      steady(source.size(), vec2(0.0)),
      radius(choices.radius),
      cosSharp(choices.sharp) {
  const double r = radius;
  const int numTri = surface.NumTri(), numHalfedge = 3 * numTri;
  const std::vector<int>& run = surface.run;

  // A flat facet is all that lies in the plane of its largest triangle. So it
  // has one normal, and its slivers do not count.
  std::vector<double> area(numTri), size, longest;
  std::vector<int> order(numTri);
  for (int t = 0; t < numTri; ++t) {
    const mat3 p = Tri(t);
    area[t] = la::length(la::cross(p[1] - p[0], p[2] - p[0]));
    order[t] = t;
  }
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return area[a] != area[b] ? area[a] > area[b] : a < b;
  });
  facet.resize(numTri, -1);
  n.resize(numTri);
  for (const int seed : order) {
    if (facet[seed] >= 0) continue;
    const int f = normal.size();
    facet[seed] = f;
    normal.push_back(surface.normal[seed]);
    point.push_back(Pos(Start(3 * seed)));
    size.push_back(0);
    longest.push_back(0);
    std::vector<int> todo = {seed};
    while (!todo.empty()) {
      const int t = todo.back();
      todo.pop_back();
      n[t] = normal[f];
      size[f] += area[t];
      for (int h = 3 * t; h < 3 * t + 3; ++h) {
        longest[f] =
            std::max(longest[f], la::length(Pos(End(h)) - Pos(Start(h))));
        const int u = Twin(h) / 3;
        if (facet[u] >= 0 || run[u] != run[t] ||
            la::dot(surface.normal[u], normal[f]) < 0)
          continue;
        const mat3 p = Tri(u);
        double off = 0;
        for (const int i : {0, 1, 2})
          off = std::max(off, std::abs(la::dot(p[i] - point[f], normal[f])));
        if (off > kFine * r) continue;
        facet[u] = f;
        todo.push_back(u);
      }
    }
  }
  const int numFacet = normal.size();
  trisByFacet_.resize(numTri);
  std::iota(trisByFacet_.begin(), trisByFacet_.end(), 0);
  firstTri_ = GroupBy(trisByFacet_, numFacet, [&](int t) { return facet[t]; });
  for (int h = 0; h < numHalfedge; ++h)
    if (facet[h / 3] != facet[Twin(h) / 3]) sharedEdges_.push_back(h);
  GroupBy(sharedEdges_, numFacet, [&](int h) { return facet[Twin(h) / 3]; });
  firstShared_ =
      GroupBy(sharedEdges_, numFacet, [&](int h) { return facet[h / 3]; });

  // Sharp bends are walls, but a shallow fold inside one face is only uneven. A
  // slim facet is only a fold on its long sides. It ends at its short sides,
  // and those can be edges.
  std::vector<char> isShallow(numHalfedge, false);
  chosen.resize(numHalfedge);
  sharp.resize(numHalfedge);
  wall.resize(numHalfedge);
  crease.resize(numHalfedge);
  convex.resize(numHalfedge);
  const auto isSame = [&](int h) { return run[h / 3] == run[Twin(h) / 3]; };
  for (int h = 0; h < numHalfedge; ++h) {
    const int f = facet[h / 3];
    if (f != facet[Twin(h) / 3] && isSame(h) &&
        size[f] / std::max(longest[f], 1e-300) < choices.uneven)
      isShallow[h] = Depth(h) < choices.uneven;
  }
  // A crease inside one face that is no deeper than that at the smallest r from
  // it does not count either.
  const double flat = std::sqrt(1 - kUneven * kUneven);
  for (int h = 0; h < numHalfedge; ++h) {
    const int twin = Twin(h);
    const double level = la::dot(n[h / 3], n[twin / 3]);
    const bool isFold = isSame(h) && (isShallow[h] || isShallow[twin]);
    chosen[h] = source[h] >= 0;
    sharp[h] = level < cosSharp;
    wall[h] = (sharp[h] && !isFold) || chosen[h];
    crease[h] = level < (isSame(h) ? flat : kParallel) && !isFold;
    const vec3 inward = la::cross(n[twin / 3], Pos(Start(h)) - Pos(End(h)));
    convex[h] = la::dot(n[h / 3], inward) < 0;
  }
  vertHalfedge_.resize(surface.verts.size());
  for (int h = 0; h < numHalfedge; ++h) vertHalfedge_[Start(h)] = h;
  FollowCreases();
  FindEnds();

  for (int h = 0; h < numHalfedge; ++h)
    if (facet[h / 3] != facet[Twin(h) / 3] || wall[h]) rims_.push_back(h);
  firstRim_ = GroupBy(rims_, numFacet, [&](int h) { return facet[h / 3]; });
  nextTo_.resize(numFacet);
  for (size_t i = 0; i < sharedEdges_.size();) {
    const int f = facet[sharedEdges_[i] / 3];
    const int g = facet[Twin(sharedEdges_[i]) / 3];
    bool isOpen = false;
    for (; i < sharedEdges_.size() && facet[sharedEdges_[i] / 3] == f &&
           facet[Twin(sharedEdges_[i]) / 3] == g;
         ++i)
      isOpen |= !wall[sharedEdges_[i]];
    if (isOpen) nextTo_[f].push_back(g);
  }
}

// How far the facet of a halfedge goes away from that edge.
double Net::Depth(int h) const {
  const vec3 at = Pos(Start(h)), along = Dir(h);
  double depth = 0;
  const int f = facet[h / 3];
  for (int i = firstTri_[f]; i < firstTri_[f + 1]; ++i)
    for (const int j : {0, 1, 2})
      depth = std::max(
          depth, la::length(la::cross(Pos(Start(3 * trisByFacet_[i] + j)) - at,
                                      along)));
  return depth;
}

std::vector<int> Net::At(int v) const {
  std::vector<int> all;
  int h = vertHalfedge_[v];
  do {
    h = Next(Twin(h));
    all.push_back(h);
  } while (h != vertHalfedge_[v]);
  return all;
}

std::vector<int> Net::WallsAt(int v) const {
  std::vector<int> all;
  for (const int h : At(v))
    if (wall[h]) all.push_back(h);
  return all;
}

// Where along edge h the face beside it has more than its own flat facet within
// that reach.
std::vector<std::pair<double, double>> Net::Blocked(int h, double reach) const {
  std::vector<std::pair<double, double>> out;
  const int f = facet[h / 3];
  const vec3 at = Pos(Start(h)), d = Dir(h), inward = la::cross(n[h / 3], d);
  const double low = kRound * radius;
  for (int i = firstRim_[f]; i < firstRim_[f + 1]; ++i) {
    const vec3 a = Pos(Start(rims_[i])) - at, b = Pos(End(rims_[i])) - at;
    // The part of each rim that is that near to the edge, but not on the line
    // of the edge itself.
    const double y0 = la::dot(a, inward), y1 = la::dot(b, inward);
    if (std::max(y0, y1) <= low || std::min(y0, y1) >= reach) continue;
    double t0 = 0, t1 = 1;
    if (y0 != y1) {
      t0 = la::clamp((low - y0) / (y1 - y0), 0.0, 1.0);
      t1 = la::clamp((reach - y0) / (y1 - y0), 0.0, 1.0);
    }
    const double x0 = la::dot(a, d), x1 = la::dot(b, d);
    const double u = la::lerp(x0, x1, t0), w = la::lerp(x0, x1, t1);
    out.push_back({std::min(u, w), std::max(u, w)});
  }
  return out;
}

// Where the chosen edges turn a corner, a shallow crease that runs into it ends
// a face too.
void Net::FollowCreases() {
  std::set<int> todo;
  for (size_t h = 0; h < chosen.size(); ++h)
    if (chosen[h] && !Smooth(Start(h))) todo.insert(Start(h));
  for (const int v : todo) {
    for (int h : At(v)) {
      if (wall[h] || !crease[h]) continue;
      while (true) {  // for as long as it goes on
        wall[h] = wall[Twin(h)] = true;
        const vec3 d = Dir(h);
        int next = -1;
        bool isAtEdge = false;
        for (const int x : At(End(h))) {
          isAtEdge |= chosen[x];
          if (next < 0 && crease[x] && !wall[x] &&
              la::dot(Dir(x), d) > cosSharp)
            next = x;
        }
        if (next < 0 || isAtEdge) break;
        h = next;
      }
    }
  }
}

// Which verts each wall runs to.
void Net::FindEnds() {
  wallEnds.resize(wall.size(), {-1, -1});
  std::vector<char> isDone(wall.size(), false);
  for (size_t first = 0; first < wall.size(); ++first) {
    if (!wall[first] || isDone[first]) continue;
    const int back = Twin(first);
    std::vector<int> run = {static_cast<int>(first), back};
    isDone[first] = isDone[back] = true;
    std::array<int, 2> ends = {-1, -1};
    for (const int i : {0, 1}) {
      int h = run[i];
      while (true) {
        const int v = End(h);
        const auto pair = Smooth(v);
        if (!pair) {
          ends[i] = v;
          break;
        }
        h = (*pair)[(*pair)[0] == Twin(h)];
        if (isDone[h]) break;
        run.push_back(h);
        run.push_back(Twin(h));
        isDone[h] = isDone[Twin(h)] = true;
      }
    }
    for (const int h : run) wallEnds[h] = ends;
  }
}

// The two walls at v, if they go on as one.
std::optional<std::array<int, 2>> Net::Smooth(int v) const {
  const std::vector<int> w = WallsAt(v);
  if (w.size() != 2 || chosen[w[0]] != chosen[w[1]] ||
      convex[w[0]] != convex[w[1]])
    return std::nullopt;
  if (-la::dot(Dir(w[0]), Dir(w[1])) <= cosSharp) return std::nullopt;
  return {{w[0], w[1]}};
}

// The faces round a vert in order.
std::vector<Net::Sector> Net::Sectors(int v) const {
  std::vector<Sector> out;
  const std::vector<int> walls = WallsAt(v);
  if (walls.empty()) return out;
  int x = walls[0];
  do {
    Sector s;
    s.first = x;
    do {
      s.tris.push_back(x / 3);
      x = Twin(Prev(x));  // over the side that comes back to v
    } while (!wall[x]);
    s.last = x;
    out.push_back(s);
  } while (x != walls[0]);
  return out;
}

// The chosen edges, joined where they go on as one, and whether they are
// closed.
std::vector<std::pair<std::vector<int>, bool>> Net::Paths() const {
  std::vector<std::pair<std::vector<int>, bool>> out;
  std::vector<char> isUsed(chosen.size(), false);
  const auto follow = [&](int h) {
    std::vector<int> path = {h};
    while (true) {
      const auto pair = Smooth(End(path.back()));
      if (!pair) return std::make_pair(path, false);
      h = (*pair)[(*pair)[0] == Twin(path.back())];
      if (h == path[0]) return std::make_pair(path, true);
      path.push_back(h);
    }
  };
  for (size_t h = 0; h < chosen.size(); ++h) {
    if (!chosen[h] || isUsed[h]) continue;
    auto path = follow(h);
    if (!path.second) path = follow(Twin(path.first.back()));
    for (const int x : path.first) isUsed[x] = isUsed[Twin(x)] = true;
    out.push_back(path);
  }
  return out;
}

// The facets on the shortest way from f to g within the face. Two that only
// share a vert have others between.
std::vector<int> Net::Route(int f, int g) const {
  std::map<int, int> came = {{f, -1}};
  std::vector<int> todo = {f};
  for (size_t i = 0; i < todo.size() && !came.count(g); ++i)
    for (const int b : nextTo_[todo[i]])
      if (came.insert({b, todo[i]}).second) todo.push_back(b);
  std::vector<int> out;
  if (!came.count(g)) return out;
  for (int x = g; x >= 0; x = came[x]) out.push_back(x);
  std::reverse(out.begin(), out.end());
  return out;
}

// The halfedges of facet f that are shared with facet g.
std::pair<const int*, const int*> Net::Shared(int f, int g) const {
  const int* begin = sharedEdges_.data() + firstShared_[f];
  const int* end = sharedEdges_.data() + firstShared_[f + 1];
  const auto other = [&](int h) { return facet[Twin(h) / 3]; };
  const int* a = std::lower_bound(
      begin, end, g, [&](int h, int value) { return other(h) < value; });
  const int* b = a;
  while (b < end && other(*b) == g) ++b;
  return {a, b};
}

// Whether nothing was missed between two contacts.
bool Net::Linked(const Contact& x, const Contact& y) const {
  if (x.count == 0 || y.count == 0) return true;
  for (int i = 0; i < x.count; ++i) {
    for (int j = 0; j < y.count; ++j) {
      const int a = x.facet[i], b = y.facet[j];
      if (Same(a, b)) return true;
      const auto shared = Shared(a, b);
      if (shared.first < shared.second) return true;
    }
  }
  return false;
}

struct Near {
  double distance;
  vec3 dir, at;
  double along;
};

// The line through the face on one side of the edge, square to the edge.
class Side {
 public:
  Side(const Net& net, int h, vec3 p, vec3 across)
      : net_(net), across_(across), points_({p}), next_(h) {}

  // Goes on until the line is that long, or ends. False if it lost the face.
  bool Reach(double to) {
    while (!isDone && length < to) {
      if (!Step()) return false;
    }
    line_ = points_;
    Measure();
    return true;
  }

  // The same, until it is that far from the line of the edge.
  bool ReachFrom(vec3 edge, double distance) {
    while (!isDone &&
           la::length(la::cross(points_.back() - points_[0], edge)) < distance)
      if (!Step()) return false;
    return Reach(0);
  }

  // The first place that is that far from the line of the edge, or the end. The
  // direction is the one of the line there.
  Near AtDistance(vec3 edge, double distance) const {
    const auto flat = [&](vec3 v) { return v - la::dot(v, edge) * edge; };
    size_t i = 0;
    while (i + 2 < line_.size() &&
           la::length(flat(line_[i + 1] - line_[0])) < distance)
      ++i;
    const vec3 dir = line_[i + 1] - line_[i];
    const vec3 a = flat(line_[i] - line_[0]), d = flat(dir);
    const double dd = la::dot(d, d), ad = la::dot(a, d);
    const double root = std::sqrt(
        std::max(0.0, ad * ad + dd * (distance * distance - la::dot(a, a))));
    const double u = std::min((root - ad) / std::max(dd, 1e-300), 1.0);
    return {distance, dir, line_[i] + u * dir,
            la::lerp(before_[i], before_[i + 1], u)};
  }

  // Past the end of the face, straight on.
  void GoOn(double to) {
    int k = points_.size() - 1;
    while (k > 1 &&
           la::length(points_.back() - points_[k - 1]) < kFine * net_.radius)
      --k;
    line_ = points_;
    line_.push_back(points_.back() +
                    to * Unit(points_.back() - points_[k - 1]));
    Measure();
  }

  Near Nearest(vec3 x) const {
    const size_t n = line_.size() - 1;
    double least = kInf;
    size_t i = 0;
    std::vector<std::pair<double, vec3>> all(n);
    for (size_t k = 0; k < n; ++k) {
      const vec3 d = line_[k + 1] - line_[k];
      const vec3 q = line_[k] + Along(line_[k], d, x) * d;
      all[k] = {la::length(x - q), q};
      if (all[k].first < least) {
        least = all[k].first;
        i = k;
      }
    }
    // It changes gently from one piece to the next.
    vec3 sum(0.0);
    double weight = 0;
    for (const auto& [d, q] : all) {
      const double w = 1 - (d - least) / (kFine * net_.radius);
      if (!(w > 0)) continue;
      sum += w * q;
      weight += w;
    }
    const vec3 at = sum / weight;
    const double u = Along(line_[i], line_[i + 1] - line_[i], x);
    return {least, Unit(x - at), at, la::lerp(before_[i], before_[i + 1], u)};
  }

  Contact Where(vec3 p) const {
    const int n = facets_.size(), m = line_.size() - 1;
    std::vector<double> away(m), u(m);
    double least = kInf;
    for (int i = 0; i < m; ++i) {
      const vec3 d = line_[i + 1] - line_[i];
      u[i] = Along(line_[i], d, p);
      away[i] = la::length(p - line_[i] - u[i] * d);
      least = std::min(least, away[i]);
    }
    std::vector<int> found;
    int last = -1;
    for (int i = 0; i < m; ++i) {
      if (away[i] >= least + 2 * kFine * net_.radius) continue;
      last = i;
      if (i >= n) break;
      bool isKnown = false;
      for (const int f : found) isKnown |= net_.Same(facets_[i], f);
      if (!isKnown) found.push_back(facets_[i]);
    }
    if (last >= n || (last == n - 1 && u[last] > 1 - kRound)) return {};
    if (found.size() == 1) return {1, {found[0], -1}};
    return {2, {found.front(), found.back()}};
  }

  // How far out the face goes beyond the straight line from the edge to a
  // contact.
  double Bulge(vec3 out, vec3 contact, double until) const {
    const vec3 p = points_[0], w = contact - p;
    double most = 0;
    for (size_t i = 0; i < points_.size() && before_[i] < until; ++i) {
      const vec3 x = points_[i] - p;
      most = std::max(most, la::dot(x - Along(vec3(0.0), w, x) * w, out));
    }
    return most;
  }

  double length = 0;
  bool isDone = false;
  int wall = -1;

 private:
  // The next edge that the plane across the edge crosses.
  bool Step() {
    const int t = next_ / 3;
    const mat3 q = net_.Tri(t);
    vec3 d;
    for (const int i : {0, 1, 2}) d[i] = la::dot(q[i] - points_[0], across_);
    for (const int i : {0, 1, 2}) {
      const int j = (i + 1) % 3, h = 3 * t + i;
      if (h == next_ || (d[i] < 0) == (d[j] < 0)) continue;
      const vec3 x = q[i] + (q[j] - q[i]) * d[i] / (d[i] - d[j]);
      length += la::length(x - points_.back());
      points_.push_back(x);
      facets_.push_back(net_.facet[t]);
      if (net_.wall[h]) {
        wall = h;
        isDone = true;
      } else {
        next_ = net_.Twin(h);
      }
      return true;
    }
    return false;
  }

  void Measure() {
    before_ = {0};
    for (size_t i = 1; i < line_.size(); ++i)
      before_.push_back(before_.back() + la::length(line_[i] - line_[i - 1]));
  }

  const Net& net_;
  const vec3 across_;
  std::vector<vec3> points_, line_;
  std::vector<int> facets_;
  std::vector<double> before_;
  int next_;
};

using Planes = std::vector<std::pair<vec3, double>>;

// Where one side goes from one facet to the next, between two slices.
struct Change {
  int side, from, to, before, after;
};

// Where the ball turns: it meets a crease on one side, or on both.
struct Turn {
  std::vector<Change> changes;
  std::array<std::array<int, 2>, 2> facets;  // of each side, before and after
  vec3 c, before, after;
  double r;
};

// What a slice is made from. Each side is on a crease, unless it is plain. If
// neither is, then it is a step on the way to another radius.
struct Node {
  double key;  // how far along the edge
  double r;
  vec3 c, at[2], mid[2], before, after, corner[2];
  bool isPlain, isOn[2], hasCorner[2];
  Change crease[2];

  bool IsStep() const { return !isOn[0] && !isOn[1]; }
};

// How far along the edge it is where the ball has come that far.
double AlongEdge(const std::vector<Slice>& slices, double x) {
  const std::vector<double> lengths = Lengths(slices);
  double sum = 0;
  size_t i = 0;
  for (; i + 1 < slices.size() && lengths[i + 1] < x; ++i)
    sum += la::length(slices[i + 1].p - slices[i].p);
  return sum + la::length(AtLength(slices, x).p - slices[i].p);
}

// One of the paths that the ball goes along.
struct Way {
  std::vector<int> ends;  // the halfedges that leave its two ends, if open
  double sign;
  std::vector<Slice> slices;
  // How far from each end the ball meets more than the two faces. -1 if it does
  // not turn there.
  double past[2] = {-1, -1};

  bool IsGone() const {
    return std::max(past[0], 0.0) + std::max(past[1], 0.0) >=
           Lengths(slices).back() * (1 - kFine);
  }
  std::vector<Slice> From(int end) const {
    return end == 1 ? Backwards(slices) : slices;
  }
};

// Tools with ends that are cut by planes, which can leave too much at them.
struct Loose {
  std::vector<Manifold> tools;
  std::vector<Manifold> more;  // the part goes on like this past some ends
  Box box;
  double grow = 1;  // by how much a ball has to be larger to clip them

  void Add(const Manifold& tool) {
    tools.push_back(tool);
    box = box.Union(tool.BoundingBox());
  }
};

// Where the ball turns from one edge to others, at one corner or a few.
struct Joint {
  double sign, r;
  std::vector<int> verts;
  std::vector<std::pair<int, int>> legs;  // ways, and which of their ends
};

// The faces round each vert where a path ends.
using Corners = std::vector<std::vector<Net::Sector>>;

// Square to a flat polygon, and as long as twice its area.
vec3 AreaNormal(const std::vector<vec3>& polygon) {
  vec3 sum(0.0);
  for (size_t i = 2; i < polygon.size(); ++i)
    sum += la::cross(polygon[i - 1] - polygon[0], polygon[i] - polygon[0]);
  return sum;
}

// Two convex polygons that share a side as one, if that is flat and convex.
std::vector<vec3> Joined(const std::vector<vec3>& a,
                         const std::vector<vec3>& b) {
  const int n = a.size(), m = b.size();
  for (int i = 0; i < n; ++i) {
    const auto found = std::find(b.begin(), b.end(), a[(i + 1) % n]);
    if (found == b.end()) continue;
    const int j = found - b.begin();
    if (b[(j + 1) % m] != a[i]) continue;
    std::vector<vec3> all;
    for (int k = 1; k <= n; ++k) all.push_back(a[(i + k) % n]);
    for (int k = 2; k < m; ++k) all.push_back(b[(j + k) % m]);
    const vec3 na = AreaNormal(a), nb = AreaNormal(b), normal = Unit(na + nb);
    bool isConvex = la::dot(Unit(na), Unit(nb)) > kParallel;
    for (int k = 0; k < n + m - 2 && isConvex; ++k) {
      const vec3 x = all[k], y = all[(k + 1) % (n + m - 2)],
                 z = all[(k + 2) % (n + m - 2)];
      const vec3 d = Unit(y - x), e = Unit(z - y);
      const double turn = la::dot(la::cross(d, e), normal);
      isConvex = turn > -kRound && (turn > kRound || la::dot(d, e) > 0);
    }
    if (isConvex) return all;
  }
  return {};
}

// Triangles and lines that need not be the surface of a solid, and that the
// ball can sweep over.
struct Sheet {
  std::vector<vec3> verts;
  std::vector<ivec3> tris;
  std::vector<std::pair<int, int>> lines;
  std::vector<double> bends;
  double side = 1;  // where the ball is: 1 if the normals point there, or -1
  // Where the ball can be around each point, from there.
  std::map<std::array<double, 3>, std::vector<vec3>> looks;

  mat3 Tri(ivec3 t) const {
    return mat3(verts[t[0]], verts[t[1]], verts[t[2]]);
  }

  // The faces, which go straight on for some more where they end.
  Sheet(const Net& net, const std::set<int>& faces, double sign, double more)
      : side(-sign) {
    std::map<int, int> index;
    const auto vert = [&](int v) {
      const auto [it, isNew] =
          index.insert({v, static_cast<int>(verts.size())});
      if (isNew) verts.push_back(net.Pos(v));
      return it->second;
    };
    for (const int t : faces)
      tris.push_back({vert(net.Start(3 * t)), vert(net.Start(3 * t + 1)),
                      vert(net.Start(3 * t + 2))});
    const auto add = [&](std::initializer_list<vec3> polygon) {
      const int first = verts.size();
      for (const vec3& v : polygon) verts.push_back(v);
      for (int i = first + 2; i < static_cast<int>(verts.size()); ++i)
        tris.push_back({first, i - 1, i});
    };
    std::multimap<int, vec3> outs;  // by the start of each edge
    std::vector<std::pair<int, vec3>> ends;
    for (const int t : faces) {
      for (int h = 3 * t; h < 3 * t + 3; ++h) {
        if (!net.wall[h] || faces.count(net.Twin(h) / 3)) continue;
        const vec3 way = Unit(la::cross(net.Dir(h), net.n[t]));
        const vec3 a = net.Pos(net.Start(h)), b = net.Pos(net.End(h));
        if (sign < 0)
          for (const vec3& v : {a, b}) looks[{v.x, v.y, v.z}].push_back(way);
        if ((net.convex[h] != 0) != (sign > 0)) continue;
        const vec3 out = more * way;
        add({a, a + out, b + out, b});
        outs.insert({net.Start(h), out});
        ends.push_back({net.End(h), out});
      }
    }
    for (const auto& [v, out] : ends) {
      const vec3 at = net.Pos(v);
      const auto range = outs.equal_range(v);
      for (auto it = range.first; it != range.second; ++it)
        add({at, at + out, at + it->second});
    }
  }

  // The edges of a part, and how far it bends inward there.
  explicit Sheet(const Surface& part) : verts(part.verts) {
    for (size_t h = 0; h < part.start.size(); ++h) {
      if (!part.IsForward(h)) continue;
      const int a = part.start[h], b = part.End(h);
      const vec3 bend =
          la::cross(part.normal[h / 3], part.normal[part.twin[h] / 3]);
      lines.push_back({a, b});
      bends.push_back(-la::dot(bend, Unit(verts[b] - verts[a])));
    }
  }

  // All that a ball covers on the triangles. It needs the fine points only
  // where it touches them.
  Manifold Sweep(const std::vector<vec3>& rough,
                 const std::vector<vec3>& fine = {}, double margin = 0) const;

  // All that this ball covers on the lines, once for each path of them.
  void SweepLines(const std::vector<vec3>& ball,
                  std::vector<Manifold>& out) const;

 private:
  std::vector<std::vector<vec3>> Polygons() const;
};

// The least of a direction's product with one of these, for those in between.
std::pair<vec3, double> Cap(const std::vector<vec3>& looks) {
  vec3 middle(0.0);
  for (const vec3& n : looks) middle += n;
  middle = Unit(middle);
  double least = 1;
  for (const vec3& n : looks) least = std::min(least, la::dot(n, middle));
  return {middle, least};
}

// Manifold only sweeps solids. So this is one hull for each flat piece. The
// ball touches it between its normal and those of its neighbors.
Manifold Sheet::Sweep(const std::vector<vec3>& rough,
                      const std::vector<vec3>& fine, double margin) const {
  const std::vector<std::vector<vec3>> polygons = Polygons();
  auto around = looks;
  for (const auto& polygon : polygons)
    for (const vec3& v : polygon)
      around[{v.x, v.y, v.z}].push_back(side * Unit(AreaNormal(polygon)));
  std::vector<Manifold> all;
  for (const auto& polygon : polygons) {
    std::vector<vec3> close, sums;
    for (const vec3& v : polygon) Append(close, around[{v.x, v.y, v.z}]);
    const auto [middle, least] = Cap(close);
    const auto add = [&](vec3 w) {
      for (const vec3& v : polygon) sums.push_back(v + w);
    };
    for (const vec3& w : rough) add(w);
    for (const vec3& w : fine)
      if (la::dot(w, middle) > (least - margin) * la::length(w)) add(w);
    all.push_back(Manifold::Hull(sums));
  }
  return Manifold::BatchBoolean(all, OpType::Add);
}

// The triangles, joined to larger convex polygons where they are flat.
std::vector<std::vector<vec3>> Sheet::Polygons() const {
  std::vector<std::vector<vec3>> out;
  for (const ivec3& t : tris) {
    out.push_back({verts[t[0]], verts[t[1]], verts[t[2]]});
    for (size_t i = 0; i + 1 < out.size();) {
      std::vector<vec3>& last = out.back();
      const std::vector<vec3> joined = Joined(out[i], last);
      if (joined.empty()) {
        ++i;
        continue;
      }
      last = joined;
      out.erase(out.begin() + i);
      i = 0;
    }
  }
  return out;
}

// Manifold only sweeps solids. So this follows the lines with wires that are
// too thin to see, as long as possible. Each has a sum of its own, since the
// sums of wires close to each other overlap, which takes up to 20 times longer.
void Sheet::SweepLines(const std::vector<vec3>& ball,
                       std::vector<Manifold>& out) const {
  const Manifold solid = Manifold::Hull(ball);
  const double depth = kThin * solid.BoundingBox().Scale();
  std::vector<std::vector<int>> at(verts.size());
  for (size_t i = 0; i < lines.size(); ++i)
    for (const int v : {lines[i].first, lines[i].second}) at[v].push_back(i);
  const auto other = [&](int i, int v) {
    return lines[i].first == v ? lines[i].second : lines[i].first;
  };
  // The line that goes on at v from this one without a sharp bend, or -1.
  const auto next = [&](int i, int v) {
    if (at[v].size() != 2) return -1;
    const int j = at[v][at[v][0] == i];
    const vec3 a = verts[v] - verts[other(i, v)];
    const vec3 b = verts[other(j, v)] - verts[v];
    return la::dot(Unit(a), Unit(b)) > .7 ? j : -1;
  };
  std::vector<char> isDone(lines.size(), false);
  for (size_t first = 0; first < lines.size(); ++first) {
    if (isDone[first]) continue;
    // Back to where it starts, or once round.
    int i = first, v = lines[first].first;
    for (int j = next(i, v); j >= 0 && j != static_cast<int>(first);
         j = next(i, v)) {
      i = j;
      v = other(i, v);
    }
    std::vector<vec3> path = {verts[v]};
    for (; i >= 0 && !isDone[i]; i = next(i, v)) {
      isDone[i] = true;
      v = other(i, v);
      path.push_back(verts[v]);
    }
    const int n = path.size();
    if (n == 2) {
      std::vector<vec3> ends;
      for (const vec3& x : ball)
        for (const vec3& end : path) ends.push_back(end + x);
      out.push_back(Manifold::Hull(ends));
      continue;
    }
    std::vector<vec3> points;
    std::vector<ivec3> faces;
    vec3 u = Unit(path[1] - path[0]);
    u = la::cross(u, std::abs(u.x) < .7 ? vec3(1, 0, 0) : vec3(0, 1, 0));
    for (int k = 0; k < n; ++k) {
      const vec3 way = Unit(Unit(path[std::min(k + 1, n - 1)] - path[k]) +
                            Unit(path[k] - path[std::max(k - 1, 0)]));
      u = Unit(u - la::dot(u, way) * way);
      points.push_back(path[k]);
      points.push_back(path[k] + depth * u);
      points.push_back(path[k] + depth * la::cross(way, u));
      if (k == 0) continue;
      const int a = points.size() - 6;
      for (const int j : {0, 1, 2}) {
        const int b = a + j, c = a + (j + 1) % 3;
        faces.push_back({b, c, c + 3});
        faces.push_back({b, c + 3, b + 3});
      }
    }
    faces.push_back({0, 2, 1});
    faces.push_back(ivec3(0, 1, 2) + 3 * (n - 1));
    out.push_back(ClosedMesh(points, faces).MinkowskiSum(solid));
  }
}

// One fillet or chamfer.
class Job {
 public:
  Job(const Choices& choices, double bend)
      : choices_(choices),
        r_(choices.radius),
        step_(kTwoPi * r_ / choices.segments),
        sagitta_(r_ * (1 - math::cos(kPi / choices.segments))),
        turn_(kTwoPi / choices.segments),
        // Flat strips across the widest fillet. Samples are as far apart as
        // those strips are wide.
        strips_(choices.isChamfer
                    ? 1
                    : std::max(
                          2, static_cast<int>(std::ceil(
                                 choices.segments * bend / kTwoPi - kRound)))) {
  }

  // Nothing if the ball does not fit.
  std::optional<Manifold> Run(const Manifold& part, const Surface& surface,
                              const std::vector<char>& mask, bool isAligned) {
    isAligned_ = isAligned;
    hasFailed_ = false;
    origins_.clear();
    std::vector<int> source(mask.size(), -1);
    for (size_t h = 0; h < mask.size(); ++h)
      if (mask[h] || mask[surface.twin[h]]) source[h] = h;
    const Manifold out = Round(part, surface, source, false);
    if (hasFailed_) return {};
    return Tidy(out);
  }

 private:
  Manifold Round(const Manifold& part, const Surface& surface,
                 const std::vector<int>& source, bool isRest);
  vec2 SizeAt(const Net& net, int h, vec3 p);
  Manifold Tool(std::vector<Manifold>& tools) {
    const Manifold tool =
        Manifold::BatchBoolean(tools, OpType::Add).AsOriginal();
    made_.insert(tool.OriginalID());
    return tool;
  }
  bool IsNew(const Surface& surface, int t) const {
    return made_.count(surface.OriginalID(t)) > 0;
  }
  Manifold Counted(const Net& net);
  std::vector<int> RestOf(const Net& net, const std::vector<int>& done,
                          const Surface& part);

  // The ends of an edge
  vec3 Normal(const Net& net, const std::vector<int>& tris) const {
    vec3 sum(0.0);
    for (const int t : tris) sum += net.n[t];
    return Unit(sum);
  }
  bool Fades(const Net& net, const std::vector<Net::Sector>& around) const;
  double CornerAngle(const Net& net, int v, const std::vector<int>& tris) const;
  std::pair<Planes, double> EndPlanes(const Net& net,
                                      const std::vector<Net::Sector>& around,
                                      int h, vec3 out, double sign) const;
  std::vector<vec3> CornerPoints(Net& net, int v,
                                 const std::vector<Net::Sector>& around,
                                 double sign);
  bool RunsOut(const Net& net, const std::vector<Net::Sector>& around,
               double sign) const;
  std::optional<Manifold> Onward(const Net& net,
                                 const std::vector<Net::Sector>& around,
                                 const Way& way, int end) const;
  void Fit(Loose& loose, const Way& way, bool isLoose) const;
  Manifold Clip(Loose& loose, const Manifold& part, bool isCut);
  Manifold Ball(const Net& net, int v, const std::vector<Net::Sector>& around,
                double sign, std::vector<vec3> points);
  std::set<int> Around(const Net& net, std::vector<int> from,
                       const std::vector<std::pair<vec3, double>>& centers,
                       double sign) const;
  double Free(const Sheet& sheet, const std::vector<Slice>& slices) const;
  bool Turns(const Net& net, const std::vector<Net::Sector>& around,
             double sign) const;
  std::vector<Joint> Joints(const Net& net, const Corners& corners,
                            std::vector<Way>& ways) const;
  bool IsSteady(const Joint& joint, const std::vector<Way>& ways) const;
  void Shorten(Way& way) const;
  std::optional<Manifold> Pocket(const Net& net, const Joint& joint,
                                 const std::vector<Way>& ways);

  // Slices
  Slice Section(const Net& net, const std::array<int, 2>& ends, int ha, int hb,
                vec3 p, vec3 tan, vec3 na, vec3 nb, double sign,
                const std::array<bool, 2>& rest, double r);
  Slice FlatSection(const Net& net, const std::array<int, 2>& ends, int ha,
                    int hb, vec3 p, vec3 tan, double sign,
                    const std::array<bool, 2>& rest, vec2 size);
  template <typename S>
  bool RestOn(const S& sideA, const S& sideB, vec3 p, vec3 tan, double r,
              vec3& c, Near (&close)[2]) const;
  std::vector<Way> Ways(
      const Net& net,
      const std::vector<std::pair<std::vector<int>, bool>>& paths,
      const Corners& corners);
  std::vector<Slice> Sections(const Net& net, const std::vector<int>& path,
                              bool isClosed, double sign,
                              const std::array<bool, 2>& rest);
  std::vector<Slice> Straightened(const std::vector<Slice>& slices) const;
  bool IsTwisted(const Slice& x, const Slice& y) const;

  // Slices that follow the creases
  void AddChanges(const Net& net, const std::vector<Slice>& slices, int side,
                  std::vector<Change>& out, std::vector<char>& isPlain) const;
  vec3 Meet(const Net& net, std::initializer_list<int> facets, vec3 close,
            double off, vec3 slope) const;
  std::vector<Turn> Trace(const Net& net, const std::vector<Change>& changes,
                          double sign, const std::vector<Slice>& slices) const;
  std::vector<Node> Nodes(const Net& net, const std::vector<Slice>& slices,
                          const std::vector<double>& along, bool isClosed,
                          double sign) const;
  std::vector<Slice> Align(const Net& net, std::vector<Slice> slices,
                           bool isClosed, double sign,
                           const std::array<bool, 2>& stops) const;

  // Tools
  std::vector<Manifold> EdgeTool(const std::vector<Slice>& slices,
                                 bool isClosed, double sign,
                                 const Planes (&ends)[2],
                                 const double (&more)[2]);
  std::vector<vec3> Arc(const Slice& s) const;
  vec3 Tip(const Slice& s, double more) const;
  Manifold Strip(const std::vector<Slice>& slices, bool isClosed, double sign,
                 double before, double after);
  Manifold Tidy(const Manifold& part) const;

  const Choices choices_;
  const double r_, step_, sagitta_, turn_;
  const int strips_;
  bool isAligned_ = true, hasFailed_ = false;
  std::vector<int>
      later_;           // the source of all edges, in the first of two rounds
  std::set<int> made_;  // the originalIDs of tools
  // The facet and the faceID that each face of a counted part had before, and
  // its first originalID.
  std::vector<std::array<int, 2>> origins_;
  std::vector<uint32_t> originals_;
  uint32_t firstID_ = 0;
};

Manifold Job::Round(const Manifold& part, const Surface& surface,
                    const std::vector<int>& source, bool isRest) {
  Net net(surface, source, choices_);
  const auto paths = net.Paths();
  Corners corners(surface.verts.size());
  for (const auto& [path, isClosed] : paths) {
    if (isClosed) continue;
    for (const int v : {net.Start(path[0]), net.End(path.back())})
      if (corners[v].empty()) corners[v] = net.Sectors(v);
  }

  // Where outside and inside edges meet, the rarer kind goes first, and the
  // rest run round it. Edges that hang together have to agree on that.
  if (!isRest) {
    Groups sets(corners.size());
    for (const auto& [path, isClosed] : paths)
      if (!isClosed) sets.Join(net.Start(path[0]), net.End(path.back()));
    std::map<int, ivec2> counts;
    for (size_t v = 0; v < corners.size(); ++v) {
      ivec2 count(0);
      bool isAll = true;
      for (const auto& s : corners[v]) {
        ++count[net.convex[s.first] ? 0 : 1];
        isAll &= net.chosen[s.first] != 0;
      }
      if (isAll && count[0] > 0 && count[1] > 0) counts[sets.Find(v)] += count;
    }
    std::vector<int> now = source;
    bool isAny = false;
    for (const auto& [path, isClosed] : paths) {
      const auto found = counts.find(sets.Find(net.Start(path[0])));
      if (isClosed || found == counts.end()) continue;
      const bool isConvexFirst = found->second[0] <= found->second[1];
      if ((net.convex[path[0]] != 0) == isConvexFirst) continue;
      isAny = true;
      for (const int h : path) now[h] = now[net.Twin(h)] = -1;
    }
    if (isAny) {
      later_ = source;
      Manifold next = Round(Counted(net), surface, now, true);
      later_.clear();
      if (hasFailed_) return next;
      // Rounding can leave a vert twice, and then the edges between and beside
      // the two lead astray.
      next = next.Simplify(kRound * r_ / 2);
      const Surface rest(next);
      return Round(next, rest, RestOf(net, now, rest), true);
    }
  }

  // Corners where all edges are rounded, with points on their balls.
  std::map<int, std::vector<vec3>> rounded;
  for (size_t v = 0; v < corners.size(); ++v) {
    const auto& around = corners[v];
    if (around.size() < 3) continue;
    const bool isConvex = net.convex[around[0].first];
    bool isAll = true;
    for (const auto& s : around)
      isAll &= net.chosen[s.first] && (net.convex[s.first] != 0) == isConvex;
    if (isAll) rounded[v] = CornerPoints(net, v, around, isConvex ? 1 : -1);
  }
  if (hasFailed_) return part;

  // A ball that turns round a corner stays the same there.
  bool isChanging = false;
  for (const auto& [path, isClosed] : paths) {
    if (isClosed || !choices_.sizeAt) continue;
    double length = 0;
    for (const int h : path)
      length += la::length(net.Pos(net.End(h)) - net.Pos(net.Start(h)));
    for (const int h : {path[0], net.Twin(path.back())}) {
      if (!Turns(net, corners[net.Start(h)], net.convex[h] ? 1 : -1)) continue;
      const double r = SizeAt(net, h, net.Pos(net.Start(h))).x;
      net.steady[h] = {r, std::min(kSteady * r, length / 3)};
      isChanging = true;
    }
  }

  std::vector<Way> ways = Ways(net, paths, corners);
  if (hasFailed_) return part;
  auto joints = Joints(net, corners, ways);
  // Now it is known how far that has to be. Corners that are too close for two
  // radii get the smaller one, which can bring them closer to others.
  for (int i = 0; isChanging && i < kMostRounds; ++i) {
    std::map<int, int> jointAt;
    for (size_t j = 0; j < joints.size(); ++j)
      for (const auto& [w, e] : joints[j].legs) jointAt[ways[w].ends[e]] = j;
    Groups sets(joints.size());
    for (const Way& way : ways) {
      if (way.ends.empty() || std::min(way.past[0], way.past[1]) < 0) continue;
      const int a = jointAt[way.ends[0]], b = jointAt[way.ends[1]];
      const double most = std::max(joints[a].r, joints[b].r);
      const double room = Lengths(way.slices).back() - way.past[0] -
                          way.past[1] - 2 * turn_ * most;
      if (room < 3 * std::abs(joints[a].r - joints[b].r)) sets.Join(a, b);
    }
    std::vector<double> least(joints.size(), kInf);
    for (size_t j = 0; j < joints.size(); ++j)
      least[sets.Find(j)] = std::min(least[sets.Find(j)], joints[j].r);
    for (size_t j = 0; j < joints.size(); ++j) {
      const double r = least[sets.Find(j)];
      for (const auto& [w, e] : joints[j].legs)
        net.steady[ways[w].ends[e]] = {
            r, AlongEdge(ways[w].From(e), ways[w].past[e] + turn_ * r)};
    }
    ways = Ways(net, paths, corners);
    if (hasFailed_) return part;
    joints = Joints(net, corners, ways);
    if (std::all_of(joints.begin(), joints.end(),
                    [&](const Joint& joint) { return IsSteady(joint, ways); }))
      break;
  }
  std::vector<Manifold> tools[2];  // to add and to cut
  Loose loose[2];
  for (const Joint& joint : joints)
    if (const auto pocket = Pocket(net, joint, ways))
      loose[joint.sign > 0].Add(*pocket);
    else  // each edge ends for itself instead
      for (const auto& [i, e] : joint.legs) ways[i].past[e] = -1;
  for (Way& way : ways) Shorten(way);
  for (const Way& way : ways) {
    if (way.slices.empty()) continue;
    Planes planes[2];
    double more[2] = {0, 0};
    for (size_t e = 0; e < way.ends.size(); ++e) {
      if (way.past[e] >= 0) continue;
      const int h = way.ends[e];
      const vec3 out = e == 1 ? way.slices.back().tan : -way.slices[0].tan;
      std::tie(planes[e], more[e]) =
          EndPlanes(net, corners[net.Start(h)], h, out, way.sign);
    }
    bool isLoose = false;
    Loose& mine = loose[way.sign > 0];
    for (size_t e = 0; e < way.ends.size() && !choices_.isChamfer; ++e) {
      const int h = way.ends[e], v = net.Start(h);
      if (rounded.count(v) || Fades(net, corners[v])) continue;
      isLoose = true;
      if (way.past[e] >= 0 || !RunsOut(net, corners[v], way.sign)) continue;
      if (auto more = Onward(net, corners[v], way, e))
        mine.more.push_back(*more);
    }
    Fit(mine, way, isLoose);
    Append(isLoose ? mine.tools : tools[way.sign > 0],
           EdgeTool(way.slices, way.ends.empty(), way.sign, planes, more));
    if (hasFailed_) return part;
  }
  for (const auto& [v, points] : rounded) {
    const bool isConvex = net.convex[corners[v][0].first];
    const Manifold ball = Ball(net, v, corners[v], isConvex ? 1 : -1, points);
    if (hasFailed_) return part;
    // Where faces are almost parallel, it can be far away, and past their ends.
    const vec3 at = net.Pos(v);
    const Box box = ball.BoundingBox();
    const bool isLoose =
        !choices_.isChamfer && !Box(at - 2 * r_, at + 2 * r_).Contains(box);
    if (isLoose)
      loose[isConvex].Add(ball);
    else
      tools[isConvex].push_back(ball);
  }

  Manifold out = part;
  for (const bool isCut : {false, true}) {
    if (!loose[isCut].tools.empty())
      tools[isCut].push_back(Clip(loose[isCut], part, isCut));
    if (tools[isCut].empty()) continue;
    const Manifold tool = Tool(tools[isCut]);
    out = isCut ? out - tool : out + tool;
  }
  if (out.Status() != Manifold::Error::NoError) hasFailed_ = true;
  return out;
}

// The same part, with faceIDs that tell the facet that a triangle is from.
Manifold Job::Counted(const Net& net) {
  MeshGL64 mesh = net.surface.mesh;
  mesh.halfedgeTangent.clear();
  originals_ = mesh.runOriginalID;
  firstID_ = Manifold::ReserveIDs(originals_.size());
  std::iota(mesh.runOriginalID.begin(), mesh.runOriginalID.end(), firstID_);
  std::map<std::array<int, 2>, int> found;
  const bool hasFaceID = !mesh.faceID.empty();
  mesh.faceID.resize(mesh.NumTri(), 0);
  for (size_t t = 0; t < mesh.NumTri(); ++t) {
    const std::array<int, 2> origin = {net.facet[t],
                                       hasFaceID ? int(mesh.faceID[t]) : -1};
    const auto [it, isNew] = found.insert({origin, origins_.size()});
    if (isNew) origins_.push_back(origin);
    mesh.faceID[t] = it->second;
  }
  return Manifold(mesh);
}

// If an edge is the only one of its kind at a corner, or if edges of the other
// kind are rounded there later, it goes on until it leaves through a face.
bool Job::RunsOut(const Net& net, const std::vector<Net::Sector>& around,
                  double sign) const {
  size_t same = 0;
  bool isLater = false;
  for (const auto& s : around) {
    const int h = s.first;
    const bool isSame = (net.convex[h] != 0) == (sign > 0);
    if (isSame) ++same;
    isLater |= !later_.empty() && later_[h] >= 0 && !net.chosen[h];
  }
  return same == 1 || isLater;
}

// The faces at the end of an edge, moved on in its direction, as a solid. With
// it, the two faces beside the edge go on past its end.
std::optional<Manifold> Job::Onward(const Net& net,
                                    const std::vector<Net::Sector>& around,
                                    const Way& way, int end) const {
  const Slice& s = end == 1 ? way.slices.back() : way.slices[0];
  const vec3 at = s.p, out = end == 1 ? s.tan : -s.tan;
  const double reach =
      1.5 * r_ + std::max(la::length(s.at[0] - at), la::length(s.at[1] - at));
  const auto isEnd = [&](int t) {
    return -way.sign * la::dot(net.n[t], out) > kParallelEnd &&
           la::length(NearestInTriangle(net.Tri(t), at) - at) < reach;
  };
  std::vector<int> tris;
  std::set<int> seen;
  for (const auto& sector : around)
    for (const int t : sector.tris)
      if (isEnd(t) && seen.insert(t).second) tris.push_back(t);
  for (size_t i = 0; i < tris.size(); ++i)
    for (int k = 3 * tris[i]; k < 3 * tris[i] + 3; ++k) {
      const int t = net.Twin(k) / 3;
      if (!net.wall[k] && isEnd(t) && seen.insert(t).second) tris.push_back(t);
    }
  if (tris.empty()) return {};
  std::vector<vec3> verts;
  std::vector<ivec3> faces;
  std::map<int, int> newVert;
  const auto vert = [&](int v) {
    const auto [found, isNew] = newVert.insert({v, verts.size()});
    if (isNew)
      for (const double x : {-kOverlap * r_, reach})
        verts.push_back(net.Pos(v) + x * out);
    return found->second;
  };
  const auto add = [&](int a, int b, int c) {
    faces.push_back(way.sign > 0 ? ivec3(a, c, b) : ivec3(a, b, c));
  };
  for (const int t : tris) {
    ivec3 v;
    for (const int i : {0, 1, 2}) v[i] = vert(net.Start(3 * t + i));
    add(v[0] + 1, v[1] + 1, v[2] + 1);
    add(v[0], v[2], v[1]);
    for (const int i : {0, 1, 2}) {
      if (seen.count(net.Twin(3 * t + i) / 3)) continue;
      const int a = v[i], b = v[(i + 1) % 3];
      add(a, b, b + 1);
      add(a, b + 1, a + 1);
    }
  }
  const Manifold solid = ClosedMesh(verts, faces);
  if (solid.Status() != Manifold::Error::NoError) return {};
  return solid;
}

// The tool has straight lines where the ball is round, and has to stay clear
// of the larger ball with them.
void Job::Fit(Loose& loose, const Way& way, bool isLoose) const {
  for (const Slice& s : way.slices) {
    if (isLoose)
      for (const vec3& p : {s.p, s.at[0], s.at[1]}) loose.box.Union(p);
    const double sine =
        std::min(s.r / std::max(la::length(s.p - s.c), s.r), kFlat);
    const double tangent = sine / std::sqrt(1 - sine * sine);
    loose.grow =
        std::max(loose.grow, 1.05 + turn_ / 4 * tangent +
                                 turn_ * turn_ / 8 * sine / (1 - sine));
  }
}

// A fillet can fill no more than what a ball that rolls outside cannot reach,
// which is what growing and shrinking the part fills. For what is cut off, the
// ball rolls inside.
Manifold Job::Clip(Loose& loose, const Manifold& part, bool isCut) {
  const Manifold tool = Tool(loose.tools);
  const double r = std::min(loose.grow, kMostGrow) * r_;
  const Manifold space = Manifold::Cube(loose.box.Size() + 5 * r)
                             .Translate(loose.box.min - 2.5 * r);
  const Manifold ball = Manifold::Sphere(r, {16});
  loose.more.push_back(isCut ? space - part : part);
  const Manifold solid = space ^ Tool(loose.more);
  return tool ^ solid.MinkowskiSum(ball).MinkowskiDifference(ball);
}

// The slices along each path.
std::vector<Way> Job::Ways(
    const Net& net, const std::vector<std::pair<std::vector<int>, bool>>& paths,
    const Corners& corners) {
  std::vector<Way> ways;
  for (const auto& [path, isClosed] : paths) {
    Way way;
    way.sign = net.convex[path[0]] ? 1 : -1;
    std::array<bool, 2> rest = {false, false};
    while (true) {
      way.slices = Sections(net, path, isClosed, way.sign, rest);
      if (hasFailed_) return ways;
      if (way.sign < 0 || rest[0] || rest[1]) break;
      // A cut that misses a face everywhere rests on that face's far edge
      // instead.
      rest = {true, true};
      for (const Slice& s : way.slices)
        for (const int i : {0, 1}) rest[i] &= !s.isOn[i];
      if (!rest[0] && !rest[1]) break;
    }
    if (!isClosed) way.ends = {path[0], net.Twin(path.back())};
    if (isAligned_ && !choices_.hasDistances) {
      std::array<bool, 2> stops = {false, false};
      for (size_t i = 0; i < way.ends.size(); ++i)
        stops[i] = Fades(net, corners[net.Start(way.ends[i])]);
      way.slices = Align(net, way.slices, isClosed, way.sign, stops);
    }
    ways.push_back(std::move(way));
  }
  return ways;
}

// The radius twice, or the distances on the left and right of a halfedge.
vec2 Job::SizeAt(const Net& net, int h, vec3 p) {
  if (!choices_.sizeAt) return vec2(r_);
  const vec2 size = choices_.sizeAt(net.source[h], p);
  if (IsSize(size)) return size;
  hasFailed_ = true;
  return vec2(r_);
}

// The chosen edges that are still to do, in a part where some are done, by the
// halfedges that they come from.
std::vector<int> Job::RestOf(const Net& net, const std::vector<int>& done,
                             const Surface& part) {
  const auto isDone = [&](int h) { return done[h] >= 0; };
  // The facet that each triangle was part of, or -1 for new ones.
  std::vector<int> facet;
  for (size_t t = 0; t < part.NumTri(); ++t)
    facet.push_back(IsNew(part, t) ? -1 : origins_[part.mesh.faceID[t]][0]);

  // The faces between walls, which can have many facets.
  Groups sets(net.facet.size());
  for (size_t h = 0; h < net.NumHalfedge(); ++h)
    if (!net.wall[h]) sets.Join(h / 3, net.Twin(h) / 3);
  std::vector<int> faceOf(net.normal.size());
  for (size_t t = 0; t < net.facet.size(); ++t)
    faceOf[net.facet[t]] = sets.Find(t);

  // Halfedges by what is on their left and right.
  using ByPair = std::map<std::pair<int, int>, int>;
  ByPair want;
  for (int h = 0; h < static_cast<int>(net.NumHalfedge()); ++h)
    if (net.chosen[h] && !isDone(h))
      want.insert({{net.facet[h / 3], net.facet[net.Twin(h) / 3]}, h});
  const Net plain(part, std::vector<int>(part.start.size(), -1), choices_);
  std::vector<int> face;
  for (const int f : facet) face.push_back(f < 0 ? -1 : faceOf[f]);
  std::vector<int> left(plain.NumHalfedge(), -1);
  bool isAny = false;
  for (size_t h = 0; h < left.size(); ++h) {
    const auto found = want.find({facet[h / 3], facet[plain.Twin(h) / 3]});
    if (!plain.wall[h] || found == want.end()) continue;
    left[h] = found->second;
    isAny = true;
  }
  if (!isAny) hasFailed_ = true;

  // And the short edges round the new fillets. Such an edge turns a corner on
  // one face, from the edge with another face to the edge with a third, where
  // those two met in an edge that is done. The seams along a new fillet also go
  // from one of the rest to another, but not between two such faces.
  using Pairs = std::set<std::pair<int, int>>;
  Pairs met;
  for (int v = 0; v < static_cast<int>(net.surface.verts.size()); ++v) {
    std::vector<int> faces;
    for (const int h : net.WallsAt(v)) {
      if (!isDone(h)) continue;
      faces.push_back(sets.Find(h / 3));
      faces.push_back(sets.Find(net.Twin(h) / 3));
    }
    Groups groups(faces.size());
    for (size_t i = 0; i < faces.size(); ++i)
      for (size_t j = 0; j < faces.size(); ++j)
        if (faces[i] == faces[j] || i / 2 == j / 2) groups.Join(i, j);
    for (size_t i = 0; i < faces.size(); ++i)
      for (size_t j = 0; j < faces.size(); ++j)
        if (groups.Find(i) == groups.Find(j) &&
            (faces[i] != faces[j] || i == (j ^ 1)))
          met.insert({faces[i], faces[j]});
  }
  // The end of a fillet can be so slim that its edges pass for folds, but it is
  // known here where they lead.
  std::vector<char> isWay(left.size());
  for (size_t h = 0; h < left.size(); ++h)
    isWay[h] = plain.sharp[h] && left[h] < 0 &&
               (face[h / 3] < 0 || face[plain.Twin(h) / 3] < 0);
  std::vector<ByPair> at(part.verts.size());
  for (size_t h = 0; h < left.size(); ++h) {
    if (left[h] < 0) continue;
    const int twin = plain.Twin(h), f = face[h / 3], g = face[twin / 3];
    at[plain.Start(h)].insert({{{f, g}, left[h]}, {{g, f}, left[twin]}});
  }
  // The shortest way from a corner to one with one of these pairs. Coarse ones
  // have many bends. It goes on from this halfedge, with face f on its left.
  const auto findWay = [&](int from, const Pairs& to, int f, int source) {
    using Item = std::tuple<double, int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> todo;
    std::map<int, int> came;
    todo.push({0, from, -1});
    while (!todo.empty()) {
      auto [gone, v, h] = todo.top();
      todo.pop();
      if (!came.insert({v, h}).second) continue;
      bool isThere = false;
      if (v != from)
        for (const auto& pair : to) isThere |= at[v].count(pair) > 0;
      if (isThere) {
        for (; came[v] >= 0; v = plain.Start(came[v])) {
          const int x = came[v], twin = plain.Twin(x);
          const bool isLeft = face[x / 3] == f;
          left[isLeft ? x : twin] = source;
          left[isLeft ? twin : x] = net.Twin(source);
        }
        return;
      }
      for (const int x : plain.At(v))
        if (isWay[x])
          todo.push({gone + la::length(plain.Pos(plain.End(x)) - plain.Pos(v)),
                     plain.End(x), x});
    }
  };
  for (size_t v = 0; v < at.size(); ++v) {
    for (const auto& [pair, source] : at[v]) {
      const auto [f, other] = pair;
      Pairs to;
      bool areMeeting = false;
      for (auto it = met.lower_bound({other, -1});
           it != met.end() && it->first == other; ++it) {
        to.insert({f, it->second});
        areMeeting |= it->second != other && at[v].count({f, it->second}) > 0;
      }
      if (!areMeeting) findWay(v, to, f, source);
    }
  }
  return left;
}

// No bend at this corner is sharp, so the edge runs out into a smooth face, and
// the fillet to a point.
bool Job::Fades(const Net& net, const std::vector<Net::Sector>& around) const {
  std::vector<vec3> n;
  for (const auto& s : around) n.push_back(Normal(net, s.tris));
  for (const vec3& a : n)
    for (const vec3& b : n)
      if (la::dot(a, b) <= choices_.sharp) return false;
  return true;
}

// The planes that cut a tool to shape at a corner, and how far the tool has to
// go on before that.
std::pair<Planes, double> Job::EndPlanes(const Net& net,
                                         const std::vector<Net::Sector>& around,
                                         int h, vec3 out, double sign) const {
  const int q = around.size();
  Planes planes;
  if (q < 2 || (isAligned_ && Fades(net, around))) return {planes, 0};
  const int v = net.Start(h);
  const vec3 at = net.Pos(v);
  int i = 0;
  while (around[i].first != h) ++i;
  // Face i is on this edge's left, and the one before on its right.
  const int right = (i + q - 1) % q;
  std::set<int> skip = {i, right};
  const int looks[2][3] = {{i, (i + 1) % q, (i + 1) % q},
                           {right, right, (i + 2 * q - 2) % q}};
  for (const auto& [face, j, beyond] : looks) {
    // The next edge along a face that both share.
    const int other = around[j].first;
    if (!net.chosen[other] || net.convex[other] != net.convex[h]) continue;
    if (q == 2 || CornerAngle(net, v, around[face].tris) > kPi * (1 + kFine)) {
      // The edges turn away from each other: go on to the plane halfway.
      const vec3 n = Unit(-out - net.Dir(other));
      planes.push_back({n, la::dot(n, at)});
      skip.insert(beyond);
    }
  }
  const vec3 mine[2] = {Normal(net, around[i].tris),
                        Normal(net, around[right].tris)};
  for (int j = 0; j < q; ++j) {
    if (skip.count(j)) continue;
    std::set<int> seen;
    for (const int t : around[j].tris) {
      const vec3 n = net.n[t];
      if (!seen.insert(net.facet[t]).second) continue;
      if (la::dot(n, mine[0]) > kParallel || la::dot(n, mine[1]) > kParallel)
        continue;
      // A cut goes on a little into the open, and what is added a little into
      // the part.
      const double past = kOverlap * r_ / 2, d = la::dot(n, at);
      if (la::dot(n, out) > 0)
        planes.push_back({-n, -(d + (sign > 0 ? past : 0))});
      else
        planes.push_back({n, d - (sign > 0 ? 0 : past)});
    }
  }
  return {planes, planes.empty() ? 0 : kReach * r_};
}

double Job::CornerAngle(const Net& net, int v,
                        const std::vector<int>& tris) const {
  double sum = 0;
  for (const int t : tris) {
    int h = 3 * t;
    while (net.Start(h) != v) ++h;
    sum += Angle(la::dot(net.Dir(h), -net.Dir(Prev(h))));
  }
  return sum;
}

// The faces of these triangles, as far as they are near to these places, and
// those that turn away from them, where the ball comes round.
std::set<int> Job::Around(const Net& net, std::vector<int> from,
                          const std::vector<std::pair<vec3, double>>& centers,
                          double sign) const {
  const auto isNear = [&](int t) {
    const mat3 tri = net.Tri(t);
    for (const auto& [c, d] : centers)
      if (la::length(NearestInTriangle(tri, c) - c) < d) return true;
    return false;
  };
  std::set<int> tris(from.begin(), from.end());
  while (!from.empty()) {
    const int t = from.back();
    from.pop_back();
    for (int h = 3 * t; h < 3 * t + 3; ++h) {
      const int u = net.Twin(h) / 3;
      if (tris.count(u) ||
          (net.wall[h] && (net.convex[h] != 0) == (sign > 0)) || !isNear(u))
        continue;
      tris.insert(u);
      from.push_back(u);
    }
  }
  return tris;
}

// How far from the corner the ball touches both faces beside the edge, and
// nothing else.
double Job::Free(const Sheet& sheet, const std::vector<Slice>& slices) const {
  const std::vector<double> lengths = Lengths(slices);
  const double r = slices[0].r;
  std::vector<std::pair<double, double>> blocked;
  for (size_t i = 0; i + 1 < slices.size(); ++i) {
    // The contacts may be past the end of a face.
    const auto isOff = [&](double t) {
      for (const int side : {0, 1}) {
        const vec3 x = la::lerp(slices[i].at[side], slices[i + 1].at[side], t);
        bool isOn = false;
        for (const ivec3& tri : sheet.tris)
          isOn |= la::length(NearestInTriangle(sheet.Tri(tri), x) - x) <
                  kOverlap * r;
        if (!isOn) return true;
      }
      return false;
    };
    const bool isStart = isOff(0), isEnd = isOff(1);
    if (!isStart && !isEnd) continue;
    double off = isStart ? 0 : 1, on = isStart && isEnd ? 1 : 1 - off;
    for (int k = 0; k < 30 && isStart != isEnd; ++k) {
      const double t = (off + on) / 2;
      (isOff(t) ? off : on) = t;
    }
    const double at = la::lerp(lengths[i], lengths[i + 1], on);
    blocked.push_back({isStart ? lengths[i] : at, isEnd ? lengths[i + 1] : at});
  }
  for (const ivec3& t : sheet.tris) {
    const mat3 tri = sheet.Tri(t);
    for (size_t i = 0; i + 1 < slices.size(); ++i) {
      const vec3 c = slices[i].c, d = slices[i + 1].c - c;
      const auto gap = [&](double t) {
        const vec3 x = c + t * d;
        return la::length(NearestInTriangle(tri, x) - x);
      };
      const double length = lengths[i + 1] - lengths[i];
      if (length == 0 || gap(.5) - length / 2 > r) continue;
      // The distance to a triangle has one minimum along a line.
      double low = 0, high = 1;
      for (int k = 0; k < 60; ++k) {
        const double a = la::lerp(low, high, .45), b = la::lerp(low, high, .55);
        (gap(a) < gap(b) ? high : low) = gap(a) < gap(b) ? b : a;
      }
      const double best = (low + high) / 2;
      if (gap(best) > r * (1 - kOverlap)) continue;
      const double edge = r * (1 - kFine);
      double from = 0, to = 1, in = best;
      if (gap(0) > edge) {
        for (int k = 0; k < 40; ++k) {
          const double t = (from + in) / 2;
          (gap(t) > edge ? from : in) = t;
        }
      }
      in = best;
      if (gap(1) > edge) {
        for (int k = 0; k < 40; ++k) {
          const double t = (in + to) / 2;
          (gap(t) > edge ? to : in) = t;
        }
      }
      blocked.push_back({lengths[i] + from * length, lengths[i] + to * length});
    }
  }
  std::sort(blocked.begin(), blocked.end());
  double free = 0;
  for (const auto& [from, to] : blocked)
    if (from < free + kOverlap * r) free = std::max(free, to);
  return free;
}

// If the ball turns there from some edges to others, and there are faces that
// it does not touch.
bool Job::Turns(const Net& net, const std::vector<Net::Sector>& around,
                double sign) const {
  if (choices_.isChamfer) return false;
  size_t count = 0;
  for (const auto& s : around) {
    const bool isSame = (net.convex[s.first] != 0) == (sign > 0);
    if (net.chosen[s.first]) count += isSame;
    // The edges of the next round need plain ends to go on from.
    else if ((net.sharp[s.first] && isSame) ||
             (!later_.empty() && later_[s.first] >= 0))
      return false;
  }
  return count > 1 && count < around.size() && !Fades(net, around);
}

// Finds where the ball turns from one way to others, and how far each of them
// is in its reach there.
std::vector<Joint> Job::Joints(const Net& net, const Corners& corners,
                               std::vector<Way>& ways) const {
  std::vector<Joint> out;
  for (const double sign : {1.0, -1.0}) {
    std::vector<std::vector<std::pair<int, int>>> legs(corners.size());
    for (size_t i = 0; i < ways.size(); ++i)
      for (size_t e = 0; e < ways[i].ends.size(); ++e)
        if (ways[i].sign == sign)
          legs[net.Start(ways[i].ends[e])].push_back({i, e});
    Groups sets(corners.size());
    std::vector<char> isJoint(corners.size(), false);
    std::set<int> todo;
    for (size_t v = 0; v < corners.size(); ++v) {
      if (!Turns(net, corners[v], sign)) continue;
      isJoint[v] = true;
      todo.insert(v);
    }
    std::map<int, Joint> joints;
    while (!todo.empty()) {
      const int root = sets.Find(*todo.begin());
      todo.erase(todo.begin());
      Joint& joint = joints[root];
      joint = {};
      joint.sign = sign;
      for (size_t v = 0; v < corners.size(); ++v) {
        if (!isJoint[v] || sets.Find(v) != root) continue;
        joint.verts.push_back(v);
        Append(joint.legs, legs[v]);
      }
      joint.r =
          AtLength(ways[joint.legs[0].first].From(joint.legs[0].second), 0).r;
      const double r = joint.r;
      for (double reach = 4 * r;; reach *= 2) {
        std::vector<int> tris;
        std::vector<std::pair<vec3, double>> places;
        for (const int v : joint.verts) {
          for (const int h : net.At(v)) tris.push_back(h / 3);
          places.push_back({net.Pos(v), reach});
        }
        const Sheet sheet(net, Around(net, tris, places, sign), sign, 4 * r);
        double most = 0;
        for (const auto& [i, e] : joint.legs) {
          const int h = ways[i].ends[e];
          // As far as the ball stays the same.
          std::vector<Slice> slices = ways[i].From(e);
          while (slices.size() > 2 && std::abs(slices.back().r - r) > kFine * r)
            slices.pop_back();
          // Not just where that begins, since a ball with flat sides may touch
          // elsewhere there.
          ways[i].past[e] = Free(sheet, slices) + turn_ * r;
          const Slice s = AtLength(slices, ways[i].past[e]);
          most = std::max(most, la::length(s.c - net.Pos(net.Start(h))));
        }
        if (most + 2 * r < reach) break;
      }
      // No ball fits between two corners: they are one.
      for (const auto& [i, e] : joint.legs) {
        if (!ways[i].IsGone()) continue;
        const int v = net.Start(ways[i].ends[1 - e]);
        if (isJoint[v] && sets.Find(v) == root) continue;
        joints.erase(root);
        joints.erase(sets.Find(v));
        isJoint[v] = true;
        todo.insert(v);
        sets.Join(v, root);
        break;
      }
    }
    for (const auto& [root, joint] : joints) out.push_back(joint);
  }
  return out;
}

bool Job::IsSteady(const Joint& joint, const std::vector<Way>& ways) const {
  return std::all_of(
      joint.legs.begin(), joint.legs.end(), [&](const auto& leg) {
        const auto& [i, e] = leg;
        const double r = AtLength(ways[i].From(e), ways[i].past[e]).r;
        return std::abs(r - joint.r) < kFine * joint.r;
      });
}

// Leaves out what is in the reach of a ball that turns there.
void Job::Shorten(Way& way) const {
  const bool isGone = way.IsGone();
  for (const int e : {0, 1}) {
    if (isGone || way.past[e] < 0) continue;
    const std::vector<Slice> slices = way.From(e);
    const std::vector<double> lengths = Lengths(slices);
    std::vector<Slice> left = {AtLength(slices, way.past[e])};
    left[0].tan = left[0].way;
    for (size_t i = 0; i < slices.size(); ++i)
      if (lengths[i] > way.past[e] + kRound * r_) left.push_back(slices[i]);
    way.slices = e == 1 ? Backwards(left) : left;
  }
  if (isGone) way.slices.clear();
}

// What the ball cannot reach between the faces that meet at these corners, up
// to where it has only two of them beside it.
std::optional<Manifold> Job::Pocket(const Net& net, const Joint& joint,
                                    const std::vector<Way>& ways) {
  const double sign = joint.sign, r = joint.r;
  if (!IsSteady(joint, ways)) return {};
  struct Leg {
    int h;
    std::vector<Slice> slices;
    double past;
  };
  // The ball reaches no triangle that is further away.
  std::vector<Leg> legs;
  std::vector<std::pair<vec3, double>> centers;
  for (const auto& [i, end] : joint.legs) {
    const Way& way = ways[i];
    const Leg leg = {way.ends[end], way.From(end),
                     std::min(way.past[end], Lengths(way.slices).back())};
    if (!way.IsGone()) legs.push_back(leg);
    for (double x = 0;; x += r / 2) {
      const Slice s = AtLength(leg.slices, std::min(x, leg.past));
      centers.push_back({s.c, la::length(s.c - s.p) + 3 * r});
      if (x >= leg.past) break;
    }
  }
  const auto& verts = joint.verts;
  if (legs.empty()) return {};
  std::vector<int> from;
  for (const int v : verts)
    for (const int h : net.At(v)) from.push_back(h / 3);
  const std::set<int> tris = Around(net, from, centers, sign);
  const Sheet sheet(net, tris, sign, 4 * r);
  // The ball only touches a face with the side that looks at it. The rest of it
  // can be coarse. It is turned so that its circles are where the strips end,
  // if the faces are square to each other.
  const vec3 z = net.n[legs[0].h / 3];
  const vec3 x = Unit(la::cross(net.Dir(legs[0].h), z));
  const mat3x4 turn(mat3(x, la::cross(z, x), z), vec3(0.0));
  std::vector<vec3> looks;
  for (const int t : tris) looks.push_back(net.n[t]);
  if (sign < 0) {
    for (const int t : tris)
      for (int h = 3 * t; h < 3 * t + 3; ++h)
        if (net.wall[h] && !tris.count(net.Twin(h) / 3))
          looks.push_back(Unit(la::cross(net.Dir(h), net.n[t])));
  }
  const auto [middle, least] = Cap(looks);
  std::vector<vec3> rough, fine;
  for (const bool isFine : {false, true}) {
    const int segments = isFine ? choices_.segments : 8;
    const Surface whole(Manifold::Sphere(r, {segments}).Transform(turn));
    for (const vec3& v : whole.verts)
      if (!isFine)
        rough.push_back(v);
      else if (la::dot(v, -sign * middle) > (least - 2 * turn_) * r)
        fine.push_back(v);
  }
  const Manifold whole = sheet.Sweep(rough, fine, 2 * turn_);
  // The ball leaves what is between the faces and the lines where it touches
  // two of them. Both are a little too thick, to leave no gap where they touch.
  Sheet lines{Surface(whole)};
  std::vector<std::vector<int>> linesAt(lines.verts.size());
  for (size_t i = 0; i < lines.lines.size(); ++i)
    for (const int v : {lines.lines[i].first, lines.lines[i].second})
      linesAt[v].push_back(i);
  // The path of the ball from one of the edges round the corner to the others.
  struct Step {
    int line;
    bool isBack;  // from its second end to the first one
    vec3 at, from;
    bool isLeaving;
  };
  std::vector<Step> next;
  std::vector<vec3> path;  // the ends of each piece
  std::vector<char> isDone(2 * lines.lines.size(), false);
  for (const Leg& leg : legs) {
    const Slice s = AtLength(leg.slices, leg.past);
    double least = kInf;
    int best = -1;
    for (size_t i = 0; i < lines.lines.size(); ++i) {
      if (lines.bends[i] < kRound) continue;
      const vec3 a = lines.verts[lines.lines[i].first];
      const vec3 d = lines.verts[lines.lines[i].second] - a;
      const double gap = la::length(a + Along(a, d, s.c) * d - s.c);
      if (gap >= least) continue;
      least = gap;
      best = i;
    }
    if (best < 0) continue;
    // The path starts here, so split the line.
    const int first = lines.lines[best].first, mid = lines.verts.size();
    const vec3 a = lines.verts[first];
    const vec3 d = lines.verts[lines.lines[best].second] - a;
    const vec3 at = a + Along(a, d, s.c) * d;
    lines.verts.push_back(at);
    lines.lines[best].first = mid;
    lines.lines.push_back({first, mid});
    lines.bends.push_back(lines.bends[best]);
    linesAt.push_back({best, static_cast<int>(lines.lines.size()) - 1});
    for (int& i : linesAt[first])
      if (i == best) i = lines.lines.size() - 1;
    const bool isAhead = la::dot(d, s.way) > 0;
    const int out = isAhead ? best : lines.lines.size() - 1;
    isDone.resize(2 * lines.lines.size(), false);
    isDone[2 * out] = isDone[2 * out + 1] = true;
    next.push_back({linesAt[mid][isAhead], isAhead, at, at, false});
    // A little more, to be sure to meet the strip.
    std::vector<std::pair<int, int>> more = {{out, mid}};
    std::set<int> isMore = {out};
    while (!more.empty()) {
      const auto [i, v] = more.back();
      more.pop_back();
      const auto [a, b] = lines.lines[i];
      const int to = a == v ? b : a;
      vec3 end = lines.verts[to];
      const double length = la::length(end - lines.verts[v]);
      const double left = r / 5 - la::length(lines.verts[v] - at);
      if (length > left)
        end = la::lerp(lines.verts[v], end, left / length);
      else
        for (const int k : linesAt[to])
          if ((lines.bends[k] > .02 || length < kOverlap * r) &&
              isMore.insert(k).second)
            more.push_back({k, to});
      path.push_back(lines.verts[v]);
      path.push_back(end);
    }
  }
  // What stops the pocket where it goes on along an edge.
  std::vector<Manifold> stops;
  const auto stop = [&](const Slice& s) {
    const vec3 tip = Tip(s, 5), center = (tip + s.at[0] + s.at[1]) / 3.0;
    std::vector<vec3> slab;
    for (const double x : {1, 2}) {
      const vec3 at = kOverlap * r * x * s.way;
      slab.push_back(at + tip + r / 5 * Unit(tip - center));
      for (const vec3& v : s.at)
        for (const double y : {-.1, s.bulge / r})
          slab.push_back(at + v + y * (v - s.c) + r / 5 * Unit(v - center));
    }
    stops.push_back(Manifold::Hull(slab));
  };
  for (const Leg& leg : legs) stop(AtLength(leg.slices, leg.past));
  // The ball goes on from there wherever it touches two things, but not far
  // along a crease between two others of the faces.
  const auto isOurs = [&](vec3 x) {
    for (const auto& [i, end] : joint.legs) {
      const std::vector<Slice>& slices = ways[i].slices;
      for (size_t k = 0; k + 1 < slices.size(); ++k) {
        const vec3 a = slices[k].p, d = slices[k + 1].p - a;
        if (la::length(a + Along(a, d, x) * d - x) < .05 * r) return true;
      }
    }
    return false;
  };
  while (!next.empty()) {
    Step step = next.back();
    next.pop_back();
    if (isDone[2 * step.line + step.isBack]) continue;
    isDone[2 * step.line + step.isBack] = true;
    const auto [a, b] = lines.lines[step.line];
    const int to = step.isBack ? a : b;
    const vec3 start = step.at, way = Unit(lines.verts[to] - start);
    bool isStopped = false;
    while (!isStopped) {
      const double left = la::dot(lines.verts[to] - step.at, way);
      if (left < kOverlap * r) break;
      // What the ball touches there.
      Slice s;
      s.r = r;
      s.way = way;
      s.c = step.at + std::min(left, r / 10) * way;
      std::vector<std::pair<vec3, int>> at;
      for (size_t t = 0; t < sheet.tris.size(); ++t) {
        const vec3 q = NearestInTriangle(sheet.Tri(sheet.tris[t]), s.c);
        if (la::length(q - s.c) < r * (1 + kOverlap)) at.push_back({q, t});
      }
      double wide = 0;
      for (const auto& [p, t] : at)
        for (const auto& [q, u] : at)
          if (la::length(p - q) > wide) {
            wide = la::length(p - q);
            s.at[0] = p;
            s.at[1] = q;
          }
      if (wide < .02 * r) {
        path.push_back(start);
        path.push_back(step.at);
        isStopped = true;
        break;
      }
      s.p = (s.at[0] + s.at[1]) / 2.0;
      const vec3 tip = Tip(s, 0);
      bool isCrease[2] = {false, false};
      for (const auto& [q, t] : at)
        for (const int k : {0, 1})
          isCrease[k] |=
              la::length(q - s.at[k]) < 10 * kOverlap * r &&
              la::length(NearestInTriangle(sheet.Tri(sheet.tris[t]), tip) -
                         tip) < .02 * r;
      const bool isLeaving = isCrease[0] && isCrease[1] && !isOurs(tip);
      if (isLeaving && !step.isLeaving) step.from = step.at;
      step.isLeaving = isLeaving;
      if (isLeaving && la::length(s.c - step.from) > .09 * r) {
        stop(s);
        path.push_back(start);
        path.push_back(s.c + 3 * kOverlap * r * way);
        isStopped = true;
        break;
      }
      step.at += std::min(left, isLeaving ? r / 10 : r / 4) * way;
    }
    if (isStopped) continue;
    path.push_back(start);
    path.push_back(lines.verts[to]);
    isDone[2 * step.line + !step.isBack] = true;
    for (const int i : linesAt[to]) {
      const bool isBack = lines.lines[i].second == to;
      const double length = la::length(lines.verts[lines.lines[i].first] -
                                       lines.verts[lines.lines[i].second]);
      if (lines.bends[i] > .02 || length < kOverlap * r)
        next.push_back({i, isBack, lines.verts[to], step.from, step.isLeaving});
    }
  }
  std::vector<vec3> points = rough;
  Append(points, fine);
  for (vec3& v : points) v *= -(1 + kFine);
  const auto grow = [&](double by) {
    std::vector<vec3> tips;
    for (const int i : {0, 1, 2})
      for (const double x : {-by, by}) {
        tips.push_back(vec3(0.0));
        tips.back()[i] = x * r;
      }
    return tips;
  };
  const Manifold ball = Manifold::Hull(points);
  const Manifold space = whole.AsOriginal();
  stops.insert(stops.begin(), {space, sheet.Sweep(grow(kFine))});
  const size_t numStops = stops.size();
  std::vector<Manifold> kept;
  // If it is not closed, more of the lines around these are needed.
  double wide = 0;
  // The edges in it. What is on the other side of the faces does not count.
  std::vector<std::pair<vec3, vec3>> edges;
  for (const auto& [i, end] : joint.legs) {
    const std::vector<Slice> slices = ways[i].From(end);
    const std::vector<double> lengths = Lengths(slices);
    const double to = ways[i].past[end] + r / 5;
    for (size_t k = 0; k + 1 < slices.size() && lengths[k] < to; ++k)
      edges.push_back(
          {slices[k].p, AtLength(slices, std::min(lengths[k + 1], to)).p});
  }
  bool isClosed = false;
  for (; !isClosed && wide < 4; wide = 2 * wide + 1) {
    kept.clear();
    std::vector<char> isMet(legs.size(), false);
    Sheet ways = lines;
    ways.lines.clear();
    for (size_t i = 0; i < path.size(); i += 2) {
      int ends[2];
      for (const int k : {0, 1}) {
        const auto same =
            std::find(ways.verts.begin(), ways.verts.end(), path[i + k]);
        ends[k] = same - ways.verts.begin();
        if (same == ways.verts.end()) ways.verts.push_back(path[i + k]);
      }
      if (ends[0] != ends[1]) ways.lines.push_back({ends[0], ends[1]});
    }
    for (size_t i = 0; wide > 0 && i < lines.lines.size(); ++i) {
      if (lines.bends[i] < .02 || (isDone[2 * i] && isDone[2 * i + 1]))
        continue;
      const vec3 a = lines.verts[lines.lines[i].first];
      const vec3 d = lines.verts[lines.lines[i].second] - a;
      for (const vec3& x : path)
        if (la::length(a + Along(a, d, x) * d - x) < wide * r) {
          ways.lines.push_back(lines.lines[i]);
          break;
        }
    }
    if (ways.lines.size() > kMostLines) return {};
    stops.resize(numStops);
    ways.SweepLines(points, stops);
    for (const Manifold& part :
         Manifold::BatchBoolean(stops, OpType::Subtract).Decompose()) {
      const Surface surface(part);
      bool isAt = false, isOpen = false;
      for (size_t t = 0; t < surface.NumTri(); ++t)
        isOpen |= surface.OriginalID(t) == space.OriginalID();
      if (isOpen) continue;
      const double close = 100 * kFine * r;
      for (const vec3& p : surface.verts) {
        if (std::none_of(edges.begin(), edges.end(), [&](const auto& edge) {
              const auto& [a, b] = edge;
              return la::length(a + Along(a, b - a, p) * (b - a) - p) < close;
            }))
          continue;
        isAt = true;
        for (size_t i = 0; i < legs.size(); ++i) {
          const vec3 at = AtLength(legs[i].slices, legs[i].past).p;
          if (la::length(p - at) < r / 5) isMet[i] = true;
        }
      }
      if (isAt)
        kept.push_back(part.MinkowskiSum(Manifold::Hull(grow(3 * kFine))));
    }
    isClosed =
        std::all_of(isMet.begin(), isMet.end(), [](char x) { return x; });
  }
  if (!isClosed) return {};
  return Manifold::BatchBoolean(kept, OpType::Add);
}

// Points on the ball between three directions, with the same number of them
// along each side.
void AddBallPatch(std::vector<vec3>& out, vec3 a, vec3 b, vec3 c, int k) {
  const auto one = [k](vec3 p, vec3 q, vec3 s, int wp, int wq, int ws) {
    if (wp + wq == 0) return s;
    const double t = static_cast<double>(ws) / k;
    return Slerp(Slerp(p, s, t), Slerp(q, s, t),
                 static_cast<double>(wq) / (wp + wq));
  };
  for (int i = 0; i <= k; ++i)
    for (int j = 0; j <= i; ++j)
      out.push_back(Unit(one(a, b, c, k - i, i - j, j) +
                         one(b, c, a, i - j, j, k - i) +
                         one(c, a, b, j, k - i, i - j)));
}

// All edges at v are rounded: move its faces in by r, and put a ball wherever
// three of them meet. This gives points on the balls. Without a ball it is
// where the cuts on both sides of each face meet.
std::vector<vec3> Job::CornerPoints(Net& net, int v,
                                    const std::vector<Net::Sector>& around,
                                    double sign) {
  const vec3 at = net.Pos(v);
  std::vector<vec3> n, points;
  for (const auto& s : around) n.push_back(sign * Normal(net, s.tris));
  const int q = n.size();
  if (choices_.hasDistances) {
    std::vector<vec3> x;
    for (const auto& s : around) {
      const vec3 a = net.Dir(s.first), b = net.Dir(s.last);
      const double sine = la::length(la::cross(a, b));
      if (sine < kRound) {
        hasFailed_ = true;
        return points;
      }
      x.push_back(
          (a * SizeAt(net, s.last, at).y + b * SizeAt(net, s.first, at).x) /
          sine);
      points.push_back(at + x.back() - 3 * kFine * r_ * n[points.size()]);
    }
    for (int i = 0; i < q; ++i) {
      const vec3 d = net.Dir(around[i].first);
      net.reach[around[i].first] =
          std::max(la::dot(x[i], d), la::dot(x[(i + q - 1) % q], d));
    }
    return points;
  }
  const double r = SizeAt(net, around[0].first, at).x;
  std::map<std::vector<int>, vec3> centers;
  for (int i = 0; i < q; ++i) {
    for (int j = i + 1; j < q; ++j) {
      for (int k = j + 1; k < q; ++k) {
        const mat3 m(n[i], n[j], n[k]);
        if (std::abs(la::determinant(m)) < 1e-9) continue;
        const vec3 x = la::mul(la::inverse(la::transpose(m)), vec3(-r));
        std::vector<int> touches;
        bool isInside = true;
        for (int l = 0; l < q; ++l) {
          const double d = la::dot(n[l], x) + r;
          isInside &= d < kRound * r;
          if (std::abs(d) < kRound * r) touches.push_back(l);
        }
        if (isInside) centers[touches] = x;
      }
    }
  }
  for (const auto& [touches, x] : centers) {
    // It cuts just deeper than the strips that it meets.
    std::vector<vec3> patch;
    vec3 mid(0.0);
    for (const int i : touches) mid += n[i];
    const int m = touches.size();
    if (choices_.isChamfer) {
      for (const int i : touches) patch.push_back(n[i]);
    } else if (m == 3) {
      AddBallPatch(patch, n[touches[0]], n[touches[1]], n[touches[2]], strips_);
    } else {
      for (int i = 0; i < m; ++i)
        AddBallPatch(patch, n[touches[i]], n[touches[(i + 1) % m]], Unit(mid),
                     strips_);
    }
    for (const vec3& p : patch)
      points.push_back(at + x + r * (1 - 3 * kFine) * p);
  }
  for (int i = 0; i < q; ++i) {
    const int h = around[i].first;
    double most = -kInf;
    for (const auto& [touches, x] : centers) {
      const auto has = [&t = touches](int j) {
        return std::find(t.begin(), t.end(), j) != t.end();
      };
      if (has(i) && has((i + q - 1) % q))
        most = std::max(most, la::dot(x, net.Dir(h)));
    }
    if (most > -kInf) net.reach[h] = most;
  }
  return points;
}

// The tool for a corner where all edges are rounded.
Manifold Job::Ball(const Net& net, int v,
                   const std::vector<Net::Sector>& around, double sign,
                   std::vector<vec3> points) {
  const vec3 at = net.Pos(v);
  std::vector<vec3> n;
  for (const auto& s : around) n.push_back(sign * Normal(net, s.tris));
  if (points.empty()) {
    if (!Fades(net, around)) hasFailed_ = true;
    return {};
  }
  // The tool is all between the balls and a point just outside the corner: what
  // of them can be seen from there, and flat sides from its outline. The corner
  // has to be right between that point and the balls, however much it leans.
  vec3 way(0.0);
  for (const vec3& p : points) way += p - at;
  way = Unit(way);
  double height = 1;
  for (const vec3& a : n) height = std::min(height, -la::dot(a, way));
  vec3 tip = at - kOverlap * r_ / std::max(height, kOverlap) * way;
  // The sides begin just under the faces. There they first go straight out, or
  // they would leave a film on the faces.
  const auto over = [&](vec3 p) {
    const double up = 4 * kFine * r_;
    vec3 out = p;
    for (const vec3& a : n)
      if (la::dot(a, p - at) > -up) out += up * a;
    return out;
  };
  const Manifold behind = Manifold::Hull(points);
  if (std::abs(behind.Volume()) < kRound * r_ * r_ * r_) {  // a flat corner
    for (size_t i = points.size(); i-- > 0;) points.push_back(over(points[i]));
    points.push_back(tip);
    return Manifold::Hull(points);
  }
  const Surface hull(behind);
  std::vector<vec3> verts = hull.verts;
  std::vector<char> isSeen(hull.NumTri());
  for (size_t t = 0; t < hull.NumTri(); ++t) {
    const mat3 p = hull.Tri(t);
    isSeen[t] = la::dot(la::cross(p[1] - p[0], p[2] - p[0]), tip - p[0]) > 0;
  }
  std::vector<int> top(verts.size());
  for (size_t i = 0; i < top.size(); ++i) {
    const vec3 p = over(verts[i]);
    top[i] = static_cast<int>(p == verts[i] ? i : verts.size());
    if (p != verts[i]) verts.push_back(p);
  }
  const int last = verts.size();
  verts.push_back(tip);
  std::vector<ivec3> tris;
  for (size_t h = 0; h < hull.start.size(); ++h) {
    if (!isSeen[h / 3]) continue;
    const int a = hull.start[h], b = hull.End(h);
    if (h % 3 == 0) tris.push_back({b, a, hull.start[h + 2]});
    if (isSeen[hull.twin[h] / 3]) continue;
    if (top[b] != b) tris.push_back({a, b, top[b]});
    if (top[a] != a) tris.push_back({a, top[b], top[a]});
    tris.push_back({top[a], top[b], last});
  }
  Manifold tool = ClosedMesh(verts, tris);
  // If the corner leans so much that a ball lies behind the end of an edge,
  // then the strip begins at the ball.
  for (const auto& s : around) {
    const vec3 edge = net.Dir(s.first);
    const double reach = net.reach[s.first];
    if (reach < 0)
      tool = tool.TrimByPlane(-edge, kFine * r_ - reach - la::dot(at, edge));
  }
  return tool;
}

// The ball that touches both sides, in the plane through p, with its center
// near c.
template <typename S>
bool Job::RestOn(const S& sideA, const S& sideB, vec3 p, vec3 tan, double r,
                 vec3& c, Near (&close)[2]) const {
  double miss[3], most = kInf;
  for (int i = 0; i < 60; ++i) {
    close[0] = sideA.Nearest(c);
    close[1] = sideB.Nearest(c);
    miss[0] = close[0].distance - r;
    miss[1] = close[1].distance - r;
    miss[2] = la::dot(c - p, tan);
    most = 0;
    for (const double m : miss) {
      if (!std::isfinite(m)) return false;  // as on a face without any width
      most = std::max(most, std::abs(m));
    }
    if (most < 1e-3 * kRound * r) break;
    const vec3 rows[3] = {close[0].dir, close[1].dir, tan};
    const vec3 step = LeastSquares(rows, miss, 3, 1e-15);
    c -= step * std::min(1.0, r / 3 / std::max(la::length(step), 1e-300));
  }
  return most < kRound * r;
}

// The ball in the plane square to the edge at p.
Slice Job::Section(const Net& net, const std::array<int, 2>& ends, int ha,
                   int hb, vec3 p, vec3 tan, vec3 na, vec3 nb, double sign,
                   const std::array<bool, 2>& rest, double r) {
  Side sides[2] = {Side(net, ha, p, tan), Side(net, hb, p, tan)};
  // Enough if both faces are flat.
  const double open = 1 + la::dot(na, nb);
  const double first =
      r + r * std::sqrt(std::max(0.0, 2 - open) / std::max(open, kRound));
  double reach[2] = {first, first}, real[2];
  Slice s;
  s.p = p;
  s.tan = tan;
  s.r = r;
  Near close[2];
  while (true) {
    for (const int i : {0, 1}) {
      Side& side = sides[i];
      if (!side.Reach(reach[i])) {
        hasFailed_ = true;
        return s;
      }
      real[i] = side.length;
      if (!side.isDone) continue;
      // Beyond the face's end it goes straight on: at the edge's own ends,
      // where the tool is cut to shape later, and for a cut, which does no harm
      // where there is nothing.
      if ((sign > 0 && !rest[i]) || net.EndsAt(side.wall, ends))
        side.GoOn(reach[i]);
    }
    // Newton's method for the center that is r from both sides.
    bool isFound = false;
    for (const double start : {1.0, .5, .25, 1.5}) {
      s.c = p - sign * start * r * (na + nb) / std::max(open, kRound);
      isFound = RestOn(sides[0], sides[1], p, tan, r, s.c, close);
      if (isFound) break;
    }
    if (!isFound) {
      hasFailed_ = true;
      return s;
    }
    // The ball cannot touch anything more than r past its contact.
    bool isShort = false;
    for (const int i : {0, 1}) {
      if (sides[i].isDone || sides[i].length >= close[i].along + r) continue;
      isShort = true;
      reach[i] = std::max(reach[i], 2 * (close[i].along + r));
    }
    if (!isShort) break;
  }
  for (const int i : {0, 1}) {
    s.at[i] = close[i].at;
    s.along[i] = close[i].along;
    s.isOn[i] = close[i].along <= real[i] + kRound * r;
    s.contact[i] = sides[i].Where(close[i].at);
    s.bulge = std::max(s.bulge, sides[i].Bulge(Unit(close[i].at - s.c),
                                               close[i].at, close[i].along));
  }
  return s;
}

// Two points in the plane square to the edge at p, each at its distance from
// the line of the edge.
Slice Job::FlatSection(const Net& net, const std::array<int, 2>& ends, int ha,
                       int hb, vec3 p, vec3 tan, double sign,
                       const std::array<bool, 2>& rest, vec2 size) {
  Slice s;
  s.p = p;
  s.tan = tan;
  s.r = 0;
  const vec3 edge = net.Dir(ha);
  for (const int i : {0, 1}) {
    Side side(net, i == 0 ? ha : hb, p, tan);
    // A bit more, so that a crease there is not the end.
    if (!side.ReachFrom(edge, size[i] * (1 + kFine))) {
      hasFailed_ = true;
      return s;
    }
    if (side.isDone && ((sign > 0 && !rest[i]) || net.EndsAt(side.wall, ends)))
      side.GoOn(2 * size[i]);
    const Near at = side.AtDistance(edge, size[i]);
    s.at[i] = at.at;
    s.along[i] = at.along;
    s.isOn[i] = at.along <= side.length + kRound * r_;
    s.contact[i] = side.Where(at.at);
    // Out of the part, or into it for one that is added.
    s.out[i] = (i == 0 ? sign : -sign) * Unit(la::cross(tan, at.dir));
    s.bulge = std::max(s.bulge, side.Bulge(s.out[i], at.at, at.along));
  }
  s.c = (s.at[0] + s.at[1]) / 2.0;
  s.arc = {s.at[0], s.at[1]};
  return s;
}

// Slices all along an edge, close enough to notice each facet that the ball
// comes to.
std::vector<Slice> Job::Sections(const Net& net, const std::vector<int>& path,
                                 bool isClosed, double sign,
                                 const std::array<bool, 2>& rest) {
  const int n = path.size();
  std::array<int, 2> ends = {-1, -1};
  if (!isClosed) ends = {net.Start(path[0]), net.End(path.back())};
  std::vector<vec3> d, na, nb;
  for (const int h : path) {
    d.push_back(net.Dir(h));
    na.push_back(net.n[h / 3]);
    nb.push_back(net.n[net.Twin(h) / 3]);
  }
  // At the start of piece i, shared with the one before.
  const auto corner = [&](const std::vector<vec3>& x, int i) {
    if (isClosed || (0 < i && i < n))
      return Unit(x[i % n] + x[(i + n - 1) % n]);
    return x[std::min(i, n - 1)];
  };
  const auto isSame = [](const Slice& x, const Slice& y) {
    return x.contact[0] == y.contact[0] && x.contact[1] == y.contact[1];
  };
  // The size at each distance along the path. Next to a round corner it is that
  // of the corner, so the rest of it has to fit in between.
  std::vector<double> places = {0};
  for (const int h : path)
    places.push_back(places.back() +
                     la::length(net.Pos(net.End(h)) - net.Pos(net.Start(h))));
  const double before = isClosed ? 0 : std::max(0.0, net.reach[path[0]]);
  const double after =
      isClosed ? 0 : std::max(0.0, net.reach[net.Twin(path.back())]);
  const auto sizeAt = [&](double x) {
    if (!choices_.sizeAt) return vec2(r_);
    const double total = places.back();
    x = total *
        la::clamp((x - before) / std::max(total - before - after, 1e-300), 0.0,
                  1.0);
    int i = 0;
    while (i + 1 < n && places[i + 1] <= x) ++i;
    const double u =
        (x - places[i]) / std::max(places[i + 1] - places[i], 1e-300);
    vec2 size = SizeAt(net, path[i],
                       la::lerp(net.Pos(net.Start(path[i])),
                                net.Pos(net.End(path[i])), std::min(u, 1.0)));
    if (isClosed) return size;
    const vec2 steady[2] = {net.steady[path[0]],
                            net.steady[net.Twin(path.back())]};
    for (const int e : {0, 1}) {
      const double from = steady[e].y;
      const double to = std::min(2 * from, total - steady[1 - e].y);
      const double t = la::clamp(
          ((e == 0 ? x : total - x) - from) / std::max(to - from, 1e-300), 0.0,
          1.0);
      if (steady[e].x > 0)
        size = la::lerp(vec2(steady[e].x), size, t * t * (3 - 2 * t));
    }
    return size;
  };
  std::vector<Slice> out;
  std::optional<Slice> last;
  for (int i = 0; i < n; ++i) {
    const int h = path[i], twin = net.Twin(h);
    const vec3 a = net.Pos(net.Start(h)), b = net.Pos(net.End(h));
    const double length = la::length(b - a);
    const vec3 t0 = corner(d, i), t1 = corner(d, i + 1);
    const vec3 a0 = corner(na, i), a1 = corner(na, i + 1);
    const vec3 b0 = corner(nb, i), b1 = corner(nb, i + 1);
    const double eps = std::min(kRound * r_ / length, kFine);
    const auto at = [&](double t) {
      // Not at the very end, so that the walk starts in the triangles of this
      // piece.
      const vec3 p = a + (b - a) * la::clamp(t, eps, 1 - eps);
      const vec3 tan = Unit(la::lerp(t0, t1, t));
      const vec3 left = Unit(la::lerp(a0, a1, t));
      const vec3 right = Unit(la::lerp(b0, b1, t));
      const vec2 size = sizeAt(places[i] + t * length);
      Slice s = choices_.hasDistances
                    ? FlatSection(net, ends, h, twin, p, tan, sign, rest, size)
                    : Section(net, ends, h, twin, p, tan, left, right, sign,
                              rest, size.x);
      s.p = a + (b - a) * t;
      // Where the size changes, a slice that is not quite in its place would
      // leave a step at the end of the edge.
      if (choices_.sizeAt) {
        for (vec3* v : {&s.c, &s.at[0], &s.at[1]}) *v += s.p - p;
        for (vec3& v : s.arc) v += s.p - p;
      }
      return s;
    };
    // Adds x, and what has to be between x and y.
    const std::function<void(double, const Slice&, double, const Slice&)>
        split = [&](double t, const Slice& x, double u, const Slice& y) {
          const double mid = (t + u) / 2, gap = (u - t) * length;
          const bool isClose = gap < step_ / 32;
          bool isNear;
          if (choices_.hasDistances)
            // A crease needs a slice right there.
            isNear = gap < kRound * r_ || (x.contact[0].Shares(y.contact[0]) &&
                                           x.contact[1].Shares(y.contact[1]) &&
                                           (isClose || !IsTwisted(x, y)));
          else
            isNear = isClose ||
                     ((isAligned_ ||
                       std::max(std::abs(x.along[0] - y.along[0]),
                                std::abs(x.along[1] - y.along[1])) < step_) &&
                      net.Linked(x.contact[0], y.contact[0]) &&
                      net.Linked(x.contact[1], y.contact[1]));
          if (isNear && !isClose && choices_.sizeAt) {
            // The size changes in a straight line.
            const auto size = [&](double w) {
              return sizeAt(places[i] + w * length);
            };
            isNear = la::maxelem(la::abs(size(t) + size(u) - 2.0 * size(mid))) <
                     2 * kFine * r_;
          }
          if (hasFailed_ || isNear) {
            out.push_back(x);
            return;
          }
          const Slice z = at(mid);
          split(t, x, mid, z);
          split(mid, z, u, y);
        };
    const int count = static_cast<int>(std::ceil(length / step_)) + 1;
    std::vector<double> ts;
    for (int j = 0; j < count; ++j)
      ts.push_back(static_cast<double>(j) / (count - 1));
    if (count > 3 && !choices_.sizeAt) {
      // Along flat faces nothing changes, so that the slices at both ends of a
      // clear stretch are enough.
      const double level = std::min(la::dot(na[i], nb[i]),
                                    std::min(la::dot(a0, b0), la::dot(a1, b1)));
      const double reach = (r_ + r_ * std::sqrt(std::max(0.0, 1 - level) /
                                                std::max(1 + level, kRound))) *
                           (1 + kFine);
      // A slice that leans meets the face further along.
      const double lean = std::min(la::dot(t0, d[i]), la::dot(t1, d[i]));
      const double margin =
          step_ + reach * std::sqrt(std::max(0.0, 1 - lean * lean)) /
                      std::max(lean, kRound);
      std::vector<char> isClear(count, true);
      for (const int x : {h, twin}) {
        for (const auto& [from, to] : net.Blocked(x, reach)) {
          for (int j = 0; j < count; ++j) {
            const double y = length * (x == h ? ts[j] : 1 - ts[j]);
            if (y > from - margin && y < to + margin) isClear[j] = false;
          }
        }
      }
      isClear[0] = isClear[count / 2] = isClear[count - 1] = false;
      std::vector<double> some;
      for (int j = 0; j < count; ++j)
        if (!isClear[j] || !isClear[j - 1] || !isClear[j + 1])
          some.push_back(ts[j]);
      ts = std::move(some);
    }
    std::vector<Slice> row;
    for (const double t : ts) {
      row.push_back(at(t));
      if (hasFailed_) return out;
    }
    if (isAligned_ && last && !isSame(*last, row[0])) out.push_back(*last);
    last = row.back();
    for (size_t j = 0; j + 1 < ts.size(); ++j)
      split(ts[j], row[j], ts[j + 1], row[j + 1]);
    if (hasFailed_) return out;
  }
  if (!isClosed || (isAligned_ && !isSame(*last, out[0]))) out.push_back(*last);
  return isAligned_ ? out : Straightened(out);
}

// Leaves out those that lie straight between their neighbors.
std::vector<Slice> Job::Straightened(const std::vector<Slice>& slices) const {
  std::vector<Slice> out = {slices[0]};
  for (size_t i = 1; i + 1 < slices.size(); ++i) {
    const Slice &x = out.back(), &y = slices[i], &z = slices[i + 1];
    const double u =
        la::length(y.p - x.p) / std::max(la::length(z.p - x.p), 1e-300);
    if (OffLine({x.c, x.at[0], x.at[1]}, {y.c, y.at[0], y.at[1]},
                {z.c, z.at[0], z.at[1]}, u) > kRound * r_ ||
        la::maxelem(la::abs(la::lerp(x.p, z.p, u) - y.p)) > kRound * r_ ||
        (choices_.hasDistances && IsTwisted(x, z)))
      out.push_back(y);
  }
  out.push_back(slices.back());
  return out;
}

// Whether two triangles between these slices are too far from the twisted face
// that goes straight from each to the other, or make a crease in it.
bool Job::IsTwisted(const Slice& x, const Slice& y) const {
  const vec3 a = x.at[0] - x.at[1], b = y.at[0] - y.at[1];
  const double off =
      std::abs(la::dot(a - b, Unit(la::cross(a + b, y.p - x.p))));
  return off > std::min(4 * sagitta_, kUneven / 4 * la::length(a + b));
}

// A value of the slices at places that never go down.
template <typename T>
T Interpolate(const std::vector<double>& places, const Slice* slices,
              T Slice::* of, double x) {
  const int last = places.size() - 1;
  const int j =
      std::upper_bound(places.begin(), places.end(), x) - places.begin() - 1;
  if (j < 0) return slices[0].*of;
  if (j >= last) return slices[last].*of;
  return la::lerp(slices[j].*of, slices[j + 1].*of,
                  (x - places[j]) / (places[j + 1] - places[j]));
}

// Where one side goes from one facet to the next. Where that cannot be told,
// the slices stay as they are.
void Job::AddChanges(const Net& net, const std::vector<Slice>& slices, int side,
                     std::vector<Change>& out,
                     std::vector<char>& isPlain) const {
  const int n = slices.size();
  const auto in = [&](int i) { return slices[i].contact[side]; };
  const auto isShared = [&](int f, int g) {
    const auto [a, b] = net.Shared(f, g);
    return a < b;
  };
  const auto go = [&](int i, int j, int f, int g) {
    if (net.Same(f, g)) return;
    const std::vector<int> way = net.Route(f, g);
    if (way.empty()) isPlain[i] = isPlain[j] = true;
    for (size_t k = 1; k < way.size(); ++k)
      out.push_back({side, way[k - 1], way[k], i, j});
  };
  int last = -1;  // the facet that the side is in by now
  for (int i = 0; i < n; ++i) {
    const Contact now = in(i);
    if (now.count == 0) {
      isPlain[i] = true;
      last = -1;
      continue;
    }
    int j = i, f = now.facet[0], g = f;
    if (now.count == 2) {  // on the crease between two facets
      g = now.facet[1];
      const auto isHere = [&](const Contact& x) {
        return x.count == 2 && x.Has(f) && x.Has(g);
      };
      while (j + 1 < n && isHere(in(j + 1))) ++j;
      const Contact after = j + 1 < n ? in(j + 1) : Contact();
      bool isTurned;
      if (last == f || last == g) {
        isTurned = last == g;
      } else if (after.Has(f) || after.Has(g)) {
        isTurned = after.Has(f);
      } else if (last >= 0) {
        isTurned = isShared(last, g) && !isShared(last, f);
      } else {
        bool isNear[2] = {false, false};
        for (int k = 0; k < after.count; ++k) {
          isNear[0] |= isShared(f, after.facet[k]);
          isNear[1] |= isShared(g, after.facet[k]);
        }
        isTurned = isNear[0] && !isNear[1];
      }
      if (isTurned) std::swap(f, g);
    }
    if (last >= 0) go(i - 1, i, last, f);
    if (f != g) {
      if (0 < i && j < n - 1)
        go(i, j, f, g);
      else
        isPlain[i] = isPlain[j] = true;
    }
    i = j;
    last = g;
  }
}

// The point near this one that is that far from the planes of up to four
// facets, and less by the slope times the way to it.
vec3 Job::Meet(const Net& net, std::initializer_list<int> facets, vec3 close,
               double off, vec3 slope) const {
  vec3 rows[4];
  double d[4];
  int n = 0;
  for (const int* f = facets.begin(); f < facets.end(); ++f) {
    if (std::find(facets.begin(), f, *f) != f) continue;
    rows[n] = net.normal[*f] + slope;
    d[n++] = la::dot(net.normal[*f], net.point[*f] - close) + off;
  }
  return close + LeastSquares(rows, d, n, kRound * kRound);
}

// Follows the ball's center from crease to crease. While the ball touches one
// facet on each side, its center moves in a straight line, at r from both
// planes. It turns where the next facet of either side comes in, at r from all
// three. If a turn would lie behind the one before, then either the two are the
// other way round, or the ball never rests in between and the two are one turn:
// it meets a crease on each side at once, or rolls over a facet that is too
// small for it, or over a corner of the mesh.
std::vector<Turn> Job::Trace(const Net& net, const std::vector<Change>& changes,
                             double sign,
                             const std::vector<Slice>& slices) const {
  const auto way = [&](int f, int g, int i) {
    const vec3 d = la::cross(net.normal[f], net.normal[g]);
    if (la::length(d) < kRound) return slices[i].tan;
    return la::dot(d, slices[i].tan) >= 0 ? Unit(d) : -Unit(d);
  };
  const auto finish = [&](Turn& t) {
    int i = slices.size() - 1, j = 0;
    for (const Change& w : t.changes) {
      i = std::min(i, w.before);
      j = std::max(j, w.after);
    }
    const std::array<int, 2>&f = t.facets[0], &g = t.facets[1];
    // The ball's center and its radius, which is r at x and grows by this rise.
    const Slice &x = slices[i], &y = slices[j];
    const auto meet = [&](double r, vec3 rise) {
      const vec3 c =
          Meet(net, {f[0], f[1], g[0], g[1]}, x.c, -sign * r, sign * rise);
      return vec4(c, r + la::dot(rise, c - x.c));
    };
    // From x to y the radius changes evenly. Beyond them it stays the same,
    // unless that leads further away: a crease that runs along the edge is only
    // met at one radius.
    const double length = la::dot(y.p - x.p, x.tan);
    const auto at = [&](vec4 q) { return la::dot(q.xyz() - x.p, x.tan); };
    const auto beyond = [&](vec4 q) {
      return std::max({0.0, -at(q), at(q) - length});
    };
    const bool isEven = x.r == y.r || length < kRound * r_;
    vec4 best = meet(x.r, isEven ? vec3(0.0) : (y.r - x.r) / length * x.tan);
    if (!isEven && beyond(best) > 0) {
      const vec4 level = meet(at(best) < 0 ? x.r : y.r, vec3(0.0));
      if (beyond(level) < beyond(best)) best = level;
    }
    t.c = best.xyz();
    t.r = best.w;
    t.before = way(f[0], g[0], i);
    t.after = way(f[1], g[1], j);
  };
  const auto isAhead = [&](const Turn& p, const Turn& q) {
    return la::dot(q.c - p.c, p.after) > kRound * r_;
  };
  std::vector<Turn> out, todo;
  int facet[2];
  for (const int side : {1, 0}) {
    facet[side] = slices[changes[0].before].contact[side].facet[0];
    for (size_t i = changes.size(); i-- > 0;)
      if (changes[i].side == side) facet[side] = changes[i].from;
  }
  for (const Change& w : changes) {
    Turn t;
    t.changes = {w};
    for (const int side : {0, 1}) t.facets[side] = {facet[side], facet[side]};
    t.facets[w.side][1] = facet[w.side] = w.to;
    finish(t);
    todo.push_back(t);
    while (!todo.empty()) {
      Turn q = std::move(todo.back());
      todo.pop_back();
      if (out.empty() || isAhead(out.back(), q)) {
        out.push_back(std::move(q));
        continue;
      }
      Turn p = std::move(out.back());
      out.pop_back();
      const int side = q.changes[0].side, other = p.changes[0].side;
      if (p.changes.size() == 1 && q.changes.size() == 1 && side != other) {
        // Perhaps the other is first.
        Turn x = q, y = p;
        x.facets[other][1] = x.facets[other][0] = p.facets[other][0];
        y.facets[side][0] = y.facets[side][1] = q.facets[side][1];
        finish(x);
        finish(y);
        if (isAhead(x, y)) {
          todo.push_back(std::move(y));
          todo.push_back(std::move(x));
          continue;
        }
      }
      Append(p.changes, q.changes);
      for (const int i : {0, 1}) p.facets[i][1] = q.facets[i][1];
      finish(p);
      todo.push_back(std::move(p));
    }
  }
  return out;
}

// One node for each place where the ball comes to a crease, and where that
// cannot be told one for each slice.
std::vector<Node> Job::Nodes(const Net& net, const std::vector<Slice>& slices,
                             const std::vector<double>& along, bool isClosed,
                             double sign) const {
  const int n = slices.size();
  std::vector<char> isPlain(n, false);
  if (!isClosed) isPlain[0] = isPlain[n - 1] = true;
  std::vector<Change> all;
  for (const int side : {0, 1}) AddChanges(net, slices, side, all, isPlain);
  std::vector<int> order(all.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return all[a].before != all[b].before ? all[a].before < all[b].before
                                          : a < b;
  });
  // The ball slides over the end of a face, and nothing goes on through that.
  std::vector<int> gaps = {0};
  for (const Slice& s : slices)
    gaps.push_back(gaps.back() + (s.contact[0].count == 0));
  std::vector<Turn> turns;
  std::vector<Change> run;
  for (size_t i = 0; i <= order.size(); ++i) {
    const Change* w = i < order.size() ? &all[order[i]] : nullptr;
    if (w && gaps[w->before] != gaps[w->after + 1]) continue;
    if (!run.empty() && (!w || gaps[run[0].before] != gaps[w->before])) {
      Append(turns, Trace(net, run, sign, slices));
      run.clear();
    }
    if (w) run.push_back(*w);
  }

  // The point of the crease that is nearest to the ball.
  const auto onCrease = [&](const Change& w, vec3 c) {
    vec3 best(0.0);
    double least = kInf;
    const auto [begin, end] = net.Shared(w.from, w.to);
    for (const int* h = begin; h < end; ++h) {
      const vec3 a = net.Pos(net.Start(*h)), d = net.Pos(net.End(*h)) - a;
      const vec3 x = a + d * Along(a, d, c);
      if (la::length(x - c) >= least) continue;
      least = la::length(x - c);
      best = x;
    }
    return best;
  };
  std::vector<Node> nodes;
  double key = -kInf;
  for (const Turn& t : turns) {
    int from = n, to = 0;
    std::vector<Change> on[2];
    std::vector<vec3> touch[2];
    vec3 mean[2] = {vec3(0.0), vec3(0.0)};
    double most = 0;
    for (const Change& w : t.changes) {
      from = std::min(from, w.before);
      to = std::max(to, w.after);
      const vec3 x = onCrease(w, t.c);
      for (const vec3& y : touch[w.side])
        most = std::max(most, la::length(x - y));
      on[w.side].push_back(w);
      touch[w.side].push_back(x);
      mean[w.side] += x;
    }
    // A ball as large as the round face that it goes along stays in place
    // there, or goes backwards, while its line of contact goes on. If a whole
    // slice would fit in between, then one slice is not enough for the turn.
    if ((on[0].empty() || on[1].empty()) && most > 2 * step_) {
      for (int i = from; i <= to; ++i) isPlain[i] = true;
      continue;
    }
    key = std::max(key, (along[from] + along[to]) / 2);
    // One for each crease, if there are more in one turn.
    for (size_t i = 0; i < std::max(on[0].size(), on[1].size()); ++i) {
      Node node = {};
      node.key = key;
      node.c = t.c;
      node.r = t.r;
      node.before = t.before;
      node.after = t.after;
      for (const int side : {0, 1}) {
        const size_t count = on[side].size();
        node.isOn[side] = count > 0;
        if (count == 0) {
          node.at[side] = node.mid[side] =
              t.c + sign * t.r * net.normal[t.facets[side][0]];
          continue;
        }
        const Change w = on[side][std::min(i, count - 1)];
        node.at[side] = touch[side][std::min(i, count - 1)];
        node.mid[side] = mean[side] / static_cast<double>(count);
        node.crease[side] = w;
        // Where the crease meets the facet on the other side: a corner of the
        // edge, if the crease does come from it.
        const int other = t.facets[1 - side][0];
        node.hasCorner[side] = other != w.from && other != w.to;
        if (node.hasCorner[side])
          node.corner[side] = Meet(net, {w.from, w.to, other},
                                   slices[w.before].p, 0, vec3(0.0));
      }
      nodes.push_back(node);
    }
  }
  for (int i = 0; i < n; ++i) {
    const Slice& s = slices[i];
    // Where the radius changes, one for each step of it as well.
    if (!isPlain[i] && (!choices_.sizeAt || s.contact[0].count != 1 ||
                        s.contact[1].count != 1))
      continue;
    Node node = {};
    node.isPlain = node.isOn[0] = node.isOn[1] = isPlain[i];
    node.key = along[i];
    node.c = s.c;
    node.r = s.r;
    for (const int side : {0, 1}) node.at[side] = node.mid[side] = s.at[side];
    node.before = node.after = s.tan;
    nodes.push_back(node);
  }
  order.resize(nodes.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return nodes[a].key != nodes[b].key ? nodes[a].key < nodes[b].key : a < b;
  });
  std::vector<Node> sorted;
  // A step must not lie behind the turn before it, or beyond the next.
  const auto isAhead = [&](const Node& p, const Node& q, vec3 way) {
    return la::dot(q.c - p.c, way) > kFine * r_;
  };
  for (const int i : order) {
    const Node& q = nodes[i];
    if (q.IsStep()) {
      if (!sorted.empty() && !sorted.back().IsStep() &&
          !isAhead(sorted.back(), q, sorted.back().after))
        continue;
    } else {
      while (!sorted.empty() && sorted.back().IsStep() &&
             !isAhead(sorted.back(), q, q.before))
        sorted.pop_back();
    }
    sorted.push_back(q);
  }
  return sorted;
}

// One slice for each place where the ball comes to a crease. So no crease comes
// up through the fillet, and the rims are straight within each facet.
std::vector<Slice> Job::Align(const Net& net, std::vector<Slice> slices,
                              bool isClosed, double sign,
                              const std::array<bool, 2>& stops) const {
  const int n = slices.size(), k = strips_;
  if (n < 3) return slices;
  // Where either side rests on the end of its face the ball slides and does not
  // roll, so keep all slices there.
  for (Slice& s : slices)
    if (s.contact[0].count == 0 || s.contact[1].count == 0)
      s.contact[0] = s.contact[1] = {};
  double total = 0;
  for (int i = 0; i < n; ++i)
    total += la::length(slices[(i + 1) % n].p - slices[i].p);
  // A closed edge goes round three times, so that the middle one has no ends.
  std::vector<Slice> many;
  std::vector<double> along;
  double place = isClosed ? -total : 0;
  for (int i = 0; i < (isClosed ? 3 * n + 1 : n); ++i) {
    if (i > 0) place += la::length(slices[i % n].p - many.back().p);
    along.push_back(place);
    many.push_back(slices[i % n]);
  }
  const int numMany = many.size();
  std::vector<Node> nodes = Nodes(net, many, along, isClosed, sign);
  if (nodes.empty()) return slices;

  // At a crease that sticks out, the ball's line of contact runs past the
  // crease, and starts too early on the next facet. So shift the line within
  // each facet to begin and end on the facet's own creases.
  const auto gap = [&](const Node& a, const Node& b) {
    return la::length(b.c - a.c) + 1e-3 * kRound * r_;
  };
  std::vector<double> lengths = {0};
  for (size_t i = 1; i < nodes.size(); ++i)
    lengths.push_back(lengths.back() + gap(nodes[i - 1], nodes[i]));
  for (const int side : {0, 1}) {
    int i = -1;
    for (int j = 0; j < static_cast<int>(nodes.size()); ++j) {
      if (!nodes[j].isOn[side]) continue;
      const int start = std::exchange(i, j);
      if (start < 0 || j == start + 1) continue;
      const Node &x = nodes[start], &y = nodes[j];
      if (x.isPlain && y.isPlain) continue;
      const vec3 normal =
          net.normal[x.isPlain ? y.crease[side].from : x.crease[side].to];
      const auto down = [&](const Node& q) { return sign * q.r * normal; };
      const vec3 u = x.isPlain ? vec3(0.0) : x.at[side] - x.c - down(x);
      const vec3 w = y.isPlain ? vec3(0.0) : y.at[side] - y.c - down(y);
      for (int m = start + 1; m < j; ++m)
        nodes[m].at[side] = nodes[m].mid[side] =
            nodes[m].c + down(nodes[m]) +
            la::lerp(
                u, w,
                (lengths[m] - lengths[start]) / (lengths[j] - lengths[start]));
    }
  }
  // Leave out plain slices that change nothing.
  int count = 0;
  for (size_t i = 0; i < nodes.size(); ++i) {
    const Node q = nodes[i];
    if (i > 0 && i + 1 < nodes.size() && (q.isPlain || q.IsStep())) {
      const Node &a = nodes[count - 1], &b = nodes[i + 1];
      if (OffLine({a.c, a.at[0], a.at[1]}, {q.c, q.at[0], q.at[1]},
                  {b.c, b.at[0], b.at[1]},
                  gap(a, q) / (gap(a, q) + gap(q, b))) < 10 * kRound * r_)
        continue;
    }
    nodes[count++] = q;
  }
  nodes.resize(count);

  // The inner side of the tool runs along the edge itself, and has to pass each
  // of its corners.
  std::vector<double> at;
  for (const Node& q : nodes) {
    double sum = 0;
    int found = 0;
    for (const int side : {0, 1}) {
      if (!q.hasCorner[side]) continue;
      const vec3 v = q.corner[side];
      double least = kInf, best = 0;
      for (int i = 0; i + 1 < numMany; ++i) {
        const vec3 a = many[i].p, d = many[i + 1].p - a;
        const double u = Along(a, d, v),
                     there = la::lerp(along[i], along[i + 1], u);
        const double away = la::length(a + u * d - v);
        // Not a round too early or too late.
        if (std::abs(there - q.key) > total / 2 || away >= least) continue;
        least = away;
        best = there;
      }
      if (least >= 10 * kRound * r_) continue;
      sum += best;
      ++found;
    }
    at.push_back(found ? sum / found : q.key);
  }
  MakeOrdered(at);

  // Between two turns the ball sweeps a cylinder along each of the two facets.
  // A slice is where two of these cylinders meet: a plane cut, halfway between
  // the two directions.
  std::vector<std::vector<vec3>> arcs;
  std::vector<vec3> half;
  for (const Node& q : nodes) {
    half.push_back(Unit(q.before + q.after));
    const auto flat = [&](vec3 v) {
      return Unit(v - la::dot(v, half.back()) * half.back());
    };
    const vec3 a = flat(q.mid[0] - q.c), b = flat(q.mid[1] - q.c);
    const double w = std::max(Angle(la::dot(a, b)), kRound);
    std::vector<vec3> arc;
    for (int z = 0; z <= k; ++z) {
      const double t = static_cast<double>(z) / k;
      const vec3 e = Unit(math::sin((1 - t) * w) * a + math::sin(t * w) * b);
      arc.push_back(q.c +
                    e * q.r / la::length(e - la::dot(e, q.before) * q.before));
    }
    arcs.push_back(arc);
  }
  // Slices may touch, but not cross: along each line of the fillet the ball
  // only goes forward. Where they touch they share the point.
  for (int z = 0; z <= k; ++z) {
    std::vector<double> went = {0};
    for (int i = 1; i < count; ++i)
      went.push_back(went.back() +
                     la::dot(arcs[i][z] - arcs[i - 1][z], nodes[i - 1].after));
    std::vector<double> goes = went;
    MakeOrdered(goes);
    for (int i = 0; i < count; ++i) arcs[i][z] += (goes[i] - went[i]) * half[i];
    for (int i = 0; i < count;) {
      int j = i;
      vec3 sum(0.0);
      for (; j < count && goes[j] == goes[i]; ++j) sum += arcs[j][z];
      const vec3 mean = sum / static_cast<double>(j - i);
      for (; i < j; ++i) arcs[i][z] = mean;
    }
  }
  for (int i = 0; i < count; ++i) {
    arcs[i][0] = nodes[i].at[0];
    arcs[i][k] = nodes[i].at[1];
  }

  std::vector<Slice> out;
  // Adds a slice between two nodes, at u from one to the other, which passes
  // this place on the edge.
  const auto add = [&](int i, int j, double u, double p) {
    const Node &a = nodes[i], &b = nodes[j];
    const double key = la::lerp(a.key, b.key, u), tiny = 1e-3 * kRound * r_;
    if (isClosed && !(-tiny <= key && key < total - tiny)) return;
    Slice s;
    s.p = Interpolate(along, many.data(), &Slice::p, p);
    s.tan = Unit(Interpolate(along, many.data(), &Slice::tan, key));
    s.c = la::lerp(a.c, b.c, u);
    s.r = a.r + (b.r - a.r) * u;
    for (const int side : {0, 1})
      s.at[side] = la::lerp(a.at[side], b.at[side], u);
    for (int z = 0; z <= k; ++z)
      s.arc.push_back(la::lerp(arcs[i][z], arcs[j][z], u));
    const double until =
        nodes[std::min(j + (i == j), count - 1)].key + kRound * r_;
    for (size_t m = std::lower_bound(
                        along.begin(), along.end(),
                        nodes[std::max(i - (i == j), 0)].key - kRound * r_) -
                    along.begin();
         m < along.size() && along[m] <= until; ++m)
      s.bulge = std::max(s.bulge, many[m].bulge);
    if (!isClosed && i == j &&
        ((i == 0 && stops[0]) || (i == count - 1 && stops[1])))
      s.arc.assign(k + 1, s.p);
    out.push_back(s);
  };
  for (int j = 0, i = 0; j < count; ++j) {
    // Where the tool has to pass a corner in between, a slice in between.
    for (; j > 0 && i < numMany && along[i] < at[j]; ++i) {
      if (along[i] <= at[j - 1]) continue;
      const vec3 a = Interpolate(along, many.data(), &Slice::p, at[j - 1]);
      const vec3 d = Interpolate(along, many.data(), &Slice::p, at[j]) - a;
      const vec3 p = many[i].p;
      if (la::length(p - a - d * Along(a, d, p)) > kOverlap * r_ / 2)
        add(j - 1, j, (along[i] - at[j - 1]) / (at[j] - at[j - 1]), along[i]);
    }
    add(j, j, 0, at[j]);
  }
  return out.size() > 1 ? out : slices;
}

// The tool along one edge, in one or more parts. The planes at an end only cut
// that end: an edge that comes back past its own end, as round a teardrop, is
// not cut there again.
std::vector<Manifold> Job::EdgeTool(const std::vector<Slice>& slices,
                                    bool isClosed, double sign,
                                    const Planes (&ends)[2],
                                    const double (&more)[2]) {
  const int n = slices.size();
  std::vector<std::array<bool, 2>> isBeyond;
  for (const Slice& s : slices) {
    std::vector<vec3> points = Arc(s);
    for (const vec3& p : {s.p, s.at[0], s.at[1]}) points.push_back(p);
    std::array<bool, 2> beyond = {false, false};
    for (const int e : {0, 1})
      for (const auto& [normal, offset] : ends[e])
        for (const vec3& p : points)
          beyond[e] |= la::dot(p, normal) < offset - 1e-3 * kRound * r_;
    isBeyond.push_back(beyond);
  }
  int first = 0, last = n - 1;
  if (!ends[0].empty())
    for (first = 1; first < n - 1 && isBeyond[first][0];) ++first;
  if (!ends[1].empty())
    for (last = n - 2; last > 0 && isBeyond[last][1];) --last;
  bool isBack = false;
  for (int i = first; i < n; ++i) isBack |= isBeyond[i][0];
  for (int i = 0; i <= last; ++i) isBack |= isBeyond[i][1];

  std::vector<Manifold> parts;
  double whole = 0, left = 0;
  const auto cut = [&](Manifold part, std::initializer_list<int> at) {
    whole += part.Volume();
    for (const int e : at)
      for (const auto& [normal, offset] : ends[e])
        part = part.TrimByPlane(normal, offset);
    left += part.Volume();
    parts.push_back(part);
  };
  const auto isLeft = [&]() { return left > kFine * whole; };
  if (!isBack || first > last)
    cut(Strip(slices, isClosed, sign, more[0], more[1]), {0, 1});
  // Both ends can be beyond each other's planes, on an edge that bends a lot.
  if (first > last && !isLeft()) first = last = n / 2;
  if (isBack && first <= last) {
    parts.clear();
    const auto between = [&](int from, int to) {
      return Strip({slices.begin() + from, slices.begin() + to + 1}, false,
                   sign, from == 0 ? more[0] : 0, to == n - 1 ? more[1] : 0);
    };
    if (first > 0) cut(between(0, first), {0});
    if (last > first) cut(between(first, last), {});
    if (last < n - 1) cut(between(last, n - 1), {1});
  }
  if (!isLeft()) hasFailed_ = true;
  return parts;
}

std::vector<vec3> Job::Arc(const Slice& s) const {
  if (!s.arc.empty()) return s.arc;
  const vec3 a = s.at[0] - s.c, b = s.at[1] - s.c;
  const double ra = la::length(a), rb = la::length(b);
  std::vector<vec3> out;
  for (int i = 0; i <= strips_; ++i) {
    const double t = static_cast<double>(i) / strips_;
    out.push_back(s.c + la::lerp(ra, rb, t) * Slerp(a / ra, b / rb, t));
  }
  return out;
}

// Beyond the edge: from the edge itself, or from where the tangents meet if
// that is further out, as on a round face. They do not meet if the two faces
// are back to back.
vec3 Job::Tip(const Slice& s, double more) const {
  vec3 a = s.out[0], b = s.out[1];
  if (!choices_.hasDistances) {
    a = Unit(s.at[0] - s.c);
    b = Unit(s.at[1] - s.c);
  }
  const double level = la::dot(a, b), open = std::max(1 + level, kRound);
  const vec3 meet = choices_.hasDistances
                        ? s.at[0] + la::dot(s.at[1] - s.at[0], b) /
                                        std::max(1 - level * level, kRound) *
                                        (b - level * a)
                        : s.c + s.r * (a + b) / open;
  const vec3 tip = open > kRound && la::dot(meet - s.p, a + b) > 0 ? meet : s.p;
  return tip + (more * kOverlap * r_ + s.bulge / open) * (a + b);
}

Manifold Job::Strip(const std::vector<Slice>& slices, bool isClosed,
                    double sign, double before, double after) {
  std::vector<std::vector<vec3>> rows;
  for (const Slice& s : slices) {
    const std::vector<vec3> arc = Arc(s);
    vec3 into[2] = {s.out[0], s.out[1]};
    if (!choices_.hasDistances)
      for (const int i : {0, 1}) into[i] = Unit(s.at[i] - s.c);
    // The two faces run into each other.
    if (la::length(into[0] - into[1]) < kRound) hasFailed_ = true;
    const vec3 tip = Tip(s, sign > 0 ? 1 : 5);
    const double past = kOverlap * r_ + s.bulge;
    std::vector<vec3> row = {tip, arc.front() + past * into[0]};
    Append(row, arc);
    row.push_back(arc.back() + past * into[1]);
    rows.push_back(row);
  }
  if (!isClosed && before > 0) {
    rows.insert(rows.begin(), rows.front());
    for (vec3& v : rows.front()) v -= before * slices.front().tan;
  }
  if (!isClosed && after > 0) {
    rows.push_back(rows.back());
    for (vec3& v : rows.back()) v += after * slices.back().tan;
  }
  const int n = rows.size(), m = rows[0].size();
  std::vector<vec3> verts;
  for (const auto& row : rows) Append(verts, row);
  std::vector<ivec3> tris;
  for (int i = 0; i < (isClosed ? n : n - 1); ++i) {
    for (int j = 0; j < m; ++j) {
      const int a = i * m + j, b = i * m + (j + 1) % m;
      const int c = (i + 1) % n * m + j, d = (i + 1) % n * m + (j + 1) % m;
      tris.push_back({a, c, d});
      tris.push_back({a, d, b});
    }
  }
  if (!isClosed) {
    const int last = (n - 1) * m;
    for (int j = 1; j < m - 1; ++j) {
      tris.push_back({0, j, j + 1});
      tris.push_back({last, last + j + 1, last + j});
    }
  }
  const Manifold out = ClosedMesh(verts, tris);
  if (out.IsEmpty()) hasFailed_ = true;
  return out;
}

// Without the threads and shells that are too thin to see, which rounding
// leaves where two surfaces nearly coincide.
Manifold Job::Tidy(const Manifold& part) const {
  const Manifold out = part.Simplify(kFine * r_);
  if (out.IsEmpty()) return out;  // the tools took all of it
  const Surface surface(out);
  const std::vector<int> shell = surface.Shells();
  std::vector<double> volume(shell.size(), 0), area(shell.size(), 0);
  std::vector<char> isRound(shell.size(), false), isOld(shell.size(), false);
  for (size_t t = 0; t < surface.NumTri(); ++t) {
    const mat3 p = surface.Tri(t);
    const int s = shell[surface.start[3 * t]];
    volume[s] += la::dot(p[0], la::cross(p[1], p[2])) / 6;
    area[s] += la::length(la::cross(p[1] - p[0], p[2] - p[0])) / 2;
    (IsNew(surface, t) ? isRound : isOld)[s] = true;
  }
  const double most = *std::max_element(volume.begin(), volume.end());
  const auto isDropped = [&](int t) {
    const int s = shell[surface.start[3 * t]];
    // Half of the skin is on either side.
    const double depth = 2 * volume[s] / std::max(area[s], 1e-300);
    // Between a fillet and an uneven face there may be a sealed gap, or a bit
    // of the tool that is joined to nothing.
    return std::abs(depth) < kFine * r_ ||
           (isRound[s] && depth < 0 && depth > -choices_.uneven) ||
           (!isOld[s] && volume[s] < most);
  };
  const MeshGL64& old = surface.mesh;
  MeshGL64 mesh = old;
  mesh.triVerts.clear();
  mesh.faceID.clear();
  mesh.runIndex = {0};
  const bool isCounted = !origins_.empty();
  const bool hasFaceID = isCounted ? origins_[0][1] >= 0 : !old.faceID.empty();
  for (size_t i = 0; i + 1 < old.runIndex.size(); ++i) {
    const uint32_t id = old.runOriginalID[i] - firstID_;
    const bool isBack = isCounted && id < originals_.size();
    if (isBack) mesh.runOriginalID[i] = originals_[id];
    for (size_t t = old.runIndex[i] / 3; t < old.runIndex[i + 1] / 3; ++t) {
      if (isDropped(t)) continue;
      for (const int j : {0, 1, 2})
        mesh.triVerts.push_back(old.triVerts[3 * t + j]);
      if (hasFaceID)
        mesh.faceID.push_back(isBack ? origins_[old.faceID[t]][1]
                                     : old.faceID[t]);
    }
    mesh.runIndex.push_back(mesh.triVerts.size());
  }
  if (!isCounted && mesh.triVerts.size() == old.triVerts.size()) return out;
  return Manifold(mesh);
}

Manifold Invalid() { return Manifold::Cube(vec3(-1.0)); }
}  // namespace

Manifold Fillet(const Manifold& part, double radius,
                const FilletOptions& options) {
  if (part.IsEmpty()) return part;  // with its error, if any
  const auto& [isChosen, minSharpAngle, isChamfer, radiusAt, distancesAt,
               quality] = options;
  if (!radiusAt && !distancesAt && (!(radius > 0) || !std::isfinite(radius)))
    return Invalid();
  Choices choices;
  choices.sharp = cosd(minSharpAngle);
  const Surface surface(part);
  std::vector<char> mask(surface.start.size(), false);
  double least = 1;
  for (size_t h = 0; h < mask.size(); ++h) {
    if (!surface.IsForward(h)) continue;
    const MeshEdge edge = surface.Edge(h);
    const double level = la::dot(edge.normal[0], edge.normal[1]);
    if (level > 1 - 1e-10) continue;  // flat, so there is nothing to round
    mask[h] = isChosen ? isChosen(edge) : level < choices.sharp;
    if (mask[h]) least = std::min(least, level);
  }
  if (least == 1) return part;

  choices.hasDistances = distancesAt != nullptr;
  choices.isChamfer = isChamfer || choices.hasDistances;
  if (distancesAt) {
    choices.sizeAt = [&, &distancesAt = distancesAt](int h, vec3 p) {
      const bool isForward = surface.IsForward(h);
      const vec2 size =
          distancesAt(surface.Edge(isForward ? h : surface.twin[h]), p);
      return isForward ? size : vec2(size.y, size.x);
    };
  } else if (radiusAt) {
    choices.sizeAt = [&radiusAt = radiusAt](int, vec3 p) {
      return vec2(radiusAt(p));
    };
  }
  double smallest = radius;
  if (choices.sizeAt) {
    smallest = kInf;
    radius = 0;
    for (size_t h = 0; h < mask.size(); ++h) {
      if (!mask[h]) continue;
      const vec3 a = surface.verts[surface.start[h]];
      const vec3 b = surface.verts[surface.End(h)];
      for (int i = 0; i <= 8; ++i) {
        const vec2 size = choices.sizeAt(h, la::lerp(a, b, i / 8.0));
        if (!IsSize(size)) return Invalid();
        smallest = std::min(smallest, la::minelem(size));
        radius = std::max(radius, la::maxelem(size));
      }
    }
  }
  choices.radius = radius;
  choices.uneven = kUneven * smallest;
  choices.segments = quality.SegmentsFor(radius);
  Job job(choices, Angle(least));
  const auto [shells, tunnels] = surface.Shape();
  Manifold best = Invalid();
  int fewest = std::numeric_limits<int>::max();
  // Slices that follow the creases of the mesh give clean rims. But crumpled
  // faces have no order to follow, which may leave crumbs or tunnels. So if the
  // part gets more or fewer pieces or tunnels, compare with plain slices.
  for (const bool isAligned : {true, false}) {
    // Without a ball there is no order.
    if (isAligned && choices.hasDistances) continue;
    const auto out = job.Run(part, surface, mask, isAligned);
    if (!out) continue;
    const auto [newShells, newTunnels] = Surface(*out).Shape();
    const int change =
        std::abs(newShells - shells) + std::abs(newTunnels - tunnels);
    if (change < fewest) {
      fewest = change;
      best = *out;
    }
    if (change == 0) break;
  }
  return best;
}
}  // namespace manifold
