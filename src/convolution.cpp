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

#include <array>
#include <map>
#include <unordered_map>

#include "disjoint_sets.h"
#include "exact.h"
#include "execution_impl.h"
#include "impl.h"
#include "parallel.h"

// The boundary of the sum of two solids is made of a facet of one plus a vert
// of the other, or of two edges, where both touch the same supporting plane:
// the reduced convolution. This makes all of those facets, splits them where
// they cross, and keeps what is on the boundary.
//
// The operands are rounded to a common grid, far below their precision, so that
// every sum of two verts is an integer point and every decision can be exact.
// Everything below then holds without exceptions:
// - The inner side of a facet is solid, since the triangles next to its vert or
//   edges sweep it.
// - So where facets meet, only those facing an empty sector can be boundary,
//   and they come in pairs. What remains is closed.
// - Each closed surface faces one empty cell, or a false cavity where A and B
//   touch elsewhere. One contact test tells which.

namespace {
using namespace manifold;
using Impl = Manifold::Impl;

constexpr int kGridBits = 50;
constexpr int kInside = -1;
constexpr int kCorner = 4;

struct Plane {
  Vec3<Approx> n;
  Vec3<Approx> origin;  // A point on it.
  Vec3<Int<2>> exactN;
  Int<3> exactD;
};

// The sum of two verts, or else where an edge meets a plane (a, b, plane c), or
// where three planes meet.
struct Point {
  enum Kind { kSum, kEdge, kPlanes };
  Vec3<Approx> pos;
  int a = -1, b = -1, c = -1;
  Kind kind = kSum;
};

struct Homogeneous {
  Vec3<Int<6>> x;
  Int<6> w;
};

// A convex polygon with 3 or 4 corners, counter-clockwise seen from outside.
struct Facet {
  int n;
  std::array<int, 4> vert;
  std::array<int, 4> seg;
};

// A line segment shared by all facets that contain it: a facet's border, or
// where the facets f and g cross.
struct Segment {
  int p0, p1;
  int f = -1, g = -1;
};

// The part of a segment inside of a facet. The plane cut contains it.
struct Ref {
  int facet, seg;
  int p0, p1;
  int cut;
};

// Half of an edge of the arrangement, with the facet on its left.
struct Half {
  int start, end;
  int facet, seg;
  bool forward;  // Along the segment
  int next = -1;
  int loop = -1;
  int pair = -1;
};

struct Operand {
  struct Edge {
    int a, b;    // ends
    int o0, o1;  // the other verts of the two triangles
    bool isConvex;
  };
  std::vector<vec3> pos;  // integers
  std::vector<ivec3> tri;
  std::vector<Edge> edge;
  vec3 offset;
  vec3 grid;
  double max = 0;
  // Whether only facets that face outward count. Otherwise the surface is a
  // sheet with two sides.
  bool isSolid = false;
};

Vec3<Int<1>> ToInt(vec3 v) {
  return {static_cast<int64_t>(v.x), static_cast<int64_t>(v.y),
          static_cast<int64_t>(v.z)};
}

Vec3<Approx> ToApprox(vec3 v) { return {v.x, v.y, v.z}; }

vec3 Value(const Vec3<Approx>& v) { return {v.x.v, v.y.v, v.z.v}; }

template <int N>
Approx Rounded(const Int<N>& a) {
  const double v = ToDouble(a);
  return {v, std::abs(v) * 0x1p-50};
}

template <int N, int M>
Vec3<Int<N>> Resize(const Vec3<Int<M>>& v) {
  return {Int<N>(v.x), Int<N>(v.y), Int<N>(v.z)};
}

int MaxAxis(vec3 v) {
  v = la::abs(v);
  return v.x >= v.y && v.x >= v.z ? 0 : v.y >= v.z ? 1 : 2;
}

// Breaks ties: B is thought to be turned about this axis by an infinitesimal
// angle. Any direction not related to the input will do.
const vec3 kTurn(7919, 5501, 3271);

class Convolution {
 public:
  // The sum of A and B, or the sweep of B over the surface of A.
  Convolution(const Impl& a, const Impl& b, bool isSweep,
              ExecutionContext::Impl* ctx)
      : a_(a), b_(b), isSweep_(isSweep), ctx_(ctx) {
    // Orientation tests don't mind a different scale for each axis, and it
    // keeps thin solids accurate.
    const vec3 size = (a.bBox_.Size() + b.bBox_.Size()) / 2.0;
    for (int i : {0, 1, 2})
      grid_[i] = size[i] > 0
                     ? std::ldexp(1.0, std::ilogb(size[i]) + 1 - kGridBits)
                     : 1;
    offset_ = vec3(0.0);
    A_ = Load(a);
    B_ = Load(b);
  }

  // Whether an operand is free of self-intersections and winds once around its
  // inside. Then only facets that face outward can be on the boundary.
  bool IsSolid(const Operand& P, const Impl& impl) const {
    Convolution own(*this);
    for (const ivec3& t : P.tri) {
      const size_t n = own.facets_.size();
      own.AddFacet({P.pos[t[0]], P.pos[t[1]], P.pos[t[2]]}, 3);
      if (own.facets_.size() == n) return false;
    }
    own.CrossFacets();
    if (!own.refs_.empty()) return false;
    const std::vector<int> part = PartOfVert(impl);
    std::map<int, double> volume;
    for (const ivec3& t : P.tri)
      volume[part[t[0]]] +=
          la::dot(la::cross(P.pos[t[0]], P.pos[t[1]]), P.pos[t[2]]);
    for (const auto& v : volume) {
      const int outside = Winding(P, impl, P.pos[v.first], [&](int tri) {
        return part[P.tri[tri][0]] != v.first;
      });
      if (outside != (v.second > 0 ? 0 : 1)) return false;
    }
    return true;
  }

  static std::vector<int> PartOfVert(const Impl& m) {
    DisjointSets sets(m.NumVert());
    for (size_t e = 0; e < m.halfedge_.size(); ++e)
      if (m.halfedge_.IsForward(e))
        sets.unite(m.halfedge_.Start(e), m.halfedge_.End(e));
    std::vector<int> part(m.NumVert());
    for (size_t v = 0; v < part.size(); ++v) part[v] = sets.find(v);
    return part;
  }

  void Run(Impl& out) {
    A_.isSolid = !isSweep_ && IsSolid(A_, a_);
    B_.isSolid = IsSolid(B_, b_);
    using C = Convolution;
    for (const auto step :
         {&C::MakeFacets, &C::CrossFacets, &C::CrossSegments, &C::SplitSegments,
          &C::TraceLoops, &C::PairHalves, &C::Classify}) {
      if (IsCancelled(ctx_)) return;
      (this->*step)();
    }
    if (IsCancelled(ctx_)) return;
    Output(out);
  }

 private:
  const Impl &a_, &b_;
  Operand A_, B_;
  vec3 grid_;
  bool isSweep_;
  ExecutionContext::Impl* ctx_;
  vec3 offset_;

  std::vector<Point> points_;
  std::vector<Facet> facets_;
  std::vector<Plane> planes_;
  std::vector<Segment> segs_;
  std::vector<Ref> refs_;
  std::vector<std::pair<int, int>> inserts_;  // segment, point
  std::vector<int> parent_;                   // of equal points
  std::vector<int> chainStart_, chain_;
  std::vector<Half> half_;
  int numLoop_ = 0;
  std::vector<char> keepLoop_;

  // ---------------------------------------------------------------- Facets

  Operand Load(const Impl& in) {
    Operand out;
    const vec3 middle = in.bBox_.Center();
    const vec3 size = in.bBox_.Size();
    const vec3 center =
        la::apply([](double x) { return std::round(x); }, middle / grid_) *
        grid_;
    offset_ += center;
    out.offset = center;
    out.grid = grid_;
    for (const vec3& v : in.vertPos_) {
      vec3 p;
      for (int i : {0, 1, 2})
        // Too small for the grid would leave a point, which sweeps nothing.
        p[i] = size[i] < 2 * grid_[i]
                   ? (v[i] > middle[i]) - (v[i] < middle[i])
                   : std::round((v[i] - center[i]) / grid_[i]);
      out.pos.push_back(p);
      out.max = std::max(out.max, la::maxelem(la::abs(p)));
    }
    for (size_t t = 0; t < in.NumTri(); ++t)
      out.tri.push_back({in.halfedge_.Start(3 * t),
                         in.halfedge_.Start(3 * t + 1),
                         in.halfedge_.Start(3 * t + 2)});
    for (size_t e = 0; e < in.halfedge_.size(); ++e) {
      if (!in.halfedge_.IsForward(e)) continue;
      out.edge.push_back({in.halfedge_.Start(e), in.halfedge_.End(e),
                          in.halfedge_.End(NextHalfedge(e)),
                          in.halfedge_.End(NextHalfedge(in.halfedge_.Pair(e))),
                          true});
      auto& edge = out.edge.back();
      const vec3 a = out.pos[edge.a];
      edge.isConvex = Sign(Dot(Cross(ToInt(out.pos[edge.b] - a),
                                     ToInt(out.pos[edge.o0] - a)),
                               ToInt(out.pos[edge.o1] - a))) < 0;
    }
    return out;
  }

  struct PosHash {
    size_t operator()(const vec3& v) const {
      const auto i = ToInt(v);
      return hash64bit(i.x.w[0] + hash64bit(i.y.w[0] + hash64bit(i.z.w[0])));
    }
  };
  struct PairHash {
    size_t operator()(const std::pair<int, int>& p) const {
      return hash64bit((static_cast<uint64_t>(p.first) << 32) |
                       static_cast<uint32_t>(p.second));
    }
  };
  std::unordered_map<vec3, int, PosHash> sumPoint_;
  std::unordered_map<std::pair<int, int>, int, PairHash> sumEdge_;

  void AddFacet(const std::array<vec3, 4>& corner, int n) {
    const auto normal =
        Cross(ToInt(corner[1] - corner[0]), ToInt(corner[2] - corner[0]));
    if (!Sign(normal.x) && !Sign(normal.y) && !Sign(normal.z)) return;
    Facet f;
    f.n = n;
    for (int i = 0; i < n; ++i) {
      const auto it = sumPoint_.try_emplace(corner[i], points_.size());
      if (it.second) {
        points_.emplace_back();
        points_.back().pos = ToApprox(corner[i]);
      }
      f.vert[i] = it.first->second;
    }
    for (int i = 0; i < n; ++i) {
      const int p = f.vert[i];
      const int q = f.vert[(i + 1) % n];
      const auto it = sumEdge_.try_emplace(std::minmax(p, q), segs_.size());
      if (it.second) segs_.push_back({std::min(p, q), std::max(p, q)});
      f.seg[i] = it.first->second;
    }
    facets_.push_back(f);
    Plane plane;
    plane.exactN = normal;
    plane.exactD = Dot(normal, ToInt(corner[0]));
    plane.n = {Rounded(normal.x), Rounded(normal.y), Rounded(normal.z)};
    plane.origin = ToApprox(corner[0]);
    planes_.push_back(plane);
  }

  // Facets of P plus verts of Q. The verts of Q are turned by turn.
  void AddFacetVert(const Operand& P, const Operand& Q, vec3 turn) {
    std::vector<double> dot(Q.pos.size());
    std::vector<char> flags(Q.pos.size());
    enum { kNotMax = 1, kNotMin = 2, kHasLower = 4, kHasHigher = 8 };
    for (const ivec3& t : P.tri) {
      if (IsCancelled(ctx_)) return;
      const vec3 e0 = P.pos[t[1]] - P.pos[t[0]];
      const vec3 e1 = P.pos[t[2]] - P.pos[t[0]];
      const vec3 n = la::cross(e0, e1);
      const auto exactN = Cross(ToInt(e0), ToInt(e1));
      if (!Sign(exactN.x) && !Sign(exactN.y) && !Sign(exactN.z)) continue;
      // The normal itself has an error relative to the edges, not to n.
      const double maxN = la::maxelem(la::abs(e0)) * la::maxelem(la::abs(e1));
      const double error = maxN * Q.max * 0x1p-46;
      for (size_t i = 0; i < Q.pos.size(); ++i) {
        dot[i] = la::dot(n, Q.pos[i]);
        flags[i] = 0;
      }
      for (const auto& e : Q.edge) {
        const double diff = dot[e.b] - dot[e.a];
        int sign = diff > error ? 1 : diff < -error ? -1 : 0;
        bool isTie = false;
        if (sign == 0) {
          const auto d = ToInt(Q.pos[e.b] - Q.pos[e.a]);
          sign = Sign(Dot(exactN, d));
          if (sign == 0) {
            isTie = true;
            sign = Sign(Dot(Cross(d, exactN), ToInt(turn)));
          }
        }
        if (sign == 0) continue;
        const int low = sign > 0 ? e.a : e.b;
        const int high = sign > 0 ? e.b : e.a;
        flags[low] |= isTie ? kNotMax : kNotMax | kHasHigher;
        flags[high] |= isTie ? kNotMin : kNotMin | kHasLower;
      }
      for (size_t i = 0; i < Q.pos.size(); ++i) {
        std::array<vec3, 4> corner;
        for (int j : {0, 1, 2}) corner[j] = P.pos[t[j]] + Q.pos[i];
        // A sheet needs something below the vert to sweep.
        if (!(flags[i] & kNotMax) && (P.isSolid || (flags[i] & kHasLower)))
          AddFacet(corner, 3);
        std::swap(corner[1], corner[2]);
        if (!P.isSolid && !(flags[i] & kNotMin) && (flags[i] & kHasHigher))
          AddFacet(corner, 3);
      }
    }
  }

  void AddEdgeEdge() {
    // Vectors along each edge of B and to its neighbors, by coordinate.
    const size_t numB = B_.edge.size();
    std::vector<double> vec[9];
    double maxB = 0, maxOB = 0;
    for (const auto& g : B_.edge) {
      const vec3 b = B_.pos[g.a];
      const vec3 v[3] = {B_.pos[g.b] - b, B_.pos[g.o0] - b, B_.pos[g.o1] - b};
      for (int i = 0; i < 9; ++i) vec[i].push_back(v[i / 3][i % 3]);
      maxB = std::max(maxB, la::maxelem(la::abs(v[0])));
      for (int i : {1, 2}) maxOB = std::max(maxOB, la::maxelem(la::abs(v[i])));
    }
    std::vector<char> maybe(numB);
    for (const auto& e : A_.edge) {
      if (IsCancelled(ctx_)) return;
      if (A_.isSolid && !e.isConvex) continue;
      const vec3 a = A_.pos[e.a];
      const vec3 da = A_.pos[e.b] - a;
      const vec3 oa[2] = {A_.pos[e.o0] - a, A_.pos[e.o1] - a};
      const double maxA = la::maxelem(la::abs(da));
      const double maxOA =
          std::max(la::maxelem(la::abs(oa[0])), la::maxelem(la::abs(oa[1])));
      if (maxA == 0) continue;
      // Leave out most pairs without checking each number.
      const double error = maxA * maxB * std::max(maxOA, maxOB) * 0x1p-46;
      for (size_t j = 0; j < numB; ++j) {
        const double x = da.y * vec[2][j] - da.z * vec[1][j];
        const double y = da.z * vec[0][j] - da.x * vec[2][j];
        const double z = da.x * vec[1][j] - da.y * vec[0][j];
        const double a0 = x * oa[0].x + y * oa[0].y + z * oa[0].z;
        const double a1 = x * oa[1].x + y * oa[1].y + z * oa[1].z;
        const double b0 = x * vec[3][j] + y * vec[4][j] + z * vec[5][j];
        const double b1 = x * vec[6][j] + y * vec[7][j] + z * vec[8][j];
        const double lowA = a0 < a1 ? a0 : a1, highA = a0 < a1 ? a1 : a0;
        const double lowB = b0 < b1 ? b0 : b1, highB = b0 < b1 ? b1 : b0;
        const double low = lowA < lowB ? lowA : lowB;
        const double high = highA < highB ? highB : highA;
        maybe[j] = (low >= -error) | (high <= error);
      }
      for (size_t j = 0; j < numB; ++j) {
        if (!maybe[j]) continue;
        const auto& g = B_.edge[j];
        if (B_.isSolid && !g.isConvex) continue;
        const vec3 b = B_.pos[g.a];
        const vec3 db = B_.pos[g.b] - b;
        const vec3 ob[2] = {B_.pos[g.o0] - b, B_.pos[g.o1] - b};
        const vec3 n = la::cross(da, db);
        const double scale = maxA * la::maxelem(la::abs(db)) * 0x1p-46;
        // All four neighbors have to be on the same side.
        int side = 0;
        bool isStrict = false;
        const auto agrees = [&](vec3 o, double maxO, bool isA) {
          const double dot = la::dot(n, o);
          int sign = std::abs(dot) > scale * maxO ? (dot > 0 ? 1 : -1) : 0;
          if (sign == 0) {
            const auto dA = ToInt(da), dB = ToInt(db), dO = ToInt(o);
            sign = Sign(Dot(Cross(dA, dB), dO));
            if (sign != 0) {
              isStrict = true;
            } else if (isA) {
              const auto turned = Cross(ToInt(kTurn), dB);
              sign = Sign(Dot(Cross(Resize<2>(dA), turned), dO));
            } else {
              const auto turned = Cross(dA, ToInt(kTurn));
              sign = Sign(Dot(Cross(turned, Resize<2>(dB)), dO));
            }
          } else {
            isStrict = true;
          }
          if (sign == 0) return true;
          if (side == 0) side = sign;
          return side == sign;
        };
        if (!agrees(oa[0], maxOA, true) || !agrees(oa[1], maxOA, true))
          continue;
        const double maxOB =
            std::max(la::maxelem(la::abs(ob[0])), la::maxelem(la::abs(ob[1])));
        if (!agrees(ob[0], maxOB, false) || !agrees(ob[1], maxOB, false))
          continue;
        if (!isStrict) continue;
        std::array<vec3, 4> corner = {a + b, a + da + b, a + da + b + db,
                                      a + b + db};
        if (side > 0) std::swap(corner[1], corner[3]);
        AddFacet(corner, 4);
      }
    }
  }

  void MakeFacets() {
    AddFacetVert(A_, B_, kTurn);
    AddFacetVert(B_, A_, -kTurn);
    AddEdgeEdge();
    // Keep one of each set of equal facets.
    std::vector<std::array<int, 5>> key(facets_.size());
    for (size_t i = 0; i < facets_.size(); ++i) {
      const Facet& f = facets_[i];
      const int first = std::min_element(f.vert.begin(), f.vert.begin() + f.n) -
                        f.vert.begin();
      key[i] = {-1, -1, -1, -1, static_cast<int>(i)};
      for (int j = 0; j < f.n; ++j) key[i][j] = f.vert[(first + j) % f.n];
    }
    std::sort(key.begin(), key.end());
    std::vector<int> keep;
    for (size_t i = 0; i < key.size(); ++i)
      if (i == 0 ||
          !std::equal(key[i].begin(), key[i].begin() + 4, key[i - 1].begin()))
        keep.push_back(key[i][4]);
    std::sort(keep.begin(), keep.end());
    for (size_t i = 0; i < keep.size(); ++i) {
      facets_[i] = facets_[keep[i]];
      planes_[i] = planes_[keep[i]];
    }
    facets_.resize(keep.size());
    planes_.resize(keep.size());
  }

  // ------------------------------------------------------------ Predicates

  // Ids past the facets are planes through edge i % 4 of facet i / 4, positive
  // on the facet's side and never parallel to it.
  int BorderPlane(int facet, int edge) const {
    return facets_.size() + 4 * facet + edge;
  }

  const Plane& GetPlane(int id, Plane& border) const {
    if (id < static_cast<int>(facets_.size())) return planes_[id];
    id -= facets_.size();
    const Facet& f = facets_[id / 4];
    const vec3 p = Value(points_[f.vert[id % 4]].pos);
    const vec3 q = Value(points_[f.vert[(id % 4 + 1) % f.n]].pos);
    const vec3 n = Value(planes_[id / 4].n);
    const int axis = MaxAxis(n);
    vec3 up(0.0);
    up[axis] = n[axis] > 0 ? 1 : -1;
    const vec3 m = la::cross(up, q - p);
    border.n = ToApprox(m);
    border.origin = ToApprox(p);
    border.exactN = Resize<2>(ToInt(m));
    border.exactD = Int<3>(Dot(ToInt(m), ToInt(p)));
    return border;
  }

  Homogeneous Exact(const Point& p) const {
    Homogeneous h;
    if (p.kind == Point::kSum) {
      h.x = Resize<6>(ToInt(Value(p.pos)));
      h.w = Int<6>(int64_t(1));
      return h;
    }
    Plane s0, s1, s2;
    const Plane& P = GetPlane(p.c, s0);
    if (p.kind == Point::kEdge) {
      const vec3 a = Value(points_[p.a].pos);
      const auto start = ToInt(a);
      const auto dir = ToInt(Value(points_[p.b].pos) - a);
      const auto num = P.exactD - Dot(P.exactN, start);
      const auto den = Dot(P.exactN, dir);
      const auto along = [&](const Int<1>& s, const Int<1>& d) {
        return Int<6>(s * den + d * num);
      };
      h.x = {along(start.x, dir.x), along(start.y, dir.y),
             along(start.z, dir.z)};
      h.w = Int<6>(den);
    } else {
      const Plane& Q = GetPlane(p.a, s1);
      const Plane& R = GetPlane(p.b, s2);
      const auto qr = Cross(Q.exactN, R.exactN);
      const auto rp = Cross(R.exactN, P.exactN);
      const auto pq = Cross(P.exactN, Q.exactN);
      const auto x = [&](const Int<4>& u, const Int<4>& v, const Int<4>& w) {
        return Int<6>(P.exactD * u + Q.exactD * v + R.exactD * w);
      };
      h.x = {x(qr.x, rp.x, pq.x), x(qr.y, rp.y, pq.y), x(qr.z, rp.z, pq.z)};
      h.w = Int<6>(Dot(P.exactN, qr));
    }
    if (h.w.IsNegative()) {
      const Int<6> zero;
      h.w = zero - h.w;
      h.x = {zero - h.x.x, zero - h.x.y, zero - h.x.z};
    }
    return h;
  }

  int Store(const Point& p) {
    points_.push_back(p);
    return points_.size() - 1;
  }

  // Replace a position that is worse than a few grid steps.
  void Refine(Point& p) const {
    constexpr double maxError = 64;
    if (p.pos.x.e < maxError && p.pos.y.e < maxError && p.pos.z.e < maxError)
      return;
    const Homogeneous h = Exact(p);
    const Approx w = Rounded(h.w);
    p.pos = {Rounded(h.x.x) / w, Rounded(h.x.y) / w, Rounded(h.x.z) / w};
  }

  Point EdgePoint(int p0, int p1, int plane) const {
    Point p;
    p.kind = Point::kEdge;
    std::tie(p.a, p.b) = std::minmax(p0, p1);
    p.c = plane;
    Plane s;
    const Plane& P = GetPlane(plane, s);
    const Vec3<Approx>& start = points_[p.a].pos;
    const auto dir = points_[p.b].pos - start;
    const Approx t = Dot(P.n, P.origin - start) / Dot(P.n, dir);
    p.pos = start + Vec3<Approx>{dir.x * t, dir.y * t, dir.z * t};
    Refine(p);
    return p;
  }

  Point PlanePoint(int p0, int p1, int p2) const {
    if (p0 > p1) std::swap(p0, p1);
    if (p1 > p2) std::swap(p1, p2);
    if (p0 > p1) std::swap(p0, p1);
    Point p;
    p.kind = Point::kPlanes;
    p.a = p0;
    p.b = p1;
    p.c = p2;
    Plane s0, s1, s2;
    const Plane& P = GetPlane(p0, s0);
    const Plane& Q = GetPlane(p1, s1);
    const Plane& R = GetPlane(p2, s2);
    const Approx q = Dot(Q.n, Q.origin - P.origin);
    const Approx r = Dot(R.n, R.origin - P.origin);
    const auto rp = Cross(R.n, P.n);
    const auto pq = Cross(P.n, Q.n);
    const Approx w = Dot(R.n, pq);
    p.pos = P.origin + Vec3<Approx>{(q * rp.x + r * pq.x) / w,
                                    (q * rp.y + r * pq.y) / w,
                                    (q * rp.z + r * pq.z) / w};
    Refine(p);
    return p;
  }

  static bool SameRecipe(const Point& p, const Point& q) {
    return p.kind != Point::kSum && p.kind == q.kind && p.a == q.a &&
           p.b == q.b && p.c == q.c;
  }

  // Sign of the distance from the plane to the point.
  int Side(int plane, int point) const {
    const Point& p = points_[point];
    Plane s;
    const Plane& P = GetPlane(plane, s);
    const int sign = Sign(Dot(P.n, p.pos - P.origin));
    if (sign != 0) return sign;
    if (p.kind == Point::kSum)
      return Sign(Dot(P.exactN, ToInt(Value(p.pos))) - P.exactD);
    if (p.kind == Point::kEdge && p.c == plane) return 0;
    if (p.kind == Point::kPlanes &&
        (p.a == plane || p.b == plane || p.c == plane))
      return 0;
    const Homogeneous h = Exact(p);
    return Sign(Int<9>(Dot(P.exactN, h.x)) - P.exactD * h.w);
  }

  // Sign of p - q along an axis.
  int Compare(int p, int q, int axis) const {
    return p == q ? 0 : Compare(points_[p], points_[q], axis);
  }

  int Compare(const Point& P, const Point& Q, int axis) const {
    const int sign = Sign(P.pos[axis] - Q.pos[axis]);
    if (sign != 0 || SameRecipe(P, Q)) return sign;
    const Homogeneous h = Exact(P);
    const Homogeneous k = Exact(Q);
    return Sign(h.x[axis] * k.w - k.x[axis] * h.w);
  }

  int Find(int p) {
    while (parent_[p] != p) p = parent_[p] = parent_[parent_[p]];
    return p;
  }

  // Remember that two points are the same.
  std::vector<std::pair<int, int>> equal_;
  void Unite(int p, int q) {
    if (p != q) equal_.push_back({p, q});
  }

  // The direction of a segment from its first point to the last.
  Vec3<Approx> Direction(int seg) const {
    const Segment& s = segs_[seg];
    if (s.f < 0) return points_[s.p1].pos - points_[s.p0].pos;
    return Cross(planes_[s.f].n, planes_[s.g].n);
  }

  Vec3<Int<4>> ExactDirection(int seg) const {
    const Segment& s = segs_[seg];
    if (s.f < 0)
      return Resize<4>(
          ToInt(Value(points_[s.p1].pos) - Value(points_[s.p0].pos)));
    return Cross(planes_[s.f].exactN, planes_[s.g].exactN);
  }

  // The axis to sort the points of a segment by, and its direction along it.
  // Its points can be too close to each other to tell.
  int MainAxis(int seg, int& flip) const {
    const auto approx = Direction(seg);
    int axis = MaxAxis(Value(approx));
    int sign = Sign(approx[axis]);
    if (sign == 0) {
      const auto exact = ExactDirection(seg);
      axis = MaxAxis({ToDouble(exact.x), ToDouble(exact.y), ToDouble(exact.z)});
      sign = Sign(exact[axis]);
    }
    flip = sign;
    return axis;
  }

  // ---------------------------------------------------------- Intersections

  // The points where a facet's border meets another facet's plane.
  struct Chord {
    int size = 0;
    int along = kInside;   // The edge it runs along, if any.
    int id[2] = {-1, -1};  // Not stored yet if negative.
    Point point[2];
    int edge[2];  // or kCorner
  };

  Chord GetChord(int facet, const std::array<int, 4>& side, int plane) {
    const Facet& f = facets_[facet];
    Chord c;
    int corner[2] = {-1, -1};
    for (int i = 0; i < f.n; ++i) {
      const int j = (i + 1) % f.n;
      if (side[i] == 0) {
        corner[c.size] = i;
        c.id[c.size] = f.vert[i];
        c.point[c.size] = points_[f.vert[i]];
        c.edge[c.size++] = kCorner;
      } else if (side[i] * side[j] < 0) {
        c.point[c.size] = EdgePoint(f.vert[i], f.vert[j], plane);
        c.edge[c.size++] = i;
      }
    }
    if (corner[1] >= 0) {
      if (corner[1] == corner[0] + 1) c.along = corner[0];
      if (corner[0] == 0 && corner[1] == f.n - 1) c.along = corner[1];
    }
    if (c.size == 1) {
      c.id[1] = c.id[0];
      c.point[1] = c.point[0];
      c.edge[1] = c.edge[0];
    }
    return c;
  }

  void Insert(int facet, int edge, int point) {
    if (edge >= 0 && edge < kCorner)
      inserts_.push_back({facets_[facet].seg[edge], point});
  }

  void Touch(int facet, int point) {
    refs_.push_back({facet, -1, point, point, -1});
  }

  void CrossPair(int f, int g) {
    const int id[2] = {f, g};
    std::array<int, 4> side[2];
    for (int k : {0, 1}) {
      const Facet& F = facets_[id[k]];
      const Facet& G = facets_[id[1 - k]];
      int numPos = 0, numNeg = 0;
      for (int i = 0; i < G.n; ++i) {
        const bool isShared = std::find(F.vert.begin(), F.vert.begin() + F.n,
                                        G.vert[i]) != F.vert.begin() + F.n;
        const int s = isShared ? 0 : Side(id[k], G.vert[i]);
        side[1 - k][i] = s;
        numPos += s > 0;
        numNeg += s < 0;
      }
      if (numPos == G.n || numNeg == G.n) return;
      if (numPos + numNeg == 0) {
        CrossCoplanar(f, g);
        return;
      }
    }
    Chord c[2] = {GetChord(f, side[0], g), GetChord(g, side[1], f)};
    // The usual neighbors.
    if (c[0].along >= 0 && c[1].along >= 0 &&
        facets_[f].seg[c[0].along] == facets_[g].seg[c[1].along])
      return;
    if (c[0].size == 1 && c[1].size == 1 && c[0].id[0] == c[1].id[0]) return;

    const int s = segs_.size();
    segs_.push_back({-1, -1, f, g});
    int flip;
    const int axis = MainAxis(s, flip);
    const auto compare = [&](int k, int end, int k1, int end1) {
      if (c[k].id[end] >= 0 && c[k].id[end] == c[k1].id[end1]) return 0;
      return flip * Compare(c[k].point[end], c[k1].point[end1], axis);
    };
    for (int k : {0, 1})
      if (c[k].size == 2 && compare(k, 0, k, 1) > 0) {
        std::swap(c[k].id[0], c[k].id[1]);
        std::swap(c[k].point[0], c[k].point[1]);
        std::swap(c[k].edge[0], c[k].edge[1]);
      }
    // The overlap runs from the last start to the first end.
    const int order[2] = {compare(0, 0, 1, 0), -compare(0, 1, 1, 1)};
    const int last[2] = {order[0] >= 0 ? 0 : 1, order[1] >= 0 ? 0 : 1};
    const int length = compare(last[1], 1, last[0], 0);
    if (length <= 0) segs_.pop_back();
    if (length < 0) return;
    const auto store = [&](int k, int end) {
      int& id = c[k].id[end];
      if (id < 0) id = Store(c[k].point[end]);
      return id;
    };
    int point[2];
    int edge[2][2];  // end, facet
    for (int end : {0, 1}) {
      point[end] = store(last[end], end);
      if (order[end] == 0) Unite(point[end], store(1, end));
      edge[end][0] = order[end] >= 0 ? c[0].edge[end] : c[0].along;
      edge[end][1] = order[end] <= 0 ? c[1].edge[end] : c[1].along;
    }
    if (length == 0) {
      Unite(point[0], point[1]);
      for (int k : {0, 1}) {
        // One of the two ends knows which edge it is.
        const int e = edge[0][k] != c[k].along ? edge[0][k] : edge[1][k];
        Insert(id[k], e, point[0]);
        if (e != kCorner) Touch(id[k], point[0]);
      }
      return;
    }
    for (int end : {0, 1})
      for (int k : {0, 1}) Insert(id[k], edge[end][k], point[end]);
    segs_[s].p0 = point[0];
    segs_[s].p1 = point[1];
    refs_.push_back({f, s, point[0], point[1], g});
    refs_.push_back({g, s, point[0], point[1], f});
  }

  // Coplanar facets on both sides of the line of edge i of F, of which corners
  // are on that line if side is 0.
  void TouchCoplanar(int f, int i, int g, const int side[4]) {
    const Facet& F = facets_[f];
    const Facet& G = facets_[g];
    const int end[2] = {F.vert[i], F.vert[(i + 1) % F.n]};
    const auto insert = [&](int facet, int edge, int p, int q0, int q1) {
      if (p == q0 || p == q1) return;
      const int axis = MaxAxis(Value(points_[q1].pos - points_[q0].pos));
      if (Compare(p, q0, axis) == Compare(p, q1, axis)) return;
      Insert(facet, edge, p);
      Touch(facet, p);
    };
    for (int j = 0; j < G.n; ++j) {
      if (side[j] != 0) continue;
      insert(f, i, G.vert[j], end[0], end[1]);
      const int j1 = (j + 1) % G.n;
      if (side[j1] == 0)
        for (int p : end) insert(g, j, p, G.vert[j], G.vert[j1]);
    }
  }

  void CrossCoplanar(int f, int g) {
    const int id[2] = {f, g};
    // side[k][i][j]: of corner j of the other facet to edge i of facet k.
    int side[2][4][4];
    for (int k : {0, 1}) {
      const Facet& F = facets_[id[k]];
      const Facet& G = facets_[id[1 - k]];
      for (int i = 0; i < F.n; ++i) {
        bool isApart = true;
        bool isOver = false;
        for (int j = 0; j < G.n; ++j) {
          const bool isShared =
              G.vert[j] == F.vert[i] || G.vert[j] == F.vert[(i + 1) % F.n];
          side[k][i][j] = isShared ? 0 : Side(BorderPlane(id[k], i), G.vert[j]);
          isApart &= side[k][i][j] < 0;
          isOver |= side[k][i][j] > 0;
        }
        if (isApart) return;
        if (!isOver) {
          TouchCoplanar(id[k], i, id[1 - k], side[k][i]);
          return;
        }
      }
    }
    int cross[4][4];
    for (auto& row : cross) std::fill(row, row + 4, -1);
    // Edge i of f with edge j of g, where they are known to cross.
    const auto crossing = [&](int i, int j) {
      if (cross[i][j] < 0)
        cross[i][j] = Store(EdgePoint(facets_[f].vert[i],
                                      facets_[f].vert[(i + 1) % facets_[f].n],
                                      BorderPlane(g, j)));
      return cross[i][j];
    };
    for (int k : {0, 1}) {
      // Clip the edges of G to F.
      const Facet F = facets_[id[k]];
      const Facet G = facets_[id[1 - k]];
      for (int j = 0; j < G.n; ++j) {
        const int j1 = (j + 1) % G.n;
        const vec3 dir =
            Value(points_[G.vert[j1]].pos - points_[G.vert[j]].pos);
        const int axis = MaxAxis(dir);
        const int flip = dir[axis] > 0 ? 1 : -1;
        int point[2] = {G.vert[j], G.vert[j1]};
        int edgeF[2] = {kInside, kInside};
        bool isCorner[2] = {true, true};  // of G
        bool isOut = false;
        for (int i = 0; i < F.n; ++i) {
          const int s[2] = {side[k][i][j], side[k][i][j1]};
          if (s[0] < 0 && s[1] < 0) isOut = true;
          for (int end : {0, 1})
            if (s[end] == 0 && isCorner[end])
              edgeF[end] = edgeF[end] == kInside ? i : kCorner;
        }
        if (isOut) continue;
        for (int i = 0; i < F.n && !isOut; ++i) {
          const int s[2] = {side[k][i][j], side[k][i][j1]};
          for (int end : {0, 1}) {
            if (s[end] >= 0) continue;
            // This end is outside: move it to where the edge enters.
            int p, e;
            if (s[1 - end] == 0) {
              p = G.vert[end == 0 ? j1 : j];
              e = -2;  // Already known from the other end.
            } else {
              const int i1 = (i + 1) % F.n;
              if (side[1 - k][j][i] == 0) {
                p = F.vert[i];
                e = kCorner;
              } else if (side[1 - k][j][i1] == 0) {
                p = F.vert[i1];
                e = kCorner;
              } else {
                p = k == 0 ? crossing(i, j) : crossing(j, i);
                e = i;
              }
            }
            const int order =
                flip * Compare(p, point[end], axis) * (end == 0 ? 1 : -1);
            if (order == 0) Unite(p, point[end]);
            // Prefer the corner if there is a tie.
            if (order > 0 || (order == 0 && e == kCorner)) {
              point[end] = p;
              edgeF[end] = e;
              isCorner[end] = e == -2;
            }
          }
        }
        const int length = flip * Compare(point[1], point[0], axis);
        if (length < 0) continue;
        if (length == 0) Unite(point[0], point[1]);
        for (int end : {0, 1}) {
          if (edgeF[end] == -2) {
            // The far end of this edge, where it touches F.
            const int corner = point[end] == G.vert[j] ? j : j1;
            edgeF[end] = kInside;
            for (int i = 0; i < F.n; ++i)
              if (side[k][i][corner] == 0)
                edgeF[end] = edgeF[end] == kInside ? i : kCorner;
          }
          Insert(id[k], edgeF[end], point[end]);
          if (!isCorner[end]) inserts_.push_back({G.seg[j], point[end]});
        }
        if (length == 0) {
          Touch(id[k], point[0]);
          continue;
        }
        if (segs_[G.seg[j]].p0 != G.vert[j]) std::swap(point[0], point[1]);
        refs_.push_back(
            {id[k], G.seg[j], point[0], point[1], BorderPlane(id[1 - k], j)});
      }
    }
  }

  void CrossFacets() {
    const size_t n = facets_.size();
    std::vector<Box> box(n);
    Box all;
    for (size_t i = 0; i < n; ++i) {
      for (int j = 0; j < facets_[i].n; ++j)
        box[i].Union(Value(points_[facets_[i].vert[j]].pos));
      all = all.Union(box[i]);
    }
    std::vector<std::pair<uint32_t, int>> order(n);
    for (size_t i = 0; i < n; ++i)
      order[i] = {Collider::MortonCode(box[i].Center(), all),
                  static_cast<int>(i)};
    std::sort(order.begin(), order.end());
    Vec<Box> leafBox(n);
    Vec<uint32_t> morton(n);
    for (size_t i = 0; i < n; ++i) {
      leafBox[i] = box[order[i].second];
      morton[i] = order[i].first;
    }
    const Collider collider(leafBox, morton);
    auto record = [&](int i, int j) {
      if (i < j && !IsCancelled(ctx_))
        CrossPair(order[i].second, order[j].second);
    };
    auto recorder = MakeSimpleRecorder(record);
    collider.Collisions<true>(recorder, leafBox.cview(), false);
  }

  // Split a facet's segments where they meet each other.
  void CrossRefs(const Ref& s, const Ref& t, int facet) {
    const auto same = [&](int p, int q) {
      return p == q || SameRecipe(points_[p], points_[q]);
    };
    const Ref* ref[2] = {&s, &t};
    int side[2][2];  // of each end of ref k to the other one's cut
    bool isShared[2][2];
    for (int k : {0, 1}) {
      const Ref& other = *ref[1 - k];
      const int p[2] = {ref[k]->p0, ref[k]->p1};
      for (int end : {0, 1}) {
        isShared[k][end] = same(p[end], other.p0) || same(p[end], other.p1);
        side[k][end] = isShared[k][end] ? 0
                       : other.seg < 0  ? 0
                                        : Side(other.cut, p[end]);
      }
      if (side[k][0] * side[k][1] > 0) return;
    }
    if (side[0][0] * side[0][1] < 0 && side[1][0] * side[1][1] < 0) {
      const int p = Store(PlanePoint(facet, s.cut, t.cut));
      inserts_.push_back({s.seg, p});
      inserts_.push_back({t.seg, p});
      return;
    }
    for (int k : {0, 1}) {
      // Ends of ref k on the other one.
      const Ref& other = *ref[1 - k];
      const int p[2] = {ref[k]->p0, ref[k]->p1};
      const int q[2] = {other.p0, other.p1};
      int flip;
      const int axis = other.seg < 0 ? 0 : MainAxis(other.seg, flip);
      for (int end : {0, 1}) {
        if (side[k][end] != 0) continue;
        if (isShared[k][end]) {
          Unite(p[end], q[same(p[end], q[0]) ? 0 : 1]);
          continue;
        }
        if (other.seg < 0) continue;
        const int c0 = Compare(p[end], q[0], axis);
        const int c1 = Compare(p[end], q[1], axis);
        if (c0 == 0) {
          Unite(p[end], q[0]);
        } else if (c1 == 0) {
          Unite(p[end], q[1]);
        } else if (c0 != c1) {
          inserts_.push_back({other.seg, p[end]});
        }
      }
    }
  }

  void CrossSegments() {
    std::stable_sort(
        refs_.begin(), refs_.end(),
        [](const Ref& a, const Ref& b) { return a.facet < b.facet; });
    std::vector<Box> box;
    for (size_t i = 0; i < refs_.size();) {
      size_t end = i;
      box.clear();
      for (; end < refs_.size() && refs_[end].facet == refs_[i].facet; ++end) {
        const auto& p = points_[refs_[end].p0].pos;
        const auto& q = points_[refs_[end].p1].pos;
        const double e =
            2 * std::max({p.x.e, p.y.e, p.z.e, q.x.e, q.y.e, q.z.e, 1.0});
        Box b(Value(p), Value(q));
        b.min -= vec3(e);
        b.max += vec3(e);
        box.push_back(b);
      }
      for (size_t j = i; j < end; ++j)
        for (size_t k = j + 1; k < end; ++k)
          if (box[j - i].DoesOverlap(box[k - i]))
            CrossRefs(refs_[j], refs_[k], refs_[i].facet);
      i = end;
    }
  }

  // ------------------------------------------------------------ Arrangement

  void SplitSegments() {
    std::sort(inserts_.begin(), inserts_.end());
    std::vector<std::vector<int>> split;
    std::vector<int> splitOf(segs_.size(), -1);
    for (size_t i = 0; i < inserts_.size();) {
      const int seg = inserts_[i].first;
      const Segment& s = segs_[seg];
      std::vector<int> list = {s.p0, s.p1};
      for (; i < inserts_.size() && inserts_[i].first == seg; ++i)
        if (list.back() != inserts_[i].second)
          list.push_back(inserts_[i].second);
      int flip;
      const int axis = MainAxis(seg, flip);
      std::sort(list.begin(), list.end(),
                [&](int p, int q) { return flip * Compare(p, q, axis) < 0; });
      for (size_t k = 1; k < list.size(); ++k)
        if (Compare(list[k - 1], list[k], axis) == 0)
          Unite(list[k - 1], list[k]);
      splitOf[seg] = split.size();
      split.push_back(std::move(list));
    }
    parent_.resize(points_.size());
    std::iota(parent_.begin(), parent_.end(), 0);
    for (const auto& e : equal_) {
      const int p = Find(e.first);
      const int q = Find(e.second);
      // Keep the lowest, since sums are exact and come first.
      parent_[std::max(p, q)] = std::min(p, q);
    }
    chainStart_.reserve(segs_.size() + 1);
    for (size_t seg = 0; seg < segs_.size(); ++seg) {
      chainStart_.push_back(chain_.size());
      if (splitOf[seg] < 0) {
        chain_.push_back(Find(segs_[seg].p0));
        chain_.push_back(Find(segs_[seg].p1));
      } else {
        for (int p : split[splitOf[seg]]) {
          p = Find(p);
          if (static_cast<int>(chain_.size()) == chainStart_.back() ||
              chain_.back() != p)
            chain_.push_back(p);
        }
      }
    }
    chainStart_.push_back(chain_.size());
  }

  // Sign of the turn from one half edge to another in their facet.
  int Turn(const Half& a, const Half& b) const {
    if (a.seg == b.seg) return 0;
    const Vec3<Approx>& n = planes_[a.facet].n;
    const int axis = MaxAxis(Value(n));
    const int flip =
        (n[axis].v > 0 ? 1 : -1) * (a.forward ? 1 : -1) * (b.forward ? 1 : -1);
    const int i = (axis + 1) % 3, j = (axis + 2) % 3;
    const auto da = Direction(a.seg), db = Direction(b.seg);
    int sign = Sign(da[i] * db[j] - da[j] * db[i]);
    if (sign == 0) {
      const auto ea = ExactDirection(a.seg), eb = ExactDirection(b.seg);
      sign = Sign(ea[i] * eb[j] - ea[j] * eb[i]);
    }
    return flip * sign;
  }

  // Trace the boundaries of the cells of each facet.
  void TraceLoops() {
    std::vector<Half> list;
    size_t r = 0;
    for (int f = 0; f < static_cast<int>(facets_.size()); ++f) {
      const Facet& F = facets_[f];
      const int first = half_.size();
      for (int i = 0; i < F.n; ++i) {
        const int seg = F.seg[i];
        const bool forward = segs_[seg].p0 == F.vert[i];
        const int begin = chainStart_[seg];
        const int size = chainStart_[seg + 1] - begin - 1;
        for (int k = 0; k < size; ++k) {
          const int j = forward ? begin + k : begin + size - k;
          Half h = {chain_[j], chain_[forward ? j + 1 : j - 1], f, seg,
                    forward};
          h.next = half_.size() + 1;
          half_.push_back(h);
        }
      }
      const int numBorder = half_.size() - first;
      half_.back().next = first;

      list.clear();
      for (; r < refs_.size() && refs_[r].facet == f; ++r) {
        const Ref& ref = refs_[r];
        if (ref.seg < 0) continue;
        int k = chainStart_[ref.seg];
        const int p0 = Find(ref.p0), p1 = Find(ref.p1);
        while (chain_[k] != p0) ++k;
        for (; chain_[k] != p1; ++k)
          list.push_back({chain_[k], chain_[k + 1], f, ref.seg, true});
      }
      if (!list.empty()) {
        // Drop the pieces that are on the border or doubled.
        const auto key = [](const Half& h) {
          return std::minmax(h.start, h.end);
        };
        const auto less = [&](const Half& a, const Half& b) {
          return key(a) < key(b);
        };
        std::sort(list.begin(), list.end(), less);
        std::vector<std::pair<int, int>> border;
        for (int i = 0; i < numBorder; ++i)
          border.push_back(key(half_[first + i]));
        std::sort(border.begin(), border.end());
        for (size_t i = 0; i < list.size(); ++i) {
          if (i > 0 && key(list[i]) == key(list[i - 1])) continue;
          if (std::binary_search(border.begin(), border.end(),
                                 std::pair<int, int>(key(list[i]))))
            continue;
          half_.push_back(list[i]);
          Half back = list[i];
          std::swap(back.start, back.end);
          back.forward = false;
          half_.push_back(back);
        }
        if (static_cast<int>(half_.size()) > first + numBorder)
          Link(first, numBorder);
      }
      for (int h = first; h < static_cast<int>(half_.size()); ++h) {
        if (half_[h].loop >= 0) continue;
        for (int i = h; half_[i].loop < 0; i = half_[i].next)
          half_[i].loop = numLoop_;
        ++numLoop_;
      }
    }
  }

  // Set next for a facet with inner edges, which follow the border in pairs.
  void Link(int first, int numBorder) {
    std::vector<int> out(half_.size() - first);
    std::iota(out.begin(), out.end(), first);
    std::sort(out.begin(), out.end(), [&](int a, int b) {
      return std::tie(half_[a].start, a) < std::tie(half_[b].start, b);
    });
    const auto isBorder = [&](int h) { return h < first + numBorder; };
    const auto reverse = [&](int h) {
      return ((h - first - numBorder) ^ 1) + first + numBorder;
    };
    for (size_t i = 0; i < out.size();) {
      size_t end = i + 1;
      while (end < out.size() && half_[out[end]].start == half_[out[i]].start)
        ++end;
      // Counter-clockwise from the first, which is on the border if any is.
      const Half& ref = half_[out[i]];
      if (end - i > 2 || (end - i == 2 && isBorder(out[i]))) {
        std::vector<std::pair<int, int>> order;  // half turn, half
        for (size_t k = i + 1; k < end; ++k)
          order.push_back({Turn(ref, half_[out[k]]), out[k]});
        std::sort(
            order.begin(), order.end(), [&](const auto& a, const auto& b) {
              if (a.first != b.first) return a.first > b.first;
              return a.first != 0 && Turn(half_[a.second], half_[b.second]) > 0;
            });
        for (size_t k = i + 1; k < end; ++k) out[k] = order[k - i - 1].second;
      }
      if (isBorder(out[i])) {
        // The border comes in after the last one.
        const int prev = out[i] == first ? first + numBorder - 1 : out[i] - 1;
        half_[prev].next = out[end - 1];
      } else {
        half_[reverse(out[i])].next = out[end - 1];
      }
      for (size_t k = i + 1; k < end; ++k)
        half_[reverse(out[k])].next = out[k - 1];
      i = end;
    }
  }

  // --------------------------------------------------------- Classification

  // Sign of the turn between the facets of two halves, about the edge's
  // direction of the first one's segment.
  int TurnAbout(const Half& a, const Half& b, int seg, bool forward) const {
    if (a.facet == b.facet) return 0;
    const Segment& s = segs_[seg];
    const int flip = forward ? 1 : -1;
    if (s.f == a.facet && s.g == b.facet) return flip;
    if (s.g == a.facet && s.f == b.facet) return -flip;
    const Plane& P = planes_[a.facet];
    const Plane& Q = planes_[b.facet];
    int sign = Sign(Dot(Cross(P.n, Q.n), Direction(seg)));
    if (sign == 0)
      sign = Sign(Dot(Cross(P.exactN, Q.exactN), ExactDirection(seg)));
    return flip * sign;
  }

  bool SameWay(const Half& a, const Half& b) const {
    const Plane& P = planes_[a.facet];
    const Plane& Q = planes_[b.facet];
    int sign = Sign(Dot(P.n, Q.n));
    if (sign == 0) sign = Sign(Dot(P.exactN, Q.exactN));
    return sign > 0;
  }

  std::vector<char> isInner_;  // by loop

  void PairHalves() {
    isInner_.assign(numLoop_, false);
    // Group by the lower vert, then by the other one.
    std::vector<int> begin(points_.size() + 1);
    for (const Half& h : half_) ++begin[std::min(h.start, h.end) + 1];
    for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i - 1];
    std::vector<std::pair<int, int>> order(half_.size());
    std::vector<int> next = begin;
    for (size_t i = 0; i < half_.size(); ++i) {
      const auto ends = std::minmax(half_[i].start, half_[i].end);
      order[next[ends.first]++] = {ends.second, static_cast<int>(i)};
    }
    std::vector<int> list;
    for (size_t v = 0; v < points_.size(); ++v) {
      std::sort(order.begin() + begin[v], order.begin() + begin[v + 1]);
      for (int i = begin[v]; i < begin[v + 1];) {
        list.clear();
        const int end = order[i].first;
        for (; i < begin[v + 1] && order[i].first == end; ++i)
          list.push_back(order[i].second);
        PairAround(list);
      }
    }
  }

  // The halves around one edge.
  void PairAround(std::vector<int>& list) {
    if (list.size() == 1) {
      isInner_[half_[list[0]].loop] = true;
      return;
    }
    // Look along the first half. Halves in that direction have their outside
    // on the counter-clockwise side, the others on the clockwise side.
    const Half first = half_[list[0]];
    const auto isUp = [&](int h) { return half_[h].start == first.start; };
    // Counter-clockwise order from one half to another: 1 before a half turn,
    // 0 for same or opposite, -1 after.
    const auto turn = [&](int a, int b) {
      const int sign = TurnAbout(half_[a], half_[b], first.seg, first.forward);
      return isUp(a) == isUp(b) ? sign : -sign;
    };
    const auto isSame = [&](int a, int b) {
      if (half_[a].facet == half_[b].facet) return isUp(a) == isUp(b);
      return SameWay(half_[a], half_[b]) == (isUp(a) == isUp(b));
    };
    struct Entry {
      int half;
      int quadrant;
    };
    std::vector<Entry> sorted = {{list[0], 0}};
    for (size_t i = 1; i < list.size(); ++i) {
      const int t = turn(list[0], list[i]);
      sorted.push_back({list[i], t > 0                      ? 1
                                 : t < 0                    ? 3
                                 : isSame(list[0], list[i]) ? 0
                                                            : 2});
    }
    const auto before = [&](const Entry& a, const Entry& b) {
      if (a.quadrant != b.quadrant) return a.quadrant < b.quadrant;
      return a.quadrant % 2 == 1 && turn(a.half, b.half) > 0;
    };
    if (sorted.size() > 2) std::sort(sorted.begin(), sorted.end(), before);

    // Facets at the same angle act as one, seen from both sides.
    struct Sheet {
      int half;
      bool hasUp, hasDown;
    };
    std::vector<Sheet> sheets;
    for (size_t i = 0; i < sorted.size(); ++i) {
      const int h = sorted[i].half;
      const bool isNew = i == 0 || before(sorted[i - 1], sorted[i]);
      if (isNew) sheets.push_back({h, false, false});
      Sheet& s = sheets.back();
      (isUp(h) ? s.hasUp : s.hasDown) = true;
      if (h != s.half) {
        // The lowest facet stands for all.
        const int drop = half_[h].facet < half_[s.half].facet ? s.half : h;
        isInner_[half_[drop].loop] = true;
        s.half = drop == h ? s.half : h;
      }
    }
    for (size_t i = 0; i < sheets.size(); ++i) {
      const Sheet& s = sheets[i];
      const Sheet& t = sheets[(i + 1) % sheets.size()];
      const bool isOpenS = s.hasUp && !s.hasDown;
      const bool isOpenT = t.hasDown && !t.hasUp;
      if (isOpenS && isOpenT) {
        half_[s.half].pair = t.half;
        half_[t.half].pair = s.half;
      } else {
        // Something solid is between them.
        if (s.hasUp) isInner_[half_[s.half].loop] = true;
        if (t.hasDown) isInner_[half_[t.half].loop] = true;
      }
    }
  }

  vec3 ToWorld(vec3 p) const { return p * grid_ + offset_; }
  vec3 WorldPoint(int p) const { return ToWorld(Value(points_[p].pos)); }
  vec3 WorldNormal(int f) const {
    return la::normalize(Value(planes_[f].n) * (grid_.x / grid_));
  }

  // Which side of the triangle abc the point d is on.
  static int Orient(vec3 a, vec3 b, vec3 c, vec3 d) {
    b -= a;
    c -= a;
    d -= a;
    const int sign = Sign(Dot(Cross(ToApprox(b), ToApprox(c)), ToApprox(d)));
    return sign != 0 ? sign : Sign(Dot(Cross(ToInt(b), ToInt(c)), ToInt(d)));
  }

  // Whether two triangles on the grid touch.
  static bool DoTouch(const std::array<vec3, 3>& a,
                      const std::array<vec3, 3>& b) {
    const std::array<vec3, 3>* tri[2] = {&a, &b};
    int side[2][3];  // of the corners to the other one's plane
    for (int k : {0, 1}) {
      const auto& t = *tri[1 - k];
      for (int i : {0, 1, 2})
        side[k][i] = Orient(t[0], t[1], t[2], (*tri[k])[i]);
      if (std::abs(side[k][0] + side[k][1] + side[k][2]) == 3) return false;
    }
    for (int k : {0, 1})
      for (int i : {0, 1, 2}) {
        // Does this edge go through the other triangle? If it is in its plane,
        // other edges tell.
        const int j = (i + 1) % 3;
        if (side[k][i] == side[k][j]) continue;
        const auto& t = *tri[1 - k];
        bool hasPos = false, hasNeg = false;
        for (int l : {0, 1, 2}) {
          const int turn =
              Orient((*tri[k])[i], (*tri[k])[j], t[l], t[(l + 1) % 3]);
          hasPos |= turn > 0;
          hasNeg |= turn < 0;
        }
        if (!hasPos || !hasNeg) return true;
      }
    return false;
  }

  // Whether the point p of the grid is in the sum: the mirrored B placed at p
  // touches A.
  bool IsInSum(vec3 p) const {
    bool doTouch = false;
    const vec3 margin = 4.0 * grid_;
    const auto world = [&](vec3 v, const Operand& P) {
      return v * grid_ + P.offset;
    };
    auto recordA = [&](int, int i) {
      if (doTouch) return;
      std::array<vec3, 3> a, mirrored;
      Box query;
      for (int k : {0, 1, 2}) {
        a[k] = A_.pos[A_.tri[i][k]];
        mirrored[k] = p - a[k];
        query.Union(world(mirrored[k], B_));
      }
      query.min -= margin;
      query.max += margin;
      auto recordB = [&](int, int j) {
        const ivec3& t = B_.tri[j];
        doTouch = doTouch ||
                  DoTouch(mirrored, {B_.pos[t[0]], B_.pos[t[1]], B_.pos[t[2]]});
      };
      auto recorder = MakeSimpleRecorder(recordB);
      b_.collider_.Collisions(recorder, [&](int) { return query; }, 1, false);
    };
    auto recorder = MakeSimpleRecorder(recordA);
    const vec3 center = world(p, A_) + B_.offset;
    const Box box(center - b_.bBox_.max - margin,
                  center - b_.bBox_.min + margin);
    a_.collider_.Collisions(recorder, [&](int) { return box; }, 1, false);
    if (doTouch) return true;
    // Otherwise one can still contain a part of the other.
    if (!isSweep_)
      for (int v : partVertB_)
        if (IsInside(A_, a_, p - B_.pos[v])) return true;
    for (int v : partVertA_)
      if (IsInside(B_, b_, p - A_.pos[v])) return true;
    return false;
  }

  // How often an operand winds around a point of the grid, by an exact count of
  // the triangles above it. PointWinding would take what is closer than epsilon
  // for a tie.
  template <typename F>
  static int Winding(const Operand& P, const Impl& impl, vec3 point, F useTri) {
    const vec3 grid = P.grid;
    const vec3 world = point * grid + P.offset;
    Box query(world - 4.0 * grid, world + 4.0 * grid);
    query.max.z = std::numeric_limits<double>::infinity();
    int winding = 0;
    auto record = [&](int, int tri) {
      if (!useTri(tri)) return;
      Vec3<Int<1>> v[3];
      for (int i : {0, 1, 2}) v[i] = ToInt(P.pos[P.tri[tri][i]] - point);
      int side = 0;
      for (int i : {0, 1, 2}) {
        const auto& a = v[i];
        const auto& b = v[(i + 1) % 3];
        // Ties go as if the point were a bit further in x, and less so in y.
        int sign = Sign(a.x * b.y - a.y * b.x);
        if (sign == 0) sign = Sign(a.y - b.y);
        if (sign == 0) sign = Sign(b.x - a.x);
        if (sign == 0 || sign == -side) return;
        side = sign;
      }
      const int above = Sign(Dot(Cross(v[0], v[1]), v[2]));
      if (above == side) winding += side;
    };
    auto recorder = MakeSimpleRecorder(record);
    impl.collider_.Collisions(recorder, [&](int) { return query; }, 1, false);
    return winding;
  }

  static bool IsInside(const Operand& P, const Impl& impl, vec3 point) {
    return Winding(P, impl, point, [](int) { return true; }) > 0;
  }

  std::vector<int> partVertA_, partVertB_;

  static std::vector<int> PartVerts(const Impl& m) {
    const std::vector<int> part = PartOfVert(m);
    std::vector<int> verts;
    for (size_t v = 0; v < part.size(); ++v)
      if (part[v] == static_cast<int>(v)) verts.push_back(v);
    return verts;
  }

  void Classify() {
    partVertA_ = PartVerts(a_);
    partVertB_ = PartVerts(b_);
    DisjointSets sets(numLoop_);
    for (const Half& h : half_)
      if (h.pair >= 0) sets.unite(h.loop, half_[h.pair].loop);
    for (int i = 0; i < numLoop_; ++i)
      if (isInner_[i]) isInner_[sets.find(i)] = true;
    // For each surface left, test points next to its longest edges, far enough
    // for the errors of approximate points and normals not to matter.
    constexpr double kDistance = 1024;
    struct Sample {
      int set;
      double score;
      vec3 pos;
    };
    std::vector<Sample> samples;
    for (int i = 0; i < static_cast<int>(half_.size()); ++i) {
      const Half& h = half_[i];
      if (h.pair < i) continue;
      const int set = sets.find(h.loop);
      if (isInner_[set]) continue;
      const vec3 start = Value(points_[h.start].pos);
      const vec3 end = Value(points_[h.end].pos);
      const double length = la::length(end - start);
      if (length < 16 * kDistance) continue;
      // Go into the middle of the empty sector.
      const vec3 along = (end - start) / length;
      const vec3 nh = la::normalize(Value(planes_[h.facet].n));
      const vec3 nk = la::normalize(Value(planes_[half_[h.pair].facet].n));
      const vec3 dh = la::cross(nh, along);
      const vec3 dk = la::cross(along, nk);
      double angle =
          std::atan2(la::dot(la::cross(dh, dk), along), la::dot(dh, dk));
      if (angle < 0) angle += kTwoPi;
      const vec3 out = std::cos(angle / 2) * dh + std::sin(angle / 2) * nh;
      const double width = std::min(angle, 1.0);
      if (length * width < 16 * kDistance) continue;
      vec3 p = (start + end) / 2.0 + kDistance / width * out;
      for (int axis : {0, 1, 2}) p[axis] = std::round(p[axis]);
      samples.push_back({set, -length * width, p});
    }
    std::stable_sort(
        samples.begin(), samples.end(), [](const Sample& a, const Sample& b) {
          return std::tie(a.set, a.score) < std::tie(b.set, b.score);
        });
    // More than one, in case the first is in a very thin cell.
    constexpr int kMaxTries = 8;
    keepLoop_.assign(numLoop_, false);
    int numTry = 0;
    for (size_t i = 0; i < samples.size(); ++i) {
      const int set = samples[i].set;
      numTry = i > 0 && samples[i - 1].set == set ? numTry + 1 : 0;
      if (numTry < kMaxTries && !keepLoop_[set])
        keepLoop_[set] = !IsInSum(samples[i].pos);
    }
    for (int i = 0; i < numLoop_; ++i) keepLoop_[i] = keepLoop_[sets.find(i)];
  }

  // ---------------------------------------------------------------- Output

  void Output(Impl& out) {
    const int numHalf = half_.size();
    const auto keep = [&](int h) { return keepLoop_[half_[h].loop]; };
    // Drop edges inside of a facet.
    const auto isFlat = [&](int h) {
      return half_[half_[h].pair].facet == half_[h].facet;
    };
    // The halves around a vert, linked through their pairs, share one vert. But
    // a face must not have a vert twice, since its triangles could then connect
    // it to itself. So where a facet comes back, continue with a copy.
    std::vector<int> vert(numHalf, -1);
    std::vector<int> lastVert(facets_.size(), -1);
    struct Copies {
      int first, last;  // verts
      int facet;
    };
    std::vector<Copies> copies;
    for (int start = 0; start < numHalf; ++start) {
      if (!keep(start) || isFlat(start) || vert[start] >= 0) continue;
      const int first = out.vertPos_.size();
      int v = first - 1;
      int h = start;
      do {
        const bool isNewFace = !isFlat(h);
        h = half_[half_[h].pair].next;
        int& last = lastVert[half_[h].facet];
        if (v < first || (isNewFace && last == v)) {
          out.vertPos_.push_back(WorldPoint(half_[h].start));
          ++v;
        }
        last = v;
        vert[h] = v;
      } while (h != start);
      if (v > first) copies.push_back({first, v, half_[start].facet});
    }
    Vec<int> faceEdge;
    Vec<Halfedge> faceHalfedge;
    Vec<TriRef> halfedgeRef;
    const auto addEdge = [&](int v0, int v1, int pair, int facet) {
      faceHalfedge.push_back({v0, v1, pair, v0});
      halfedgeRef.push_back({0, 0, -1, facet});
      return static_cast<int>(faceHalfedge.size()) - 1;
    };
    const auto addFace = [&](int begin, int facet) {
      faceEdge.push_back(begin);
      out.faceNormal_.push_back(WorldNormal(facet));
    };
    const auto end = [&](int h) { return vert[half_[h].next]; };
    std::vector<int> new2old, old2new(numHalf, -1);
    for (int h = 0; h < numHalf;) {
      const int f = half_[h].facet;
      const int begin = faceHalfedge.size();
      for (; h < numHalf && half_[h].facet == f; ++h) {
        if (!keep(h) || isFlat(h)) continue;
        old2new[h] = addEdge(vert[h], end(h), -1, f);
        new2old.push_back(h);
      }
      if (static_cast<int>(faceHalfedge.size()) > begin) addFace(begin, f);
    }
    // Two halves that have different copies get a face without area in between.
    std::map<std::pair<int, int>, int> between;  // edges from copy to copy
    for (const int h : new2old) {
      const int k = half_[h].pair;
      const int facet = half_[h].facet;
      if (vert[h] == end(k) && vert[k] == end(h)) {
        faceHalfedge[old2new[h]].pairedHalfedge = old2new[k];
      } else if (h < k) {
        const int begin = faceHalfedge.size();
        const auto connect = [&](int half, int next) {
          const int e = addEdge(end(half), vert[half], old2new[half], facet);
          faceHalfedge[old2new[half]].pairedHalfedge = e;
          if (vert[half] != next)
            between[{vert[half], next}] = addEdge(vert[half], next, -1, facet);
        };
        connect(h, end(k));
        connect(k, end(h));
        addFace(begin, facet);
      }
    }
    // More than two copies leave a gap in the middle.
    for (const Copies& c : copies)
      for (int v = c.first + 1; v < c.last; ++v) {
        addFace(faceHalfedge.size(), c.facet);
        const int corner[4] = {c.first, v + 1, v, c.first};
        for (int i : {0, 1, 2})
          between[{corner[i], corner[i + 1]}] =
              addEdge(corner[i], corner[i + 1], -1, c.facet);
      }
    for (const auto& e : between)
      faceHalfedge[e.second].pairedHalfedge =
          between.at({e.first.second, e.first.first});
    faceEdge.push_back(faceHalfedge.size());
    if (faceHalfedge.empty()) return;
    out.CalculateBBox();
    out.Face2Tri(faceEdge, faceHalfedge, halfedgeRef);
    out.meshRelation_.originalID = 0;
    out.meshRelation_.meshIDtransform[0] = {0};
    out.RemoveDegenerates();
    out.RemoveUnreferencedVerts();
    out.SortGeometry();
    out.InitializeOriginal(0);
    out.SetFaceAndVertNormals();
  }
};
}  // namespace

namespace manifold {

/**
 * Makes this the minkowski sum of two solids that are not empty, or the sweep
 * of b over the surface of a. Leaves it unfinished if cancelled.
 */
void Manifold::Impl::Convolve(const Impl& a, const Impl& b, bool isSweep,
                              ExecutionContext::Impl* ctx) {
  Convolution(a, b, isSweep, ctx).Run(*this);
}
}  // namespace manifold
