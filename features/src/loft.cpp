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

#include "manifold/features/loft.h"

#include <algorithm>
#include <array>
#include <functional>
#include <numeric>
#include <set>

#include "manifold/cross_section.h"
#include "manifold/math.h"

// A loft is made of steps, each from one profile to the next. There are two
// ways to make a step:
//
// Join() connects the same points of two profiles that hardly differ in more
// than size and place, like in a finely divided curve, or all points with a
// tip.
//
// Solver pairs up any two profiles, so that the sides are straight lines from
// one outline to the other. A part or a hole that becomes several ones is first
// divided along the lines in the middle between them. If that doesn't work, one
// without a partner is connected to another one by a cut, or ends at a point on
// the way. This plan, with one pairing for all and a check for crossings, comes
// from madhephaestus and JCSG:
// https://github.com/elalish/manifold/discussions/2341. Only the idea is from
// there, not the code. The cheapest pairing comes from dynamic programming,
// like in Fuchs, Kedem and Uselton, "Optimal surface reconstruction from planar
// contours" (1977).
//
// All of this is in 2D. What comes out is a list of cross-sections in which
// each point keeps its place in the list, and Manifold::Sweep makes the solid
// from them. It also cleans up the sides if they cross in any case.

namespace {
using namespace manifold;

double SignedArea(const SimplePolygon& c) {
  double sum = 0;
  for (size_t i = 0; i < c.size(); ++i)
    sum += la::cross(c[i] - c[0], c[(i + 1) % c.size()] - c[0]);
  return sum / 2;
}

double TotalSignedArea(const Polygons& polys) {
  double sum = 0;
  for (const SimplePolygon& c : polys) sum += SignedArea(c);
  return sum;
}

// 1 if a point is on the left of the line from a to b, and -1 on the right
int Side(vec2 a, vec2 b, vec2 v) {
  const double area = la::cross(b - a, v - a);
  return (area > 0) - (area < 0);
}

// How often polygons wind around a point
int Winding(vec2 v, const Polygons& polys) {
  int winding = 0;
  for (const SimplePolygon& c : polys) {
    for (size_t i = 0; i < c.size(); ++i) {
      const vec2 a = c[i];
      const vec2 b = c[(i + 1) % c.size()];
      if ((a.y <= v.y) == (b.y <= v.y)) continue;
      const int side = Side(a, b, v);
      if (side == (b.y > a.y ? 1 : -1)) winding += side;
    }
  }
  return winding;
}

constexpr double kInf = std::numeric_limits<double>::infinity();
// How far the same points of two profiles can be apart, as a part of the radius
constexpr double kClose = 0.05;
// How close the triangles are to twisted sides, as a part of the size
constexpr double kTolerance = 0.01;

// The indices below n in this order, and equal ones as they are. All sorts use
// this one, as each other type would add several KB to the WASM bundle.
std::vector<int> Order(int n, const std::function<bool(int, int)>& isBefore) {
  std::vector<int> order(n);
  std::iota(order.begin(), order.end(), 0);
  // Not std::cref, which older versions of clang can't compile here.
  std::stable_sort(order.begin(), order.end(),
                   [&isBefore](int a, int b) { return isBefore(a, b); });
  return order;
}

// Smaller in the WASM bundle than the insert of a vector
void Append(SimplePolygon& to, const SimplePolygon& points) {
  for (const vec2& v : points) to.push_back(v);
}

// Some outlines, averaged along their edges
struct Measure {
  double length = 0;
  vec2 center;
  double radius = 0;  // the mean distance from the center

  explicit Measure(const Polygons& polys) {
    const vec2 origin = polys[0][0];
    vec2 sum(0.0);
    double sumSq = 0;
    for (const SimplePolygon& c : polys) {
      for (size_t i = 0; i < c.size(); ++i) {
        const vec2 a = c[i] - origin;
        const vec2 b = c[(i + 1) % c.size()] - origin;
        const double l = la::length(b - a);
        length += l;
        sum += l * (a + b) / 2.0;
        sumSq += l * (la::dot(a, a) + la::dot(a, b) + la::dot(b, b)) / 3;
      }
    }
    if (length > 0) sum /= length;
    if (length > 0)
      radius = std::sqrt(std::max(0.0, sumSq / length - la::length2(sum)));
    center = origin + sum;
  }
};

// A closed outline by the length along it, which goes on after each turn
struct Outline {
  SimplePolygon pos;
  std::vector<double> at = {0.0};  // where each point is, and the whole length

  explicit Outline(const SimplePolygon& c) : pos(c) {
    for (size_t i = 0; i < c.size(); ++i)
      at.push_back(at.back() + la::length(c[(i + 1) % c.size()] - c[i]));
  }

  double Length() const { return at.back(); }
  int NumPoint() const { return pos.size(); }
  vec2 Point(int i) const { return pos[i % NumPoint()]; }
  double At(int i) const {
    return at[i % NumPoint()] + i / NumPoint() * Length();
  }

  // The first point from this place on
  int Next(double s) const {
    const int turns = Length() > 0 ? std::floor(s / Length()) : 0;
    // This rounds like At().
    const auto isBefore = [&](double x, double s) {
      return x + turns * Length() < s;
    };
    return std::lower_bound(at.begin(), at.end() - 1, s, isBefore) -
           at.begin() + turns * NumPoint();
  }

  vec2 operator()(double s) const {
    const int i = Next(s);
    // Rounding can't make a second point next to one of the outline.
    const double tiny = 1e-12 * Length();
    if (i == 0 || At(i) <= s + tiny) return Point(i);
    if (At(i - 1) >= s - tiny) return Point(i - 1);
    return la::lerp(Point(i - 1), Point(i),
                    (s - At(i - 1)) / (At(i) - At(i - 1)));
  }
};

// The closest place on some outlines. It goes to a point closer than snap.
struct Nearest {
  int contour = 0;
  double at = 0;  // by the length along the contour
  vec2 pos;
  double distance = kInf;

  Nearest(const Polygons& polys, vec2 v, double snap = 0) {
    for (size_t c = 0; c < polys.size(); ++c) {
      double start = 0;
      for (size_t i = 0; i < polys[c].size(); ++i) {
        const vec2 a = polys[c][i];
        const vec2 b = polys[c][(i + 1) % polys[c].size()];
        const double l = la::length(b - a);
        double part =
            l > 0 ? la::clamp(la::dot(v - a, b - a) / l / l, 0.0, 1.0) : 0;
        const double d = la::length(v - la::lerp(a, b, part));
        if (d < distance - kMinRelativePrecision * d) {
          if (part * l < snap) part = 0;
          if ((1 - part) * l < snap) part = 1;
          contour = c;
          at = start + part * l;
          pos = la::lerp(a, b, part);
          distance = d;
        }
        start += l;
      }
    }
  }
};

// How far a point is from the line between two others
double Distance(vec2 v, vec2 a, vec2 b) {
  const double sq = la::length2(b - a);
  const double part =
      sq > 0 ? la::clamp(la::dot(v - a, b - a) / sq, 0.0, 1.0) : 0;
  return la::length(v - la::lerp(a, b, part));
}

// By how much an outline turns from a to b to c, in radians
double Turn(vec2 a, vec2 b, vec2 c) {
  return std::abs(math::atan2(la::cross(b - a, c - b), la::dot(b - a, c - b)));
}

// Points of an outline at about the same distances, and sharp corners between
// them
struct Samples {
  static constexpr int kMost = 3;  // how many go in one step
  Outline outline;
  std::vector<double> at;
  SimplePolygon pos;
  // to the next ones, with the length, which is infinite around a corner
  std::vector<std::array<vec3, kMost + 1>> chord;

  // on: more points on the outline
  Samples(const SimplePolygon& c, double step, const SimplePolygon& on = {})
      : outline(c) {
    step = std::min(step, outline.Length() / 8);
    const double sharp = radians(25);
    std::vector<double> all;
    for (const vec2& v : on) all.push_back(Nearest({c}, v).at);
    double last = -kInf;
    for (int i = 0; i < outline.NumPoint(); ++i) {
      const double from = outline.At(i);
      const double to = outline.At(i + 1);
      if (from - last < step / 2 && to - from < step &&
          (from - last < step / 4 || Turn(outline.Point(i + c.size() - 1), c[i],
                                          outline.Point(i + 1)) < sharp))
        continue;
      last = from;
      const int num = std::max(1.0, std::ceil((to - from) / step - 1e-9));
      for (int k = 0; k < num; ++k)
        all.push_back(la::lerp(from, to, static_cast<double>(k) / num));
    }
    for (const int i :
         Order(all.size(), [&](int i, int j) { return all[i] < all[j]; }))
      if (at.empty() || !(all[i] - at.back() < 1e-3 * step))
        at.push_back(all[i]);
    for (const double s : at) pos.push_back(outline(s));
    const auto point = [&](size_t i) { return pos[i % pos.size()]; };
    chord.resize(pos.size());
    for (size_t i = 0; i < pos.size(); ++i) {
      double length = 0;
      for (int k = 1; k <= kMost; ++k) {
        if (k > 1 &&
            Turn(point(i + k - 2), point(i + k - 1), point(i + k)) >= sharp)
          length = kInf;
        const vec2 d = point(i + k) - pos[i];
        chord[i][k] = vec3(d, length + la::length(d));
      }
    }
  }

  int Size() const { return pos.size(); }
  // Where sample i is. They go on after the last one.
  double At(int i) const {
    return at[i % Size()] + i / Size() * outline.Length();
  }
  int Closest(vec2 v) const {
    const auto closer = [v](vec2 p, vec2 q) {
      return la::length2(p - v) < la::length2(q - v);
    };
    return std::min_element(pos.begin(), pos.end(), closer) - pos.begin();
  }
};

bool IsHole(const SimplePolygon& c) {
  return c.size() == 1 || SignedArea(c) < 0;
}

// The numbers of parts and of holes
ivec2 Count(const Polygons& polys) {
  ivec2 num(0, 0);
  for (const SimplePolygon& c : polys) ++num[IsHole(c)];
  return num;
}

size_t NumPoint(const Polygons& polys) {
  size_t num = 0;
  for (const SimplePolygon& c : polys) num += c.size();
  return num;
}

// Both profiles of a step together
struct Scale {
  double length = 0;
  double radius = 0;
  double size = 0;
  vec2 offset;  // from the first one to the second one, if it's far away

  explicit Scale(const Polygons (&profiles)[2]) {
    vec2 center[2];
    for (const int s : {0, 1}) {
      const Measure m(profiles[s]);
      length += m.length / 2;
      radius += m.radius / 2;
      size = std::max(
          {size, std::sqrt(TotalSignedArea(profiles[s])), m.radius / 10});
      center[s] = m.center;
    }
    offset = center[1] - center[0];
    offset *= std::max(0.0, 1 - radius / la::length(offset));
  }
};

// A mirror line through the center of a profile, or a half turn around it if it
// has no axis
struct Symmetry {
  vec2 center = vec2(0.0);
  vec2 axis = vec2(0.0);

  bool IsTurn() const { return axis == vec2(0.0); }
  vec2 operator()(vec2 v) const {
    return center + 2 * la::dot(v - center, axis) * axis - (v - center);
  }
  // Where an outline crosses the line, starting with all places where it goes
  // to the left. If the outline is symmetric, it's one in each direction. A
  // part of it can be along the line.
  SimplePolygon Crossings(const SimplePolygon& c, double tiny) const {
    SimplePolygon out[2];
    const int n = c.size();
    const auto side = [&](int i) {
      const double d = la::cross(axis, c[i % n] - center);
      return std::abs(d) < tiny ? 0.0 : d;
    };
    int last = 0;
    while (last < n && side(last) == 0) ++last;
    for (int i = last + 1, end = last + n; i <= end; ++i) {
      const double a = side(last);
      const double b = side(i);
      if (b == 0) continue;
      if (a * b < 0)
        out[a > 0].push_back(i == last + 1
                                 ? la::lerp(c[last % n], c[i % n], a / (a - b))
                                 : c[(i - 1) % n]);
      last = i;
    }
    Append(out[0], out[1]);
    return out[0];
  }
};

// What two profiles have in common, for each of them
using Symmetries = std::vector<std::array<Symmetry, 2>>;

// What to try, one after the other: all mirror lines of both profiles, a half
// turn, and nothing. Only the direction of a line counts. A cost alone can't
// keep them: one stem that goes to two legs is cheapest if it becomes one of
// them.
std::vector<Symmetries> CommonSymmetries(const Polygons (&profiles)[2]) {
  Polygons outline[2];
  double thickness[2];
  std::array<Symmetry, 2> none;
  for (const int s : {0, 1}) {
    const Measure m(profiles[s]);
    none[s].center = m.center;
    thickness[s] = TotalSignedArea(profiles[s]) / m.length;
    if (thickness[s] <= 0) return {{}};
    for (const SimplePolygon& c : profiles[s])
      outline[s].push_back(Samples(c, m.length / 80).pos);
    if (NumPoint(outline[s]) > 1000) return {{}};
  }
  // Whether a profile is as good as symmetric. Before, this turns the line to
  // where it fits best.
  const auto fits = [&](int s, Symmetry& x) {
    for (int round = 0;; ++round) {
      double sumSq = 0;
      size_t num = 0;
      vec2 turn(0.0);
      for (const SimplePolygon& c : outline[s]) {
        num += c.size();
        for (const vec2& v : c) {
          const Nearest image(outline[s], x(v));
          sumSq += image.distance * image.distance;
          const vec2 a = v - x.center;
          const vec2 b = image.pos - x.center;
          turn += vec2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
        }
      }
      const double off = std::sqrt(sumSq / num) / thickness[s];
      const double angle = math::atan2(turn.y, turn.x) / 2;
      vec2 axis(math::cos(angle), math::sin(angle));
      if (la::dot(axis, x.axis) < 0) axis = -axis;
      if (x.IsTurn() || round == 12 || (round > 1 && off > 0.5) ||
          la::length(axis - x.axis) < 1e-6)
        return off < 0.23;
      x.axis = axis;
    }
  };
  Symmetries lines;
  for (int i = 0; i < 16; ++i) {
    std::array<Symmetry, 2> x = none;
    x[0].axis = x[1].axis = {cosd(i * 180.0 / 16), sind(i * 180.0 / 16)};
    const auto angle = [](vec2 a, vec2 b) { return std::abs(la::cross(a, b)); };
    if (fits(0, x[0]) && fits(1, x[1]) && angle(x[0].axis, x[1].axis) < 0.1 &&
        std::none_of(lines.begin(), lines.end(), [&](const auto& y) {
          return angle(x[0].axis, y[0].axis) < 0.34;
        }))
      lines.push_back(x);
  }
  std::vector<Symmetries> out;
  if (!lines.empty()) out.push_back(lines);
  if (lines.size() < 2 && fits(0, none[0]) && fits(1, none[1]))
    out.push_back({none});
  out.push_back({});
  return out;
}

// A point of the first outline and its partner on the second one. The next pair
// can have one of the two points again.
struct Pair {
  vec2 p[2];
  bool isCorner[2] = {false, false};  // whether it's a point of the profile
  bool onCut[2] = {false, false};
  bool onAxis = false;  // whether it's on a mirror line of both profiles
  // whether the outline goes along a cut from here to the next pair
  bool isCut[2] = {false, false};
};

// A closed row of pairs, or an outline that starts or ends at a point on the
// way
struct Band {
  std::vector<Pair> pairs;
  double cost = kInf;
  double from = 0;
  double to = 1;
};

// Pairs two outlines like rubber: a step along both costs what they differ in
// direction and length, how far they are apart, and the area of the side.
// Between corners, both can move at different paces, so new corners grow out of
// a stretch and not out of a point. This is like in Srivastava et al., "Shape
// analysis of elastic curves in Euclidean spaces" (2011).
class Matcher {
 public:
  // on: points of both outlines that have to be pairs
  // avoid: places in both outlines that shouldn't be pairs
  Matcher(const SimplePolygon (&outline)[2], const SimplePolygon (&on)[2],
          double step, const Scale& scale, double place,
          const std::vector<vec4>& avoid, int64_t& work)
      : a_(outline[0], step, on[0]),
        b_(outline[1], step, on[1]),
        n_(a_.Size()),
        m_(b_.Size()),
        scale_(scale),
        work_(work) {
    distance_.resize(n_ * m_);
    for (int i = 0; i < n_; ++i)
      for (int j = 0; j < m_; ++j)
        distance_[i * m_ + j] =
            place * la::length2(a_.pos[i] - b_.pos[j] + scale.offset) / 4 /
            (scale.radius * scale.radius);
    // About exp(-d), but the same on all platforms.
    const auto weight = [&](vec2 p, vec2 q) {
      const double d = 50 * la::length2(p - q) / (scale.size * scale.size);
      const double w = std::max(0.0, 1 - d / 8);
      const double sq = w * w;
      return sq * sq * sq * sq;
    };
    for (const vec4& v : avoid) {
      std::vector<double> weights;
      for (const vec2& q : b_.pos) weights.push_back(weight(q, {v.z, v.w}));
      for (int i = 0; i < n_; ++i)
        if (const double w = weight(a_.pos[i], {v.x, v.y}); w > 0)
          for (int j = 0; j < m_; ++j)
            distance_[i * m_ + j] += 0.75 * w * weights[j];
    }
    work_ -= 100 + distance_.size() / 8 + (n_ + m_) * avoid.size() / 10;
  }

  // Goes through all points that have to be pairs, or tries many first pairs.
  // turn: opposite points go to opposite points
  void Search(const SimplePolygon (&on)[2],
              const std::array<Symmetry, 2>* turn) {
    std::vector<ivec2> gates, unsorted;
    for (size_t k = 0; k < on[0].size(); ++k)
      unsorted.push_back({a_.Closest(on[0][k]), b_.Closest(on[1][k])});
    for (const int k : Order(unsorted.size(), [&](int i, int j) {
           return unsorted[i][0] < unsorted[j][0];
         }))
      gates.push_back(unsorted[k]);
    if (!gates.empty()) best_ = Through(gates, !turn);
    for (int j = 0; gates.empty() && j < m_; j += 4) {
      std::vector<ivec2> start = {{0, j}};
      if (turn)
        start.push_back({a_.Closest((*turn)[0](a_.pos[0])),
                         b_.Closest((*turn)[1](b_.pos[j]))});
      const Path path = Through(start, false);
      if (path.cost < best_.cost) best_ = path;
    }
  }

  double Cost() const { return best_.cost / scale_.length; }

  // All points of both outlines and their partners
  std::vector<Pair> Pairs() const {
    const Samples* side[2] = {&a_, &b_};
    // The steps, and the points of the outlines between them
    struct Stop {
      double at;
      int side, point;
    };
    std::vector<Stop> stops;
    const auto at = [&](size_t k, int s) { return best_.steps[k][s]; };
    for (size_t k = 0; k + 1 < best_.steps.size(); ++k) {
      stops.push_back({static_cast<double>(k), 0, -1});
      for (const int s : {0, 1}) {
        const Outline& outline = side[s]->outline;
        for (int i = outline.Next(at(k, s)); outline.At(i) < at(k + 1, s); ++i)
          stops.push_back(
              {k + (outline.At(i) - at(k, s)) / (at(k + 1, s) - at(k, s)), s,
               i});
      }
    }
    std::vector<Pair> out;
    double last = -1;
    for (const int i : Order(stops.size(), [&](int i, int j) {
           return stops[i].at < stops[j].at;
         })) {
      const Stop& stop = stops[i];
      if (stop.at > last + 1e-9) {
        last = stop.at;
        const int k = std::min<int>(last, best_.steps.size() - 2);
        out.push_back({});
        for (const int s : {0, 1})
          out.back().p[s] =
              side[s]->outline(la::lerp(at(k, s), at(k + 1, s), last - k));
      }
      if (stop.point < 0) continue;
      out.back().p[stop.side] = side[stop.side]->outline.Point(stop.point);
      out.back().isCorner[stop.side] = side[stop.side]->Size() > 1;
    }
    return out;
  }

 private:
  static constexpr ivec2 kMoves[] = {{1, 1}, {1, 0}, {0, 1}, {1, 2}, {2, 1},
                                     {1, 3}, {3, 1}, {2, 3}, {3, 2}};

  // A path around both outlines, by the length along them
  struct Path {
    std::vector<vec2> steps;
    double cost = kInf;
  };

  Samples a_, b_;
  int n_, m_;
  Scale scale_;
  int64_t& work_;
  std::vector<double> distance_;
  Path best_;
  std::vector<double> sum_;
  std::vector<int8_t> from_;

  // The cost of move k from samples i and j
  double Cost(int i, int j, int k) const {
    const ivec2 d = kMoves[k];
    const vec3 u = a_.chord[i][d[0]];
    const vec3 v = b_.chord[j][d[1]];
    const double length = u.z + v.z;
    if (!(length > 0 && length < kInf)) return length;
    const int i1 = (i + d[0]) % n_;
    const int j1 = (j + d[1]) % m_;
    // The area of two triangles with the mean direction up, for planes at this
    // distance, and without what every pairing has
    const double height = 0.1 * scale_.radius;
    const vec2 up =
        (b_.pos[j] + b_.pos[j1] - a_.pos[i] - a_.pos[i1]) / 2.0 - scale_.offset;
    const double area =
        la::length(vec2(u.z * height, u.x * up.y - u.y * up.x)) +
        la::length(vec2(v.z * height, v.x * up.y - v.y * up.x));
    return la::length2(u.xy() - v.xy()) / length +
           (distance_[i * m_ + j] + distance_[i1 * m_ + j1]) * length +
           (area - length * height) / 2 / scale_.radius;
  }

  // The best path from one pair to another
  Path Solve(ivec2 from, ivec2 to) {
    Path path;
    if (work_ < 0) return path;
    const int width = to[1] - from[1] + 1;
    const auto at = [&](ivec2 p) {
      return (p[0] - from[0]) * width + p[1] - from[1];
    };
    sum_.assign(at(to) + 1, kInf);
    from_.resize(sum_.size());
    sum_[0] = 0;
    for (int i = from[0]; i <= to[0]; ++i) {
      work_ -= width;
      for (int j = from[1]; j <= to[1]; ++j) {
        const ivec2 p(i, j);
        double& best = sum_[at(p)];
        for (size_t k = 0; k < std::size(kMoves); ++k) {
          const ivec2 q = p - kMoves[k];
          if (q[0] < from[0] || q[1] < from[1] || sum_[at(q)] >= best) continue;
          const double sum = sum_[at(q)] + Cost(q[0] % n_, q[1] % m_, k);
          if (sum >= best) continue;
          best = sum;
          from_[at(p)] = k;
        }
      }
    }
    path.cost = sum_.back();
    if (path.cost == kInf) return path;
    for (ivec2 p = to; p != from; p -= kMoves[from_[at(p)]])
      path.steps.push_back({a_.At(p[0]), b_.At(p[1])});
    path.steps.push_back({a_.At(from[0]), b_.At(from[1])});
    std::reverse(path.steps.begin(), path.steps.end());
    return path;
  }

  // The best path from the first one of these pairs to the second one. The
  // other parts of the outlines repeat it, so the sides stay symmetric.
  // isMirrored: every other part goes backwards. Infinite cost if the pairs
  // aren't in the same order in both outlines.
  Path Through(std::vector<ivec2> gates, bool isMirrored) {
    const int num = gates.size();
    for (ivec2& p : gates)
      if (p[1] < gates[0][1]) p[1] += m_;
    gates.push_back(gates[0] + ivec2(n_, m_));
    for (int k = 0; k < num; ++k)
      if (la::any(la::lequal(gates[k + 1], gates[k]))) return {};
    Path path = Solve(gates[0], gates[1]);
    path.cost *= num;
    if (path.cost >= best_.cost) return {};
    const std::vector<vec2> first = path.steps;
    const vec2 start = first[0];
    const vec2 length = first.back() - start;
    for (int k = 1; k < num; ++k) {
      const vec2 from = path.steps.back();
      const vec2 to(a_.At(gates[k + 1][0]), b_.At(gates[k + 1][1]));
      for (size_t i = 1; i < first.size(); ++i)
        path.steps.push_back(
            isMirrored && k % 2 == 1
                ? la::lerp(to, from,
                           (first[first.size() - 1 - i] - start) / length)
                : la::lerp(from, to, (first[i] - start) / length));
    }
    return path;
  }
};

// Leaves out what makes little difference. Corners of one outline go to those
// of the other one if their partners are this close, so there are no narrow
// strips. Points that aren't corners stay only where the sides would change by
// more than the tolerance.
void Tidy(std::vector<Pair>& pairs, double close, double tolerance) {
  const auto isCorner = [](const Pair& x) {
    return x.isCorner[0] || x.isCorner[1] || x.onAxis;
  };
  const auto half = [](const Pair& x) { return (x.p[0] + x.p[1]) / 2.0; };
  std::vector<Pair> p;
  std::swap(p, pairs);
  // Nothing is between two points.
  if (std::none_of(p.begin(), p.end(), isCorner)) return;
  std::rotate(p.begin(), std::find_if(p.begin(), p.end(), isCorner), p.end());
  for (size_t i = 0; i < p.size(); ++i)
    if (isCorner(p[i]) || Distance(half(p[i]), half(pairs.back()),
                                   half(p[(i + 1) % p.size()])) > tolerance)
      pairs.push_back(p[i]);
  p = pairs;
  const size_t n = p.size();
  for (size_t i = 0; i < n && n > 3; ++i) {
    const int s = p[i].isCorner[0];
    if (p[i].isCorner[s] || !p[i].isCorner[1 - s]) continue;
    double least = close;
    for (const size_t j : {i + n - 1, i + 1}) {
      const Pair& y = p[j % n];
      const double d = std::max(la::length(p[i].p[0] - y.p[0]),
                                la::length(p[i].p[1] - y.p[1]));
      if (!y.isCorner[s] || d >= least) continue;
      least = d;
      pairs[i].p[s] = y.p[s];
    }
  }
}

// Makes sides flat: triangles from an edge of one outline to a point of the
// other one, which bend as little as possible from one to the next. So a circle
// that becomes a square gets a flat triangle on each edge, and a part of a cone
// around each corner. Pairs with a sharp corner or on a mirror line stay.
class Flattener {
 public:
  // up: from one plane to the other. twisted: places in both outlines where the
  // sides stay as they are
  Flattener(vec3 up, double tiny, const std::vector<vec4>& twisted)
      : up_(up), tiny_(tiny), twisted_(twisted) {}

  std::vector<Pair> operator()(std::vector<Pair> p) {
    const int n = p.size();
    if (n == 0) return p;
    const auto at = [&](int i) -> Pair& { return p[(i % n + n) % n]; };
    const auto isSame = [&](int i, int j, int s) {
      return la::length(at(i).p[s] - at(j).p[s]) < tiny_;
    };
    // A corner can have several partners, next to each other.
    int num[2] = {0, 0};
    for (const int s : {0, 1}) {
      for (const int step : {1, -1})
        for (int i = 0; std::abs(i) < 2 * n; i += step)
          at(i + step).isCorner[s] |=
              at(i).isCorner[s] && isSame(i, i + step, s);
      for (int i = 0; i < n; ++i)
        num[s] += at(i).isCorner[s] && !isSame(i, i - 1, s);
    }
    std::vector<bool> isFixed(n, false);
    for (const int s : {0, 1}) {
      for (int i = 0; i < n; ++i) {
        if (at(i).onAxis) isFixed[i] = true;
        if (!at(i).isCorner[s]) continue;
        // up to the next corners on both sides
        int end[2] = {i, i};
        bool isPaired = false;
        for (const int k : {0, 1}) {
          do {
            isPaired |= at(end[k]).isCorner[1 - s] && isSame(i, end[k], s);
            end[k] += 2 * k - 1;
          } while (std::abs(end[k] - i) < n &&
                   (!at(end[k]).isCorner[s] || isSame(i, end[k], s)));
        }
        // Those that are paired with another corner need no other partners. The
        // ends of a ridge can get any.
        if (Turn(at(end[0]).p[s], at(i).p[s], at(end[1]).p[s]) > radians(25) &&
            (at(i).isCorner[1 - s] || (!isPaired && num[1 - s] > 2)))
          isFixed[i] = true;
      }
    }
    if (std::find(isFixed.begin(), isFixed.end(), true) == isFixed.end()) {
      int i = 0;
      while (i < n - 1 && !(p[i].isCorner[0] && p[i].isCorner[1])) ++i;
      isFixed[i] = true;
    }
    const int first =
        std::find(isFixed.begin(), isFixed.end(), true) - isFixed.begin();
    std::rotate(p.begin(), p.begin() + first, p.end());
    std::rotate(isFixed.begin(), isFixed.begin() + first, isFixed.end());
    p.push_back(p[0]);
    std::vector<Pair> out;
    for (int start = 0, stop; start < n; start = stop) {
      stop = start + 1;
      while (stop < n && !isFixed[stop]) ++stop;
      if (!Flatten(p, start, stop, out))
        out.insert(out.end(), p.begin() + start, p.begin() + stop);
    }
    return out;
  }

 private:
  static constexpr int kMore = 8;
  vec3 up_;
  double tiny_;
  const std::vector<vec4>& twisted_;
  SimplePolygon side_[2];  // the points between two pairs

  bool IsOn(int s, vec2 v) const {
    for (size_t i = 0; i < side_[s].size(); ++i)
      if (Distance(v, side_[s][i], side_[s][i > 0 ? i - 1 : 0]) < tiny_)
        return true;
    return false;
  }

  vec3 Line(int i, int j) const {
    return vec3(side_[1][j] - side_[0][i], 0) + up_;
  }

  // The normal of the triangle that ends at this line after a step along s
  vec3 Normal(int i, int j, int s) const {
    const int k = s == 0 ? i : j;
    return la::cross(vec3(side_[s][k] - side_[s][k - 1], 0), Line(i, j));
  }

  // Appends the flat pairs between two others, without the last one. Returns
  // false if they have to stay as they are.
  bool Flatten(const std::vector<Pair>& p, int start, int stop,
               std::vector<Pair>& out) {
    // For each point of the first outline, the partners that it can get, from
    // low to high, and where they are in the arrays: its own ones, those of the
    // points next to it, and some more
    std::vector<int> low, high;
    std::vector<int64_t> from;
    for (SimplePolygon& c : side_) c.clear();
    for (int i = start; i <= stop; ++i) {
      for (const int s : {0, 1}) {
        const vec2 v = p[i].p[s];
        if ((i > start && i < stop && !p[i].isCorner[s]) ||
            (!side_[s].empty() && la::length(side_[s].back() - v) < tiny_))
          continue;
        side_[s].push_back(v);
        if (s == 0) low.push_back(side_[1].size());
      }
      high.resize(low.size(), 0);
      high.back() = side_[1].size() - 1;
    }
    if (std::any_of(twisted_.begin(), twisted_.end(), [this](const vec4& v) {
          return IsOn(0, v.xy()) && IsOn(1, {v.z, v.w});
        }))
      return false;
    const int n = side_[0].size();
    const int m = side_[1].size();
    for (int i = n - 1; i >= 0; --i)
      low[i] = std::max(low[std::max(i - 1, 0)] - kMore, 0);
    int64_t size = 0;
    for (int i = 0; i < n; ++i) {
      high[i] = std::min(high[std::min(i + 1, n - 1)] + kMore, m - 1);
      from.push_back(size - low[i]);
      size += high[i] - low[i] + 1;
    }
    // The least cost of getting to each line, by the step before it
    const auto id = [&](int i, int j, int s) { return 2 * (from[i] + j) + s; };
    std::vector<double> least(2 * size, kInf);
    std::vector<int8_t> last(least.size());
    least[id(0, 0, 0)] = 0;
    for (int i = 0; i < n; ++i) {
      for (int j = low[i]; j <= high[i]; ++j) {
        const vec3 line = Line(i, j);
        const double length = la::length(line);
        for (const int s : {0, 1}) {
          if (least[id(i, j, s)] == kInf) continue;
          for (const int next : {0, 1}) {
            const int i1 = i + 1 - next;
            const int j1 = j + next;
            if (i1 == n || j1 < low[i1] || j1 > high[i1]) continue;
            // If two ways bend the same, the shorter one, or else the one that
            // is convex, so mirrored sides stay mirrored
            double cost = least[id(i, j, s)] + 1e-6 * length;
            if (i + j > 0) {
              const vec3 a = Normal(i, j, s);
              const vec3 b = Normal(i1, j1, next);
              const vec3 c = la::cross(a, b);
              const double angle = math::atan2(la::length(c), la::dot(a, b));
              cost +=
                  angle * angle * length * (la::dot(c, line) > 0 ? 1 : 1.01);
            }
            if (cost >= least[id(i1, j1, next)]) continue;
            least[id(i1, j1, next)] = cost;
            last[id(i1, j1, next)] = s;
          }
        }
      }
    }
    int i = n - 1;
    int j = m - 1;
    int s = least[id(i, j, 1)] < least[id(i, j, 0)];
    if (least[id(i, j, s)] == kInf) return false;
    const size_t num = out.size();
    while (i + j > 0) {
      const int before = last[id(i, j, s)];
      --(s == 0 ? i : j);
      s = before;
      Pair x;
      x.p[0] = side_[0][i];
      x.p[1] = side_[1][j];
      out.push_back(x);
    }
    std::reverse(out.begin() + num, out.end());
    return true;
  }
};

// Cuts start to open only this part of the way behind their profile. So its
// face stays whole, and the two sides of a cut share their edges there instead
// of touching each other.
constexpr double kHold = 0.1;

// From where to where the line from a pair's first point to its second one goes
vec2 Range(const Band& band, const Pair& x) {
  return {x.onCut[0] ? kHold : band.from, x.onCut[1] ? 1 - kHold : band.to};
}

// A line through a profile that has no width there. The outline goes along it
// there and back.
using Cut = std::array<vec2, 2>;

// Marks what is on the cuts of profile s.
void MarkCuts(Band& band, int s, const std::vector<Cut>& cuts, double tiny) {
  if (s == 0 ? band.from > 0 : band.to < 1) return;
  for (size_t i = 0; i < band.pairs.size(); ++i) {
    Pair& x = band.pairs[i];
    const vec2 next = band.pairs[(i + 1) % band.pairs.size()].p[s];
    for (const Cut& cut : cuts) {
      const auto isOn = [&](vec2 v) {
        return Distance(v, cut[0], cut[1]) < tiny;
      };
      if (!isOn(x.p[s])) continue;
      x.onCut[s] = true;
      x.isCut[s] |= isOn(next) && la::length(x.p[s] - next) > tiny;
    }
  }
}

// Where a pair is at this part of the way
vec2 PlaceAt(const Band& band, const Pair& x, double at) {
  const vec2 range = Range(band, x);
  return la::lerp(x.p[0], x.p[1],
                  la::clamp((at - range[0]) / (range[1] - range[0]), 0.0, 1.0));
}

// Finds where the sides cross, as places in both outlines, while all cuts are
// open. All points move straight and evenly then, so the outline is simple at
// each height if no point meets an edge on the way.
// Returns false if there's no work left.
bool FindCrossings(const std::vector<Band>& sides, int64_t& work,
                   std::vector<vec4>& out) {
  // A point and the edge from it to the next one
  struct Edge {
    vec2 at, move;  // where the point is at height 0, and how far it goes
    double from, to;
    size_t next;
    const Pair* pair;
    Rect box;
  };
  double start = 0;
  double stop = 1;
  for (const Band& band : sides) {
    for (const Pair& x : band.pairs) {
      if (x.onCut[0]) start = kHold;
      if (x.onCut[1]) stop = 1 - kHold;
    }
  }
  std::vector<Edge> e;
  for (const Band& band : sides) {
    const size_t first = e.size();
    const double from = std::max(band.from, start);
    const double to = std::min(band.to, stop);
    for (const Pair& x : band.pairs) {
      const vec2 at = PlaceAt(band, x, from);
      const vec2 move = (PlaceAt(band, x, to) - at) / (to - from);
      e.push_back({at - from * move, move, from, to, e.size() + 1, &x, Rect()});
    }
    if (e.size() > first) e.back().next = first;
  }
  Rect all;
  for (Edge& x : e) {
    for (const Edge& y : {x, e[x.next]})
      for (const double t : {x.from, x.to}) x.box.Union(y.at + t * y.move);
    all = all.Union(x.box);
  }
  const double size = all.Scale();
  const double tiny = 1e-9 * size;
  // Where the point of z meets the edge of x
  const auto meet = [&](const Edge& x, const Edge& z) {
    const Edge& y = e[x.next];
    const vec2 side0 = y.at - x.at, side1 = y.move - x.move;
    const vec2 to0 = z.at - x.at, to1 = z.move - x.move;
    // They are in a line when a * t * t + b * t + c == 0.
    const double a = la::cross(side1, to1);
    const double b = la::cross(side0, to1) + la::cross(side1, to0);
    const double c = la::cross(side0, to0);
    if (std::abs(a) + std::abs(b) < 1e-5 * tiny * size) return;
    const double root =
        -(b + std::copysign(std::sqrt(b * b - 4 * a * c), b)) / 2;
    for (const double t : {root / a, c / root}) {
      if (!(t > std::max(x.from, z.from) + 1e-6 &&
            t < std::min(x.to, z.to) - 1e-6))
        continue;
      const vec2 side = side0 + t * side1;
      const double length = la::length(side);
      const double at = la::dot(to0 + t * to1, side) / length;
      if (!(at > tiny && at < length - tiny)) continue;
      const vec2 p = la::lerp(x.pair->p[0], y.pair->p[0], at / length);
      const vec2 q = la::lerp(x.pair->p[1], y.pair->p[1], at / length);
      out.push_back({p.x, p.y, q.x, q.y});
      out.push_back(
          {z.pair->p[0].x, z.pair->p[0].y, z.pair->p[1].x, z.pair->p[1].y});
    }
  };
  std::vector<int> active;
  for (const int k : Order(e.size(), [&](int i, int j) {
         return e[i].box.min.x < e[j].box.min.x;
       })) {
    if ((work -= active.size() + 1) < 0) return false;
    size_t num = 0;
    for (const int i : active) {
      if (e[i].box.max.x < e[k].box.min.x) continue;
      active[num++] = i;
      if (!e[i].box.DoesOverlap(e[k].box)) continue;
      meet(e[i], e[k]);
      meet(e[k], e[i]);
    }
    active.resize(num);
    active.push_back(k);
  }
  return true;
}

// Whether both sides of a cut stay together all the way
bool HasShutCut(const std::vector<Band>& sides) {
  std::vector<std::array<vec2, 2>> open;
  double size = 0;
  for (const Band& band : sides) {
    for (size_t i = 0; i < band.pairs.size(); ++i) {
      const Pair& x = band.pairs[i];
      const Pair& y = band.pairs[(i + 1) % band.pairs.size()];
      if (!x.isCut[0] && !x.isCut[1]) continue;
      open.push_back({(x.p[0] + x.p[1]) / 2.0, (y.p[0] + y.p[1]) / 2.0});
      size = std::max(size, la::length(open.back()[1] - open.back()[0]));
    }
  }
  for (const auto& a : open)
    for (const auto& b : open)
      if (la::length(a[0] - a[1]) > 1e-9 * size &&
          la::length(a[0] - b[1]) + la::length(a[1] - b[0]) < 1e-9 * size)
        return true;
  return false;
}
// The part of an outline from one point on it to another one, or all of it
SimplePolygon Part(const SimplePolygon& c, vec2 from, vec2 to) {
  const Outline outline(c);
  const double tiny = 1e-9 * outline.Length();
  const double start = Nearest({c}, from).at + tiny;
  double end = Nearest({c}, to).at - tiny;
  if (end < start) end += outline.Length();
  SimplePolygon out = {from};
  for (int i = outline.Next(start); outline.At(i) < end; ++i)
    out.push_back(outline.Point(i));
  out.push_back(to);
  return out;
}

// Whether a contour is inside of an outline. They can touch, so only a point
// that isn't on the outline tells.
bool IsInside(const SimplePolygon& c, const Polygons& outline, double tiny) {
  for (size_t i = 0; i < c.size(); ++i)
    for (const vec2& v : {c[i], (c[i] + c[(i + 1) % c.size()]) / 2.0})
      if (Nearest(outline, v).distance > tiny) return Winding(v, outline) != 0;
  return true;
}

// A profile with cuts. One through a part joins a hole with what it leads to,
// or divides the part. One outside of them is a bridge between two parts.
struct CutProfile {
  Polygons polys;
  // The contour that each one was before, or -1, or For() the one of the other
  // profile that it becomes
  std::vector<int> from;
  std::vector<Cut> cuts;

  // It's its own inverse.
  static int For(int contour) { return -3 - contour; }

  // Cuts from v to w. Returns false if that meets an outline or lies on one.
  // whole: the profile without cuts.
  bool Add(const Polygons& whole, vec2 v, vec2 w, double size) {
    const double least = 0.02 * size;
    if (la::length(v - w) < least) return false;
    // Two cuts that end at the same point would share their edges.
    for (const auto& cut : cuts)
      for (const vec2& p : cut)
        if (std::min(la::length(p - v), la::length(p - w)) < least / 2)
          return false;
    const vec2 v1 = la::lerp(v, w, 1e-6);
    const vec2 w1 = la::lerp(w, v, 1e-6);
    const vec2 middle = (v + w) / 2.0;
    const bool isBridge = Winding(middle, whole) <= 0;
    for (const SimplePolygon& c : polys) {
      for (size_t i = 0; i < c.size(); ++i) {
        const vec2 a = c[i];
        const vec2 b = c[(i + 1) % c.size()];
        if (Distance(a, v1, w1) < 1e-9 * size ||
            Distance(middle, a, b) < 1e-9 * size ||
            (Side(v1, w1, a) * Side(v1, w1, b) < 0 &&
             Side(a, b, v1) * Side(a, b, w1) < 0))
          return false;
      }
    }
    const int i = Nearest(polys, v).contour;
    const int j = Nearest(polys, w).contour;
    const bool isHole = IsHole(polys[i]) || IsHole(polys[j]);
    if (isBridge == (i == j || isHole) || (i == j && isHole)) return false;
    SimplePolygon one = Part(polys[i], v, i == j ? w : v);
    const SimplePolygon two = Part(polys[j], w, i == j ? v : w);
    if (i == j) {
      if (std::min(SignedArea(one), SignedArea(two)) < 1e-3 * size * size)
        return false;
      polys.push_back(two);
      from.push_back(-1);
    } else {
      Append(one, two);
    }
    polys[i] = one;
    from[i] = -1;
    if (i != j) {
      polys.erase(polys.begin() + j);
      from.erase(from.begin() + j);
    }
    cuts.push_back({v, w});
    return true;
  }

  // Divides parts or holes that become several of them in the other profile,
  // along the lines in the middle between those. These lines make a convex cell
  // for each of them, and can meet in a point. What becomes a target is in the
  // same cell, so the sides of two of them can't cross. If the profiles change
  // a little, so do the lines.
  // offset: from this profile to the other one
  // Returns false if there aren't as many as in the other profile then.
  bool Divide(bool isHole, const Polygons& other, vec2 offset, double size) {
    // The contour of each target: the smallest one around it, or the closest
    std::vector<int> owner(other.size(), -1);
    const auto moved = [&](size_t t) {
      SimplePolygon c = other[t];
      for (vec2& v : c) v -= offset;
      return c;
    };
    for (size_t t = 0; t < other.size(); ++t) {
      if (IsHole(other[t]) != isHole) continue;
      const vec2 center = Measure({moved(t)}).center;
      double least = kInf;
      for (size_t i = 0; i < polys.size(); ++i) {
        if (IsHole(polys[i]) != isHole || polys[i].size() < 3) continue;
        const double d = Winding(center, {polys[i]}) != 0
                             ? -1 / std::abs(SignedArea(polys[i]))
                             : Nearest({polys[i]}, center).distance;
        if (d >= least) continue;
        least = d;
        owner[t] = i;
      }
    }
    const Polygons whole = polys;
    for (int i = 0; i < static_cast<int>(whole.size()); ++i) {
      if (IsHole(whole[i]) != isHole) continue;
      Polygons targets;
      std::vector<int> index;
      for (size_t t = 0; t < other.size(); ++t) {
        if (owner[t] != i) continue;
        targets.push_back(moved(t));
        index.push_back(t);
      }
      if (targets.empty()) return false;
      if (targets.size() == 1) continue;
      // What is inside of this contour goes with it.
      const Polygons outline = {whole[i]};
      size_t num = 0;
      for (size_t k = 0; k < polys.size(); ++k) {
        if (polys[k] == whole[i] || IsInside(polys[k], outline, 1e-9 * size))
          continue;
        polys[num] = polys[k];
        from[num++] = from[k];
      }
      polys.resize(num);
      from.resize(num);
      if (Divide(isHole, whole, whole[i], targets, index, size)) continue;
      // Some are too far away, so move all of them there.
      const Measure to({whole[i]}), group(targets);
      for (SimplePolygon& c : targets)
        for (vec2& v : c)
          v = to.center + (v - group.center) * to.radius / group.radius;
      if (!Divide(isHole, whole, whole[i], targets, index, size)) return false;
    }
    return true;
  }

 private:
  // How far a point is to the right of a line: its normal, and where it is
  static double Over(const vec3& line, vec2 v) {
    return la::dot(line.xy(), v) - line.z;
  }

  // Adds the parts of one contour of the profile, one for each target.
  bool Divide(bool isHole, const Polygons& whole, SimplePolygon contour,
              const Polygons& target, const std::vector<int>& index,
              double size) {
    if (isHole) std::reverse(contour.begin(), contour.end());
    const Polygons inside =
        CrossSection(contour)
            .Boolean(whole, isHole ? OpType::Subtract : OpType::Intersect)
            .ToPolygons();
    Rect box;
    for (const vec2& v : contour) box.Union(v);
    const int n = target.size();
    const std::vector<vec3> lines = Between(target, size);
    const double tiny = 1e-9 * size;
    SimplePolygon ends;
    CutProfile added;
    for (int t = 0; t < n; ++t) {
      const vec3* first = &lines[t * n];
      SimplePolygon cell = {box.min - size,
                            {box.max.x + size, box.min.y - size},
                            box.max + size,
                            {box.min.x - size, box.max.y + size}};
      for (int j = 0; j < n; ++j) {
        if (j == t) continue;
        SimplePolygon part;
        for (size_t i = 0; i < cell.size(); ++i) {
          const vec2 a = cell[i], b = cell[(i + 1) % cell.size()];
          const double u = Over(first[j], a), v = Over(first[j], b);
          if (u <= 0) part.push_back(a);
          if (u * v < 0) part.push_back(la::lerp(a, b, u / (u - v)));
        }
        cell = part;
      }
      const Polygons piece =
          (CrossSection(inside) ^ CrossSection(cell)).ToPolygons();
      if (Count(piece)[0] != 1 || TotalSignedArea(piece) < 1e-3 * size * size)
        return false;
      // The line that both points are on, or -1
      const auto on = [&](vec2 a, vec2 b) {
        for (int j = 0; j < n; ++j)
          if (j != t && std::abs(Over(first[j], a)) < tiny &&
              std::abs(Over(first[j], b)) < tiny)
            return j;
        return -1;
      };
      for (const SimplePolygon& outline : piece) {
        // The same ends of the lines for all parts
        SimplePolygon c;
        for (vec2 v : outline) {
          if (on(v, v) >= 0) {
            size_t k = 0;
            while (k < ends.size() && la::length(ends[k] - v) > tiny) ++k;
            if (k == ends.size()) ends.push_back(v);
            v = ends[k];
          }
          if (c.empty() || c.back() != v) c.push_back(v);
        }
        if (c.front() == c.back()) c.pop_back();
        for (size_t i = 0; i < c.size(); ++i) {
          const vec2 a = c[i], b = c[(i + 1) % c.size()];
          const int j = on(a, b);
          if (j >= 0 &&
              Winding((a + b) / 2.0 + 1e-6 * size * first[j].xy(), inside) > 0)
            added.cuts.push_back({a, b});
        }
        added.from.push_back(IsHole(c) ? -1 : For(index[t]));
        if (isHole) std::reverse(c.begin(), c.end());
        added.polys.push_back(c);
      }
    }
    for (size_t i = 0; i < added.polys.size(); ++i) {
      polys.push_back(added.polys[i]);
      from.push_back(added.from[i]);
    }
    for (const Cut& cut : added.cuts) cuts.push_back(cut);
    return true;
  }

  // The line between each target and each other one. Each is where the
  // squared distances from two centers differ by a certain amount, which makes
  // all of them fit together. The amounts are such that the lines are in the
  // middle of the gaps, or as close to that as possible, and narrow gaps count
  // most.
  static std::vector<vec3> Between(const Polygons& target, double size) {
    const int n = target.size();
    std::vector<vec2> center;
    for (const SimplePolygon& c : target) center.push_back(Measure({c}).center);
    const auto along = [&](int i, int j) {
      return la::normalize(center[j] - center[i]);
    };
    const auto end = [&](int i, vec2 dir) {
      double most = -kInf;
      for (const vec2& v : target[i]) most = std::max(most, la::dot(v, dir));
      return most;
    };
    std::vector<double> gain(n * n, 0), off(n * n, 0), weight(n, 0);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        if (i == j) continue;
        const vec2 u = along(i, j);
        const double from = end(i, u), to = -end(j, -u);
        const double gap = std::max(to - from, 0.01 * size);
        gain[i * n + j] = 1 / (gap * gap);
        off[i * n + j] = la::dot(center[j] - center[i],
                                 u * (from + to) - center[i] - center[j]);
      }
    }
    for (int round = 0; round < 50; ++round) {
      for (int i = 0; i < n; ++i) {
        double sum = 0, all = 0;
        for (int j = 0; j < n; ++j) {
          sum += gain[i * n + j] * (weight[j] + off[i * n + j]);
          all += gain[i * n + j];
        }
        weight[i] = sum / all;
      }
    }
    std::vector<vec3> lines(n * n);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        if (i != j)
          lines[i * n + j] = {along(i, j),
                              (la::length2(center[j]) - la::length2(center[i]) +
                               weight[i] - weight[j]) /
                                  2 / la::length(center[j] - center[i])};
    return lines;
  }
};

// Finds sides between two profiles that don't cross, or as little as possible.
// Contours that are too many
// get connected with the others by cuts: a hole with the outline around it or
// with another hole, and a part with another part. Or a hole ends at a point on
// the way. So the solid has as many holes and parts as the simpler one of the
// profiles. The cuts with the cheapest pairing are searched roughly.
class Solver {
 public:
  std::vector<Band> sides;

  explicit Solver(const Polygons (&profiles)[2])
      : in_{profiles[0], profiles[1]}, scale_(profiles) {}

  // Returns false if the sides cross.
  bool Solve() {
    int64_t left = 8000000;
    const std::vector<Symmetries> common = CommonSymmetries(in_);
    for (const bool isDivided : {true, false}) {
      if (!Start(isDivided)) continue;
      for (const Symmetries& symmetries : common) {
        symmetries_ = symmetries;
        for (const int s : {0, 1}) {
          center_[s].clear();
          for (const SimplePolygon& c : in_[s])
            center_[s].push_back(IsHole(c) ? Center(c, s) : vec2(kInf));
        }
        // half of the work that is left, or all of it for the last ones
        const int64_t part =
            !isDivided && &symmetries == &common.back() ? left : left / 2;
        work_ = part;
        for (const double place : {1.0, 4.0, 16.0, 64.0, 0.25}) {
          place_ = place;
          known_.assign((in_[0].size() + 1) * (in_[1].size() + 1), -1);
          if (Search()) return true;
        }
        left -= part - std::max<int64_t>(work_, 0);
      }
    }
    return false;
  }

 private:
  struct State {
    CutProfile cut[2];
    std::vector<ivec2> partners;  // contours of both, or -1 for a point
    double cost = kInf;
  };
  static constexpr double kNever = 1e3;  // a contour without a partner

  Polygons in_[2];
  Scale scale_;
  size_t numCrossing_ = std::numeric_limits<size_t>::max();  // of the sides
  int64_t work_ = 0;
  Symmetries symmetries_;
  State start_;
  double place_;                 // how much the distance counts
  std::vector<vec2> center_[2];  // where each hole can end in the other profile
  std::vector<double> known_;    // the cost of each pair, or -1

  // A place in the other profile that's well inside of it, and close to the
  // center of this hole. Not finite if there is none.
  vec2 Center(const SimplePolygon& hole, int s) const {
    const Polygons& other = in_[1 - s];
    const Measure measure({hole});
    const vec2 center =
        measure.center + (s == 0 ? scale_.offset : -scale_.offset);
    const double radius = measure.length / kTwoPi;
    Rect box;
    for (const SimplePolygon& c : other)
      for (const vec2& v : c) box.Union(v);
    vec2 best(kInf);
    double least = kInf;
    // fewer places for a large number of points
    const double num = NumPoint(other) * in_[s].size();
    const int n = std::min(24.0, std::sqrt(5e6 / num));
    for (int i = -1; i < n * n; ++i) {
      vec2 v = i < 0 ? center
                     : box.min + box.Size() * vec2(i % n + 0.5, i / n + 0.5) /
                                     static_cast<double>(n);
      // If the hole is symmetric, so is this place.
      for (const auto& x : symmetries_)
        if (IsImage(x[s], measure.center)) v = (v + x[1 - s](v)) / 2.0;
      if (Winding(v, other) <= 0) continue;
      const double room = Nearest(other, v).distance;
      const double off = la::length(v - center) - std::min(room, radius);
      if (room < 0.05 * radius || off > least - 1e-9) continue;
      least = off;
      best = v;
      if (i < 0 && room >= radius) break;
    }
    return best;
  }

  // The profiles before the search. isDivided: with parts and holes divided
  // that become several ones. Returns false if there are none.
  bool Start(bool isDivided) {
    for (const int s : {0, 1}) {
      start_.cut[s] = {in_[s], std::vector<int>(in_[s].size()), {}};
      std::iota(start_.cut[s].from.begin(), start_.cut[s].from.end(), 0);
    }
    bool isAny = false;
    const ivec2 num[2] = {Count(in_[0]), Count(in_[1])};
    for (const int s : {0, 1}) {
      for (const bool isHole : {false, true}) {
        if (!isDivided || num[s][isHole] == 0 ||
            num[s][isHole] >= num[1 - s][isHole])
          continue;
        CutProfile cut = start_.cut[s];
        if (!cut.Divide(isHole, in_[1 - s],
                        s == 0 ? scale_.offset : -scale_.offset, scale_.size))
          continue;
        start_.cut[s] = cut;
        isAny = true;
      }
    }
    return isAny || !isDivided;
  }

  // Whether a contour with this center is its own image
  bool IsImage(const Symmetry& s, vec2 center) const {
    return la::length(s(center) - center) < 0.1 * scale_.size;
  }

  // Adds cuts as long as the profiles have different numbers of holes and
  // parts, always the one with the cheapest pairing. Then pairs up all points
  // with the cheapest number of cuts that works.
  bool Search() {
    std::vector<State> plans;
    State next = start_;
    Evaluate(next);
    // The other half is for pairing up all points.
    const int64_t least = work_ / 2;
    while (next.cost < kInf) {
      if (next.cost < kNever) plans.push_back(next);
      const State last = next;
      next.cost = kInf;
      for (const int s : {0, 1}) AddCut(last, s, least, next);
    }
    for (const int i : Order(plans.size(), [&](int i, int j) {
           return plans[i].cost < plans[j].cost;
         }))
      if (Finish(plans[i])) return true;
    return false;
  }

  // Finds the cheapest way to get closer to the same number of holes and parts
  // with one more cut in this profile.
  void AddCut(const State& state, int s, int64_t least, State& best) {
    const Polygons& p = in_[s];
    // how many holes and parts more or less than the other profile
    const auto excess = [&](const State& t) {
      const ivec2 num = Count(t.cut[s].polys) - Count(t.cut[1 - s].polys);
      return std::abs(num[0]) + std::abs(num[1]);
    };
    if (excess(state) == 0) return;
    const double tiny = 1e-6 * scale_.size;
    const int64_t work = NumPoint(p) + in_[0].size() * in_[1].size();
    const auto attempt = [&](vec2 v, vec2 w) {
      work_ -= work;
      State t = state;
      if (AddImages(t.cut[s], s, v, w) && excess(t) < excess(state)) {
        Evaluate(t);
        if (t.cost < best.cost) best = t;
      }
    };
    for (size_t i = 0; i < p.size(); ++i) {
      for (size_t j = 0; j < p.size(); ++j) {
        if (work_ < least) return;
        // From holes to other holes or to parts, and from parts to parts
        const int order = IsHole(p[i]) - IsHole(p[j]);
        if (order > 0 || (order == 0 && i > j)) continue;
        const Samples places(p[j], scale_.length / 30);
        for (const vec2& v : places.pos)
          attempt(v, Snap(p[i], i == j ? Across(p[j], v) : v));
        // along the mirror lines
        for (const auto& x : symmetries_)
          for (const vec2& v : x[s].Crossings(p[j], tiny))
            for (const vec2& w : x[s].Crossings(p[i], tiny))
              if (i != j) attempt(v, w);
      }
    }
  }

  // Also makes the images of a cut, so the profile stays symmetric.
  bool AddImages(CutProfile& cut, int s, vec2 v, vec2 w) const {
    const double same = 0.02 * scale_.size;
    std::vector<Cut> lines = {{v, w}};
    for (size_t k = 0; k < lines.size() && cut.cuts.size() < 8; ++k) {
      const vec2 p = lines[k][0], q = lines[k][1];
      const auto isSame = [&](const Cut& x) {
        return Distance(p, x[0], x[1]) < same && Distance(q, x[0], x[1]) < same;
      };
      if (std::any_of(cut.cuts.begin(), cut.cuts.end(), isSame)) continue;
      if (!cut.Add(in_[s], p, q, scale_.size)) return false;
      for (const auto& x : symmetries_)
        lines.push_back(
            {Nearest(in_[s], x[s](p)).pos, Nearest(in_[s], x[s](q)).pos});
    }
    return true;
  }

  // The closest place on a contour, or a point of it close by
  vec2 Snap(const SimplePolygon& c, vec2 v) const {
    return Nearest({c}, v, 0.02 * scale_.size).pos;
  }

  // The shortest way across a contour from this place
  vec2 Across(const SimplePolygon& c, vec2 v) const {
    const Outline outline(c);
    const int num = 60;
    const double start = Nearest({c}, v).at;
    const auto place = [&](int i) {
      return outline(start + outline.Length() * i / num);
    };
    const auto distance = [&](int i) { return la::length(place(i) - v); };
    double least = kInf;
    vec2 best = v;
    for (int i = 1; i < num; ++i) {
      const double d = distance(i);
      if (d >= least || d > std::min(distance(i - 1), distance(i + 1)) ||
          d > 0.8 * outline.Length() * std::min(i, num - i) / num)
        continue;
      least = d;
      best = place(i);
    }
    return best;
  }

  // Finds the cheapest partners. What is left over ends at a point.
  void Evaluate(State& state) {
    state.cost = 0;
    state.partners.clear();
    for (const bool isHole : {false, true}) {
      std::vector<int> index[2];
      for (const int s : {0, 1})
        for (size_t i = 0; i < state.cut[s].polys.size(); ++i)
          if (IsHole(state.cut[s].polys[i]) == isHole) index[s].push_back(i);
      const size_t n = std::max(index[0].size(), index[1].size());
      for (const int s : {0, 1}) index[s].resize(n, -1);
      std::vector<std::vector<double>> cost(n);
      for (size_t i = 0; i < n; ++i)
        for (const int j : index[1])
          cost[i].push_back(Cost(state, index[0][i], j));
      std::vector<int> order(n);
      std::iota(order.begin(), order.end(), 0);
      // Swap two of them as long as that's cheaper.
      for (size_t i = 1; i < n; ++i) {
        for (size_t j = 0; j < i; ++j) {
          if (cost[i][order[j]] + cost[j][order[i]] >
              cost[i][order[i]] + cost[j][order[j]] - 1e-9)
            continue;
          std::swap(order[i], order[j]);
          i = 0;
          break;
        }
      }
      for (size_t i = 0; i < n; ++i) {
        state.partners.push_back({index[0][i], index[1][order[i]]});
        state.cost += cost[i][order[i]];
      }
    }
  }

  double Cost(const State& state, int i, int j) {
    const int index[2] = {i, j};
    int from[2];
    for (const int s : {0, 1})
      from[s] = index[s] < 0 ? -2 : state.cut[s].from[index[s]];
    for (const int s : {0, 1})
      if (from[s] < -2 && from[1 - s] >= 0 &&
          from[1 - s] != CutProfile::For(from[s]))
        return kNever;
    const bool canKnow =
        std::min(from[0], from[1]) > -3 && from[0] != -1 && from[1] != -1;
    // A point is the last one.
    const auto place = [&](int s) -> size_t {
      return from[s] < 0 ? in_[s].size() : from[s];
    };
    double unknown = -1;
    double& known =
        canKnow ? known_[place(0) * (in_[1].size() + 1) + place(1)] : unknown;
    if (known >= 0) return known;
    bool isPossible = true;
    for (const int s : {0, 1})
      if (from[s] == -2)
        isPossible &=
            from[1 - s] >= 0 && std::isfinite(center_[1 - s][from[1 - s]].x);
    known = isPossible ? std::min(kNever, Match(state, i, j, {}, true).cost)
                       : kNever;
    return known;
  }

  // Pairs up two contours. One of them can be a point, where the other one
  // ends. isRough: only the cost, for comparing cuts, and faster.
  Band Match(const State& state, int i, int j, const std::vector<vec4>& avoid,
             bool isRough) {
    if (work_ < 0) return {};
    const int index[2] = {i, j};
    SimplePolygon outline[2], on[2];
    for (const int s : {0, 1}) {
      if (index[s] >= 0) {
        outline[s] = state.cut[s].polys[index[s]];
      } else {
        const int from = state.cut[1 - s].from[index[1 - s]];
        outline[s] = {from < 0 ? vec2(0.0) : center_[1 - s][from]};
      }
    }
    const std::array<Symmetry, 2>* turn = nullptr;
    for (const auto& x : symmetries_) {
      if (i < 0 || j < 0) break;
      SimplePolygon own[2];
      bool isOwn[2];
      for (const int s : {0, 1}) {
        own[s] = x[s].Crossings(outline[s], 1e-6 * scale_.size);
        isOwn[s] = x[s].IsTurn() ? IsImage(x[s], Measure({outline[s]}).center)
                                 : own[s].size() == 2;
      }
      if (isOwn[0] != isOwn[1]) return {};
      if (!isOwn[0]) continue;
      if (x[0].IsTurn()) turn = &x;
      for (const int s : {0, 1}) Append(on[s], own[s]);
    }
    Band band;
    const bool isFree = on[0].empty();
    // First roughly, then through a pair of that, and once more through one on
    // the opposite side.
    for (const int num : {30, 100, 100}) {
      if (num == 30 && !isFree && !isRough) continue;
      Matcher matcher(outline, on, scale_.length / num, scale_, place_, avoid,
                      work_);
      matcher.Search(on, turn);
      band.cost = matcher.Cost();
      if (isRough || band.cost == kInf) return band;
      band.pairs = matcher.Pairs();
      for (const auto& x : symmetries_)
        for (Pair& y : band.pairs)
          y.onAxis |=
              i >= 0 && j >= 0 && !x[0].IsTurn() &&
              std::max(la::length(x[0](y.p[0]) - y.p[0]),
                       la::length(x[1](y.p[1]) - y.p[1])) < 1e-6 * scale_.size;
      if (!isFree) break;
      const Pair& x = band.pairs[band.pairs.size() / 2];
      for (const int s : {0, 1}) {
        on[s] = {x.p[s]};
        if (turn) on[s].push_back((*turn)[s](x.p[s]));
      }
    }
    if (i < 0) band.from = 0.25;
    if (j < 0) band.to = 0.75;
    return band;
  }

  // Pairs up all points. Where the sides cross, the next round goes another
  // way.
  bool Finish(const State& state) {
    std::vector<vec4> avoid;
    for (int round = 0; round < 12; ++round) {
      std::vector<Band> all;
      for (const ivec2& x : state.partners) {
        all.push_back(Match(state, x[0], x[1], avoid, false));
        if (all.back().cost == kInf) return false;
      }
      std::vector<vec4> crossings, twisted;
      // First with flat sides, and with twisted ones only where those cross.
      // Then with all of them twisted, and closer and closer to the pairs.
      for (int attempt = 0; attempt < 7; ++attempt) {
        const bool isFlat = attempt < 3;
        const double tolerance =
            kTolerance * (isFlat ? 1 : 8.0 / (1 << attempt)) * scale_.size;
        std::vector<Band> next = all;
        for (Band& band : next) {
          Tidy(band.pairs, 6 * tolerance, tolerance);
          if (isFlat)
            band.pairs = Flattener(vec3(scale_.offset, scale_.size),
                                   1e-9 * scale_.size, twisted)(band.pairs);
          for (const int s : {0, 1})
            MarkCuts(band, s, state.cut[s].cuts, 1e-9 * scale_.size);
        }
        crossings.clear();
        if (!FindCrossings(next, work_, crossings)) return false;
        const bool isShut = crossings.empty() && HasShutCut(next);
        const size_t num = crossings.size() + isShut;
        if (num < numCrossing_) {
          numCrossing_ = num;
          std::swap(sides, next);
        }
        if (crossings.empty()) return !isShut;
        twisted.insert(twisted.end(), crossings.begin(), crossings.end());
      }
      // each place only once
      const size_t first = avoid.size();
      for (const vec4& v : crossings)
        if (std::none_of(avoid.begin() + first, avoid.end(),
                         [&](const vec4& w) {
                           return la::length(v - w) < 0.03 * scale_.size;
                         }))
          avoid.push_back(v);
    }
    return false;
  }
};

// Which parts or holes of two profiles become each other, if one of them has
// more: each one goes with the closest one of the other profile, or with
// several at the same distance. offset: from the first profile to the second
// one
std::vector<ivec2> Partners(const Polygons (&p)[2], bool isHole, vec2 offset,
                            double tolerance,
                            const std::function<bool(const ivec2&)>& canPair) {
  std::vector<ivec2> pairs;
  const int more = Count(p[1])[isHole] > Count(p[0])[isHole];
  for (const int s : {more, 1 - more}) {
    const std::vector<ivec2> known = pairs;
    for (int i = 0; i < static_cast<int>(p[s].size()); ++i) {
      if (IsHole(p[s][i]) != isHole ||
          std::any_of(known.begin(), known.end(),
                      [&](const ivec2& x) { return x[s] == i; }))
        continue;
      // How far its points are from the area of each other one
      std::vector<std::pair<double, ivec2>> off;
      double least = kInf;
      for (int j = 0; j < static_cast<int>(p[1 - s].size()); ++j) {
        const Polygons other = {p[1 - s][j]};
        const ivec2 pair = s == 0 ? ivec2(i, j) : ivec2(j, i);
        if (IsHole(other[0]) != isHole || !canPair(pair)) continue;
        double sum = 0;
        for (vec2 v : p[s][i]) {
          v += s == 0 ? offset : -offset;
          if (Winding(v, other) == 0) sum += Nearest(other, v).distance;
        }
        off.push_back({sum / p[s][i].size(), pair});
        least = std::min(least, off.back().first);
      }
      for (const auto& x : off)
        if (x.first <= least + tolerance) pairs.push_back(x.second);
    }
  }
  return pairs;
}

// Divides twisted sides along the outlines, and returns in how many parts to
// divide them in height, so that the triangles are closer to them than the
// tolerance, and turn by less than 20 degrees from one to the next. Flat sides
// stay whole.
int DivideTwisted(Band& band, const mat3x4 (&to)[2], double tolerance) {
  const auto place = [&](const Pair& x, int s) {
    return to[s] * vec4(x.p[s], 0.0, 1.0);
  };
  int numRow = 1;
  std::vector<Pair> out;
  for (size_t i = 0; i < band.pairs.size(); ++i) {
    const Pair x = band.pairs[i];
    const Pair& y = band.pairs[(i + 1) % band.pairs.size()];
    const vec3 a = place(y, 0) - place(x, 0);
    const vec3 b = place(y, 1) - place(x, 1);
    const vec3 up =
        (place(x, 1) - place(x, 0) + place(y, 1) - place(y, 0)) / 2.0;
    const vec3 normal = la::cross(a + b, up);
    // between both diagonals
    const double gap =
        normal == vec3(0.0)
            ? 0
            : std::abs(la::dot(b - a, la::normalize(normal))) / 4;
    int num = 1;
    if (gap > 1e-3 * tolerance) {
      num = std::max(
          1.0, std::ceil(std::sqrt(gap / tolerance * la::length(a + b) / 2 /
                                   la::length(up))));
      double parts = gap / tolerance / num;
      if (std::min(la::length(a), la::length(b)) > tolerance / 10)
        parts = std::max(
            parts, math::acos(la::dot(la::normalize(a), la::normalize(b))) /
                       radians(20));
      numRow = std::max(
          numRow, static_cast<int>(std::ceil(std::min<double>(parts, 64))));
    }
    for (int k = 0; k < num; ++k) {
      Pair next = x;
      for (const int s : {0, 1}) {
        next.p[s] = la::lerp(x.p[s], y.p[s], static_cast<double>(k) / num);
        if (k > 0) next.onCut[s] = x.isCut[s];
      }
      out.push_back(next);
    }
  }
  band.pairs = std::move(out);
  return numRow;
}

// The cross-sections of all sides: at both ends, wherever a cut opens or
// something starts or ends, and more where the sides are twisted.
LoftStep MakeStep(std::vector<Band> sides, const mat3x4 (&to)[2],
                  double tolerance) {
  int numRow = 1;
  std::set<double> heights = {0, 1};
  for (Band& band : sides) {
    numRow = std::max(numRow, DivideTwisted(band, to, tolerance));
    for (const Pair& x : band.pairs) {
      const vec2 range = Range(band, x);
      heights.insert(range[0]);
      heights.insert(range[1]);
    }
  }
  for (int row = 1; row < numRow; ++row) {
    const double at = static_cast<double>(row) / numRow;
    if (*heights.lower_bound(at - 1e-3) > at + 1e-3) heights.insert(at);
  }
  LoftStep step;
  for (const double at : heights) {
    Polygons section;
    for (const Band& band : sides) {
      section.push_back({});
      for (const Pair& x : band.pairs)
        section.back().push_back(PlaceAt(band, x, at));
    }
    step.crossSections.push_back(std::move(section));
    step.path.push_back(to[0] * (1 - at) + to[1] * at);
  }
  return step;
}

// Whether both ends of a band together are a hole
bool IsHole(const Band& band) {
  double area = 0;
  for (const int s : {0, 1}) {
    SimplePolygon c;
    for (const Pair& x : band.pairs) c.push_back(x.p[s]);
    area += SignedArea(c);
  }
  return area < 0;
}

// How close triangles have to be to twisted sides, starting with this
// tolerance. If they are too coarse for a thin wall, they go through it, and
// the solid gets more holes than it should have.
double FindTolerance(const Polygons (&p)[2], const std::vector<Band>& sides,
                     const mat3x4 (&to)[2], double tolerance) {
  // The Euler characteristic of a solid is that of both ends, without what they
  // have in common with the part between them.
  int genus = 1;
  for (const Polygons& polys : p)
    for (const SimplePolygon& c : polys)
      if (const double area = SignedArea(c); area != 0)
        genus -= area > 0 ? 1 : -1;
  size_t num = 0;
  for (const Band& band : sides) {
    genus += IsHole(band) ? -1 : 1;
    num += band.pairs.size();
  }
  for (const double part : {1.0, 0.5, 0.25, 0.125}) {
    const LoftStep step = MakeStep(sides, to, part * tolerance);
    if (NumPoint(step.crossSections[0]) == num ||
        Manifold::Sweep(step.crossSections, step.path).Genus() == genus)
      return part * tolerance;
  }
  return tolerance;
}

// Connects whole parts with each of those that they become, and adds the sides
// of all that. So where a pipe becomes several ones, its wall stays closed.
// Returns nothing if the sides cross.
std::vector<Band> Branch(const Polygons (&p)[2], const mat3x4 (&to)[2],
                         double& tolerance) {
  const Scale scale(p);
  // The part around each hole. There can't be another part in a hole.
  std::vector<int> around[2];
  for (const int s : {0, 1}) {
    for (const SimplePolygon& c : p[s]) {
      around[s].push_back(-1);
      for (size_t j = 0; j < p[s].size(); ++j) {
        if (IsHole(c) == IsHole(p[s][j]) ||
            !IsInside(c, {p[s][j]}, 1e-9 * scale.size))
          continue;
        if (!IsHole(c)) return {};
        around[s].back() = j;
      }
    }
  }
  const auto parents = [&](const ivec2& x) {
    return ivec2(around[0][x[0]], around[1][x[1]]);
  };
  const std::vector<ivec2> parts =
      Partners(p, false, scale.offset, 0.01 * scale.size,
               [](const ivec2&) { return true; });
  const std::vector<ivec2> holes =
      Partners(p, true, scale.offset, 0.01 * scale.size, [&](const ivec2& x) {
        return std::find(parts.begin(), parts.end(), parents(x)) != parts.end();
      });
  std::vector<Band> out;
  double least = tolerance;
  for (const ivec2& part : parts) {
    Polygons own[2];
    bool isFilled[2] = {false, false};
    for (const int s : {0, 1}) {
      own[s] = {p[s][part[s]]};
      for (int i = 0; i < static_cast<int>(p[s].size()); ++i) {
        if (around[s][i] != part[s]) continue;
        // Not those that only have partners in other parts
        bool isAny = false;
        bool isHere = false;
        for (const ivec2& x : holes) {
          isAny |= x[s] == i;
          isHere |= x[s] == i && parents(x) == part;
        }
        if (isHere || !isAny) own[s].push_back(p[s][i]);
        isFilled[s] |= isHere;
      }
    }
    Solver solver(own);
    if (!solver.Solve()) return {};
    ivec2 num(0, 0);  // the holes that don't open to the side
    for (const Band& band : solver.sides) {
      for (const int s : {0, 1}) {
        SimplePolygon c;
        for (const Pair& x : band.pairs) c.push_back(x.p[s]);
        num[s] += SignedArea(c) < 0;
      }
      // The parts overlap, but nothing fills a hole. So it has to count as
      // often as all of them together.
      out.insert(out.end(), IsHole(band) ? parts.size() : 1, band);
    }
    // Another part would fill a hole that opens to the side.
    for (const int s : {0, 1})
      if (isFilled[s] && num[s] < Count(own[s])[1]) return {};
    least = std::min(least, FindTolerance(own, solver.sides, to, tolerance));
  }
  tolerance = least;
  return out;
}

// Finds the step between two profiles that see each other from the front.
LoftStep Match(Polygons (&p)[2], mat3x4 (&to)[2]) {
  // always in the same order, so the way back is the same
  if (p[1] < p[0]) {
    std::swap(p[0], p[1]);
    std::swap(to[0], to[1]);
  }
  const double size = std::max(la::length(to[0][0]), la::length(to[1][0]));
  double tolerance = kTolerance * Scale(p).size * size;
  std::vector<Band> sides;
  if (Count(p[0])[0] != Count(p[1])[0]) sides = Branch(p, to, tolerance);
  if (sides.empty()) {
    Solver solver(p);
    if (solver.Solve())
      tolerance = FindTolerance(p, solver.sides, to, tolerance);
    sides = std::move(solver.sides);
  }
  // If nothing fits at all, both profiles end at points on the way.
  const size_t numSide = sides.size();
  for (const int s : {0, 1}) {
    for (size_t c = 0; c < p[s].size() && numSide == 0; ++c) {
      const vec2 center = Measure({p[s][c]}).center;
      Band band;
      band.from = 0.5 * s;
      band.to = band.from + 0.5;
      for (const vec2& v : p[s][c]) {
        band.pairs.push_back({{center, center}});
        band.pairs.back().p[s] = v;
      }
      sides.push_back(band);
    }
  }
  return MakeStep(std::move(sides), to, tolerance);
}

// The second profile with a point for each one of the first, if they hardly
// differ in more than size and place. If they differ in nothing else, the
// outlines can start at other points. A single point is the tip of all
// contours. Returns nothing if they differ in more.
Polygons Join(const Polygons& a, const Polygons& b, bool canMatch) {
  if (a.size() != b.size()) return {};
  const Measure p(a), q(b);
  Polygons out;
  std::vector<Band> sides;
  bool isClose = false;
  for (size_t c = 0; c < a.size(); ++c) {
    const int n = a[c].size();
    if (b[c].size() != a[c].size()) return {};
    // Whether the points are this close if the second outline starts here
    const auto isWithin = [&](double most, int start) {
      for (int i = 0; i < n; ++i)
        if (la::length((a[c][i] - p.center) / p.radius -
                       (b[c][(i + start) % n] - q.center) / q.radius) > most)
          return false;
      return true;
    };
    int start = 0;
    while (start < n && !isWithin(1e-9, start)) ++start;
    if (start == n) {
      if (!canMatch || !isWithin(kClose, 0)) return {};
      isClose = true;
    }
    out.push_back({});
    sides.push_back({});
    for (int i = 0; i < n; ++i) {
      out[c].push_back(b[c][(i + start) % n]);
      sides[c].pairs.push_back({{a[c][i], out[c][i]}});
    }
  }
  std::vector<vec4> crossings;
  int64_t work = 1000000;
  if (isClose && (!FindCrossings(sides, work, crossings) || !crossings.empty()))
    return {};
  return out;
}
}  // namespace

namespace manifold {

std::vector<LoftStep> MatchLoft(const std::vector<Polygons>& profiles,
                                const std::vector<mat3x4>& poses) {
  // Sweep() needs a cross-section for each pose.
  const std::vector<LoftStep> invalid = {{{}, {mat3x4()}}};
  if (profiles.size() != poses.size() || profiles.size() < 2) return invalid;
  std::vector<Polygons> clean;
  for (size_t k = 0; k < profiles.size(); ++k) {
    const auto isSame = [&](vec2 p, vec2 q) {
      return poses[k] * vec4(p, 0.0, 1.0) == poses[k] * vec4(q, 0.0, 1.0);
    };
    const bool isClockwise = TotalSignedArea(profiles[k]) < 0;
    clean.push_back({});
    for (SimplePolygon c : profiles[k]) {
      for (const vec2& v : c)
        if (!la::all(la::isfinite(poses[k] * vec4(v, 0.0, 1.0))))
          return invalid;
      if (isClockwise) std::reverse(c.begin(), c.end());
      // Points at the same place are one, also where a pose makes a tip.
      c.erase(std::unique(c.begin(), c.end(), isSame), c.end());
      while (c.size() > 1 && isSame(c[0], c.back())) c.pop_back();
      if (!c.empty()) clean.back().push_back(std::move(c));
    }
  }
  std::vector<LoftStep> steps;
  bool isOpen = false;  // whether the last step can go on
  for (size_t k = 0; k + 1 < profiles.size(); ++k) {
    Polygons p[2] = {clean[k], clean[k + 1]};
    mat3x4 to[2] = {poses[k], poses[k + 1]};
    const bool goesOn = isOpen;
    isOpen = false;
    if (p[0].empty() || p[1].empty()) continue;
    vec3 center[2];
    for (const int s : {0, 1})
      center[s] = to[s] * vec4(Measure(p[s]).center, 0.0, 1.0);
    const vec3 along = center[1] - center[0];
    // More than zero if a profile is seen from the front in this direction
    double facing[2];
    for (const int s : {0, 1}) {
      const vec3 normal = la::cross(to[s][0], to[s][1]);
      facing[s] = la::dot(normal, along);
      if (std::abs(facing[s]) <=
          kMinRelativePrecision * la::length(normal) * la::length(along))
        facing[s] = 0;
    }
    const double both = facing[0] * facing[1];
    if (goesOn) p[0] = steps.back().crossSections.back();
    // At a tip, all points of the other profile are in one place, or each one
    // is in the closest one of several.
    bool isTip = false;
    for (const int s : {0, 1}) {
      if (std::any_of(p[s].begin(), p[s].end(),
                      [](const SimplePolygon& c) { return c.size() > 1; }))
        continue;
      const Polygons tips = p[s];
      p[s] = p[1 - s];
      for (SimplePolygon& c : p[s])
        for (vec2& v : c) v = Nearest(tips, v).pos;
      isTip = true;
    }
    const Polygons next = isTip       ? p[1]
                          : both >= 0 ? Join(p[0], p[1], both > 0)
                                      : Polygons();
    if (!next.empty()) {
      if (!goesOn) steps.push_back({{p[0]}, {to[0]}});
      steps.back().crossSections.push_back(next);
      steps.back().path.push_back(to[1]);
      isOpen = !isTip;
      continue;
    }
    if (facing[0] == 0 && facing[1] == 0) continue;
    if (both < 0) {
      // One is seen from the back: mirrored along the axis that leaves less of
      // a turn between the profiles, and so that they lie the same way in 2D as
      // in space
      const auto turn = [&](int axis) {
        return la::dot(la::normalize(to[0][axis]), la::normalize(to[1][axis]));
      };
      const int axis = turn(0) <= turn(1) ? 0 : 1;
      const vec3 dir = to[1][axis];
      const double shift =
          la::dot(to[0][3] - to[1][3], dir) / la::dot(dir, dir);
      to[1][3] += shift * dir;
      to[1][axis] = -dir;
      for (SimplePolygon& c : p[1]) {
        for (vec2& v : c) v[axis] = shift - v[axis];
        std::reverse(c.begin(), c.end());
      }
    }
    steps.push_back(Match(p, to));
  }
  return steps;
}

Manifold Loft(const std::vector<Polygons>& profiles,
              const std::vector<mat3x4>& poses) {
  const std::vector<LoftStep> steps = MatchLoft(profiles, poses);
  std::vector<Manifold> solids;
  for (const LoftStep& step : steps)
    solids.push_back(Manifold::Sweep(step.crossSections, step.path));
  if (solids.size() == 1) return solids[0];
  return Manifold::BatchBoolean(solids, OpType::Add).AsOriginal();
}
}  // namespace manifold
