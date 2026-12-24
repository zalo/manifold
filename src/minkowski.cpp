// Copyright 2024 The Manifold Authors.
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

#include "csg_tree.h"
#include "execution_impl.h"
#include "impl.h"
#include "parallel.h"
#include "tri_dist.h"

// The sum of two convex solids is the hull of the sums of their verts. So this
// covers each operand with convex parts, and unites the hulls of every pair of
// parts.

namespace {
using namespace manifold;
using Impl = Manifold::Impl;

// The verts of a convex solid or of a single triangle.
using Part = std::vector<vec3>;

Part Verts(const Impl& impl) {
  return {impl.vertPos_.begin(), impl.vertPos_.end()};
}

Part Triangle(const Impl& impl, size_t tri) {
  Part verts;
  for (int i : {0, 1, 2})
    verts.push_back(impl.vertPos_[impl.halfedge_.Start(3 * tri + i)]);
  return verts;
}
}  // namespace

namespace manifold {

/**
 * Convex solids and single triangles that together cover this manifold, each
 * given by its verts. Empty if cancelled.
 */
std::vector<std::vector<vec3>> Manifold::Impl::ConvexParts(
    ExecutionContext::Impl* ctx) const {
  if (IsConvex()) return {Verts(*this)};
  std::vector<Part> parts;
  std::vector<std::shared_ptr<CsgLeafNode>> pieces;
  for (const Manifold& piece : ConvexDecomposition(0, ctx)) {
    if (piece.Status() != Error::NoError) return {};
    const auto impl = piece.GetCsgLeafNode().GetImpl();
    pieces.push_back(std::make_shared<CsgLeafNode>(impl));
    parts.push_back(Verts(*impl));
  }

  // The decomposition leaves out what is thinner than epsilon, but that is not
  // thin once it is swept, so add the triangles that are not on any piece.
  const auto surface = CsgLeafNode::Compose(pieces)->GetImpl();
  const auto isCovered = [&](vec3 point) {
    const double tolerance = 10 * epsilon_;
    double distSquared = tolerance * tolerance;
    bool isNear = false;
    surface->collider_.Nearest(point, distSquared, [&](int tri) {
      const Part t = Triangle(*surface, tri);
      vec3 closest;
      if (PointTriangleDistanceSquared(point, {t[0], t[1], t[2]}, closest) >
          distSquared)
        return;
      isNear = true;
      distSquared = 0;
    });
    return isNear;
  };
  std::vector<char> isThin(NumTri());
  for_each_n(autoPolicy(NumTri(), 1000), countAt(0_uz), NumTri(),
             [&](size_t tri) {
               const Part t = Triangle(*this, tri);
               isThin[tri] = !isCovered(t[0]) || !isCovered(t[1]) ||
                             !isCovered(t[2]) ||
                             !isCovered((t[0] + t[1] + t[2]) / 3.0);
             });
  for (size_t tri = 0; tri < isThin.size(); ++tri)
    if (isThin[tri]) parts.push_back(Triangle(*this, tri));
  return parts;
}

/**
 * Compute the minkowski sum of two manifolds.
 *
 * @param other The other Impl to minkowski sum/diff with this one.
 * @param inset Whether it should subtract (erode) rather than add (dilate).
 */
Manifold Manifold::Impl::Minkowski(const Impl& other, bool inset,
                                   ExecutionContext::Impl* ctx) const {
  // Cancellation is observed between batches of hulls and, since the same ctx
  // goes to GetCsgLeafNode, by the cancel checks inside each Boolean. The
  // granularity inside a batch of hulls is the batch.
  auto cancelled = [] {
    auto impl = std::make_shared<Impl>();
    impl->status_ = Error::Cancelled;
    return Manifold(impl);
  };
  if (IsCancelled(ctx)) return cancelled();

  // The result has the finer precision of the two operands, including an empty
  // result.
  const double relPrecision = std::min(relPrecision_, other.relPrecision_);

  // An empty operand changes nothing.
  if (IsEmpty() || other.IsEmpty()) {
    auto result = std::make_shared<Impl>(*this);
    if (IsEmpty()) result->relPrecision_ = relPrecision;
    return Manifold(result);
  }

  // Erosion removes the sweep of the other operand over this one's surface.
  std::vector<Part> partsA;
  if (inset) {
    for (size_t tri = 0; tri < NumTri(); ++tri)
      partsA.push_back(Triangle(*this, tri));
  } else {
    partsA = ConvexParts(ctx);
  }
  // Eroding a convex solid by another is the same as by the other's hull.
  const std::vector<Part> partsB = inset && IsConvex()
                                       ? std::vector<Part>{Verts(other)}
                                       : other.ConvexParts(ctx);
  if (IsCancelled(ctx)) return cancelled();

  // Unite in batches, to limit the memory used.
  constexpr size_t kMaxHulls = 1000;
  constexpr size_t kMaxBatches = 200;
  std::vector<Manifold> batches;
  const auto unite = [ctx](std::vector<Manifold>& items) {
    Manifold result = Manifold::BatchBoolean(items, OpType::Add);
    result.GetCsgLeafNode(ctx);
    items.clear();
    return result;
  };
  const size_t numHull = partsA.size() * partsB.size();
  for (size_t offset = 0; offset < numHull; offset += kMaxHulls) {
    if (IsCancelled(ctx)) return cancelled();
    std::vector<Manifold> hulls(std::min(numHull - offset, kMaxHulls));
    for_each_n(autoPolicy(hulls.size(), 1), countAt(0_uz), hulls.size(),
               [&](size_t i) {
                 const Part& a = partsA[(offset + i) / partsB.size()];
                 const Part& b = partsB[(offset + i) % partsB.size()];
                 Part sums;
                 sums.reserve(a.size() * b.size());
                 for (const vec3& v : a)
                   for (const vec3& w : b) sums.push_back(v + w);
                 // The hulls use the finer precision, so the Booleans that
                 // combine them do too.
                 auto hull = std::make_shared<Impl>();
                 hull->relPrecision_ = relPrecision;
                 hull->Hull(VecView<const vec3>(sums));
                 hulls[i] = Manifold(hull);
               });
    batches.push_back(unite(hulls));
    if (batches.size() == kMaxBatches) batches = {unite(batches)};
  }
  Manifold result = unite(batches);
  if (inset) {
    result = Manifold(std::make_shared<Impl>(*this)) - result;
    result.GetCsgLeafNode(ctx);
  }
  if (IsCancelled(ctx)) return cancelled();
  return result.AsOriginal(0);
}

}  // namespace manifold
