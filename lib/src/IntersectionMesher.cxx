//                                               -*- C++ -*-
/**
 *  @brief Intersection meshing algorithm
 *
 *  Copyright 2005-2026 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/SpecFunc.hxx>
#include <openturns/TBBImplementation.hxx>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>

#include "otmeshing/IntersectionMesher.hxx"
#include "otmeshing/CloudMesher.hxx"
#include "otmeshing/ConvexDecompositionMesher.hxx"
#include "otmeshing/ConvexHullMesher.hxx"
#include "otmeshing/UnionMesher.hxx"
#include "otmeshing/VolumeMesher.hxx"

#ifdef OPENTURNS_HAVE_CDDLIB
#include <setoper.h>
#include <cdd.h>
#endif

using namespace OT;

namespace OTMESHING
{

CLASSNAMEINIT(IntersectionMesher)
static const Factory<IntersectionMesher> Factory_IntersectionMesher;


/* Default constructor */
IntersectionMesher::IntersectionMesher()
  : PersistentObject()
{
  // Nothing to do
}

/* Virtual constructor */
IntersectionMesher * IntersectionMesher::clone() const
{
  return new IntersectionMesher(*this);
}

/* String converter */
String IntersectionMesher::__repr__() const
{
  OSS oss(true);
  oss << "class=" << IntersectionMesher::GetClassName();
  return oss;
}

/* String converter */
String IntersectionMesher::__str__(const String & ) const
{
  return __repr__();
}

// Collapse a convex vertex cloud to its extreme points. Grid-like inputs
// carry masses of interior vertices that are redundant for the H-rep but
// make the exact V-H conversion (GMP rationals) explode; the hull is the
// same polytope, so the intersection is unchanged.
static Sample ReduceConvexCloud(const Sample & cloud)
{
  const UnsignedInteger dimension = cloud.getDimension();
  if (cloud.getSize() <= 2 * (dimension + 1))
    return cloud;
  // Only full-dimensional clouds: flat cells hang Qhull instead of failing
  const Point cellMin(cloud.getMin());
  const Point cellMax(cloud.getMax());
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    if (!(cellMax[k] > cellMin[k]))
      return cloud;
  // Explicit hulls pay off only where Qhull is cheap (measured: instant in
  // low dim, 11 s for 64 points in 10D, 329 s for 128; full 1024-point 10D
  // cloud hangs). Above dim 8 the exact kernel digests raw clouds directly
  // (1.2 s on 1024 points in 10D).
  if (dimension > 8)
    return cloud;
  // Qhull may fail on degenerate high-dim grids: fall back to the raw
  // cloud, which the exact kernel digests directly (slower, still exact)
  try
  {
    return ConvexHullMesher().build(cloud).getVertices();
  }
  catch (const std::exception &)
  {
    LOGWARN(OSS() << "IntersectionMesher hull reduction failed, using raw cloud");
    return cloud;
  }
}

// Reset-proof key read: ResourceMap::Reset() (run e.g. by Sphinx plot
// pre-code before every figure) wipes module runtime keys, whose static
// initializers run only once at load. Fall back to the registered default
// instead of throwing; core keys are unaffected (restored from defaults).
static UnsignedInteger GetUIntKey(const char * key,
                                  const UnsignedInteger fallback)
{
  try
  {
    return ResourceMap::GetAsUnsignedInteger(key);
  }
  catch (const Exception &)
  {
    return fallback;
  }
}

// Forward declaration (defined after buildConvex)
static Mesh AssembleConvexPieces(const Collection<Sample> & pieces,
                                 const UnsignedInteger dimension);

struct IntersectionMesherConvexTreePolicy
{
  const IntersectionMesher & intersectionMesher_;
  const Collection<Sample> & input_;
  Collection<Sample> & output_;

  IntersectionMesherConvexTreePolicy(const IntersectionMesher & intersectionMesher,
                                     const Collection<Sample> & input,
                                     Collection<Sample> & output)
    : intersectionMesher_(intersectionMesher)
    , input_(input)
    , output_(output)
  {}

  inline void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r) const
  {
    for (UnsignedInteger n = r.begin(); n != r.end(); ++n)
      output_[n] = intersectionMesher_.buildConvexSample({input_[2 * n], input_[2 * n + 1]});
  }
};

// Support point of a vertex cloud along a direction, expressed in the
// coordinates relative to a common origin.  Translating both clouds of a
// pair by the same origin leaves the separation problem unchanged while
// keeping the projections at the scale of the cloud extent: with the raw
// coordinates the products carry the rounding of the coordinate magnitude,
// which dominates the gap for clouds located far from the origin.
static Point SupportPoint(const Sample & cloud,
                          const Point & direction,
                          const Point & origin)
{
  const UnsignedInteger size = cloud.getSize();
  const UnsignedInteger dimension = cloud.getDimension();
  UnsignedInteger best = 0;
  Scalar bestValue = 0.0;
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    bestValue += (cloud(0, k) - origin[k]) * direction[k];
  for (UnsignedInteger i = 1; i < size; ++ i)
  {
    Scalar value = 0.0;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      value += (cloud(i, k) - origin[k]) * direction[k];
    if (value > bestValue)
    {
      bestValue = value;
      best = i;
    }
  }
  return Point(cloud[best] - origin);
}

// Centroid of a vertex cloud in the coordinates relative to a common origin
static Point CloudCentroid(const Sample & cloud,
                           const Point & origin)
{
  const UnsignedInteger size = cloud.getSize();
  const UnsignedInteger dimension = cloud.getDimension();
  Point centroid(dimension);
  for (UnsignedInteger i = 0; i < size; ++ i)
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      centroid[k] += cloud(i, k) - origin[k];
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    centroid[k] /= size;
  return centroid;
}

// Largest absolute coordinate of a vertex cloud
static Scalar CloudMagnitude(const Sample & cloud)
{
  Scalar magnitude = 0.0;
  for (UnsignedInteger i = 0; i < cloud.getSize(); ++ i)
    for (UnsignedInteger k = 0; k < cloud.getDimension(); ++ k)
      magnitude = std::max(magnitude, std::abs(cloud(i, k)));
  return magnitude;
}

// Conservative disjointness witness for two convex clouds: a direction d
// with max(A.d) < min(B.d) proves disjointness (strict separation, exact
// floating-point support evaluations with tolerance margin). Never wrongly
// prunes: unproven pairs fall through to the exact kernel. Heuristic
// descent from the centroid difference, bounded iterations.
static Bool FindSeparatingDirection(const Sample & cloudA,
                                    const Sample & cloudB)
{
  const UnsignedInteger dimension = cloudA.getDimension();
  const Scalar epsilon = SpecFunc::Precision;
  const Scalar scale = (cloudA.computeRange().norm() + cloudB.computeRange().norm()) / 2.0;
  // The projections are evaluated on coordinates translated by a common
  // origin, whose rounding is bounded by eps * |x|.  The tolerance must cover
  // that rounding: with the extent-only term, clouds located around 1e15 have
  // a gap uncertainty of order one while the tolerance stays around 1e-8, and
  // an intersecting pair can be wrongly declared separated.
  const Scalar magnitude = std::max(CloudMagnitude(cloudA), CloudMagnitude(cloudB));
  const Scalar tolerance = std::sqrt(epsilon) * (1.0 + scale)
                         + epsilon * magnitude * std::sqrt(1.0 * dimension);
  const Point origin(cloudA[0]);
  Point direction(dimension);
  {
    const Point centerA(CloudCentroid(cloudA, origin));
    const Point centerB(CloudCentroid(cloudB, origin));
    Scalar norm = 0.0;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      direction[k] = centerB[k] - centerA[k];
      norm += direction[k] * direction[k];
    }
    if (!(norm > 0.0))
      return false;
    norm = std::sqrt(norm);
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      direction[k] /= norm;
  }
  for (UnsignedInteger iteration = 0; iteration < 32; ++ iteration)
  {
    const Point supportA(SupportPoint(cloudA, direction, origin));
    Point opposite(dimension);
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      opposite[k] = -direction[k];
    const Point supportB(SupportPoint(cloudB, opposite, origin));
    // gap along d: supportA.d - supportB.d < 0 proves separation
    Scalar gap = 0.0;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      gap += (supportA[k] - supportB[k]) * direction[k];
    if (gap < -tolerance)
      return true;
    // subgradient descent on the sphere
    Scalar gradNorm = 0.0;
    Point step(dimension);
    Scalar alignment = 0.0;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      step[k] = supportA[k] - supportB[k];
      alignment += step[k] * direction[k];
    }
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      step[k] -= alignment * direction[k];
      gradNorm += step[k] * step[k];
    }
    if (!(gradNorm > 0.0))
      return false;
    gradNorm = std::sqrt(gradNorm);
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      direction[k] -= (0.5 / gradNorm) * step[k];
    Scalar norm = 0.0;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      norm += direction[k] * direction[k];
    if (!(norm > 0.0))
      return false;
    norm = std::sqrt(norm);
    for (UnsignedInteger k = 0; k < dimension; ++ k)
      direction[k] /= norm;
  }
  return false;
}

// Bounding boxes of non-empty vertex clouds (caller-filtered)
static void ComputeCloudBounds(const Collection<Sample> & pieces,
                               Sample & lower,
                               Sample & upper)
{
  const UnsignedInteger size = pieces.getSize();
  const UnsignedInteger dimension = pieces[0].getDimension();
  lower = Sample(size, dimension);
  upper = Sample(size, dimension);
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    lower[i] = pieces[i].getMin();
    upper[i] = pieces[i].getMax();
  }
}

// Number of cells of a `cellsPerDim` subdivision, or a flag telling that the
// count exceeds `cap`.  Each multiplication is checked first: in dimension 64
// a power of two subdivision wraps to zero on 64 bits, and a wrapped count
// would pass the cap test and leave the grid empty.
static Bool GridSizeExceedsCap(const UnsignedInteger cellsPerDim,
                               const UnsignedInteger dimension,
                               const UnsignedInteger cap,
                               UnsignedInteger & totalCells)
{
  totalCells = 1;
  for (UnsignedInteger k = 0; k < dimension; ++ k)
  {
    if (totalCells > cap / cellsPerDim)
      return true;
    totalCells *= cellsPerDim;
  }
  return totalCells > cap;
}

// Insert one side into the grid: every piece whose bounding box spans at most
// 64 cells is listed in each of them, the others are listed in `globals` and
// paired globally.  The spanned cell ranges are kept for the pair emission.
static void InsertGridPieces(const Sample & lower,
                             const Sample & upper,
                             const UnsignedInteger dimension,
                             const UnsignedInteger cellsPerDim,
                             const Point & globalLower,
                             const Point & cellSize,
                             const std::vector<UnsignedInteger> & strides,
                             std::vector< std::vector<UnsignedInteger> > & grid,
                             std::vector<UnsignedInteger> & firstCells,
                             std::vector<UnsignedInteger> & lastCells,
                             std::vector<UnsignedInteger> & globals)
{
  const UnsignedInteger count = lower.getSize();
  std::vector<UnsignedInteger> first(dimension, 0);
  std::vector<UnsignedInteger> last(dimension, 0);
  for (UnsignedInteger i = 0; i < count; ++ i)
  {
    UnsignedInteger span = 1;
    Bool tooWide = false;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      UnsignedInteger c0 = static_cast<UnsignedInteger>((lower(i, k) - globalLower[k]) / cellSize[k]);
      UnsignedInteger c1 = static_cast<UnsignedInteger>((upper(i, k) - globalLower[k]) / cellSize[k]);
      c0 = std::min(c0, cellsPerDim - 1);
      c1 = std::min(c1, cellsPerDim - 1);
      first[k] = c0;
      last[k] = c1;
      // Same overflow guard as the cell count: a wrapped span would fall back
      // under the budget and enumerate an astronomical odometer.
      const UnsignedInteger extent = c1 - c0 + 1;
      if (span > 64 / extent)
      {
        tooWide = true;
        break;
      }
      span *= extent;
    }
    if (tooWide || (span > 64))
    {
      globals.push_back(i);
      continue;
    }
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      firstCells[i * dimension + k] = first[k];
      lastCells[i * dimension + k] = last[k];
    }
    // odometer over the spanned cell range
    std::vector<UnsignedInteger> cursor = first;
    for (;;)
    {
      UnsignedInteger cell = 0;
      for (UnsignedInteger k = 0; k < dimension; ++ k)
        cell += cursor[k] * strides[k];
      grid[cell].push_back(i);
      UnsignedInteger k = 0;
      while ((k < dimension) && (++cursor[k] > last[k]))
      {
        cursor[k] = first[k];
        ++ k;
      }
      if (k >= dimension)
        break;
    }
  }
}

// Deterministic candidate order: the dense policy walks n = j * n1 + i, so it
// emits (0, 0), (1, 0), ... (n1 - 1, 0), (0, 1), ... Sorting by second index
// then first reproduces that sequence, and the downstream assembly keeps the
// same vertex encounter order whatever the path.
static Bool PairLess(const Indices & first,
                     const Indices & second)
{
  if (first[1] != second[1])
    return first[1] < second[1];
  return first[0] < second[0];
}

// Candidate (i, j) pairs with overlapping bounding boxes, as Indices of
// size 2. Exact filter: only truly disjoint pairs are skipped, so the
// downstream exact kernel sees the same non-empty pairs as the dense loop.
// Pieces spanning many cells are paired globally to bound grid insertions.
static Collection<Indices> ComputeCandidatePairs(const Collection<Sample> & pieces1,
                                                 const Collection<Sample> & pieces2)
{
  Collection<Indices> pairs(0);
  const UnsignedInteger n1 = pieces1.getSize();
  const UnsignedInteger n2 = pieces2.getSize();
  if (!n1 || !n2)
    return pairs;
  const UnsignedInteger dimension = pieces1[0].getDimension();
  if (!dimension)
  {
    for (UnsignedInteger i = 0; i < n1; ++ i)
      for (UnsignedInteger j = 0; j < n2; ++ j)
      {
        Indices pair(2);
        pair[0] = i;
        pair[1] = j;
        pairs.add(pair);
      }
    return pairs;
  }
  Sample lower1(0, dimension);
  Sample upper1(0, dimension);
  Sample lower2(0, dimension);
  Sample upper2(0, dimension);
  ComputeCloudBounds(pieces1, lower1, upper1);
  ComputeCloudBounds(pieces2, lower2, upper2);
  Point globalLower(dimension, SpecFunc::Infinity);
  Point globalUpper(dimension, -SpecFunc::Infinity);
  for (UnsignedInteger i = 0; i < n1; ++ i)
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      globalLower[k] = std::min(globalLower[k], lower1(i, k));
      globalUpper[k] = std::max(globalUpper[k], upper1(i, k));
    }
  for (UnsignedInteger j = 0; j < n2; ++ j)
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      globalLower[k] = std::min(globalLower[k], lower2(j, k));
      globalUpper[k] = std::max(globalUpper[k], upper2(j, k));
    }
  // cells per dimension for ~sqrt(n1*n2) cells total, capped for high dim
  UnsignedInteger cellsPerDim = static_cast<UnsignedInteger>(std::ceil(std::pow(1.0 * n1 * n2, 1.0 / (2 * dimension))));
  cellsPerDim = std::max(cellsPerDim, static_cast<UnsignedInteger>(1));
  // Number of cells for a given subdivision, checked against the cap *before*
  // every multiplication: cellsPerDim^dimension wraps on 64 bits for wide
  // pieces (2^64 cells at dimension 64), and a wrapped value would slip under
  // the cap and make the insertion index point outside the grid.
  UnsignedInteger totalCells = 1;
  while ((cellsPerDim > 1) && GridSizeExceedsCap(cellsPerDim, dimension, 65536, totalCells))
    cellsPerDim /= 2;
  // The loop may leave the count of a rejected, finer subdivision: in
  // dimension 64 a rejected two-cells-per-axis attempt leaves 65536, and
  // halving to one exits without refreshing it, so both sides would allocate
  // 65536 buckets for a single-cell grid. Recompute the accepted count.
  GridSizeExceedsCap(cellsPerDim, dimension, 65536, totalCells);
  Point cellSize(dimension);
  Bool finiteGrid = true;
  for (UnsignedInteger k = 0; k < dimension; ++ k)
  {
    const Scalar extent = globalUpper[k] - globalLower[k];
    if (std::isfinite(extent) && (extent > 0.0))
      cellSize[k] = extent / cellsPerDim;
    else
    {
      // Degenerate axis (every piece shares the coordinate): unit cell.
      cellSize[k] = 1.0;
      // A non-finite extent has no usable grid index: the normalized
      // coordinate below would be inf / inf = NaN, and casting a NaN to
      // UnsignedInteger is undefined behaviour.
      finiteGrid = finiteGrid && std::isfinite(extent);
    }
    if (!(std::isfinite(cellSize[k]) && (cellSize[k] > 0.0)))
      finiteGrid = false;
  }
  if (!finiteGrid)
  {
    // The grid is only an accelerator: fall back to the dense enumeration,
    // exactly as the small-product path, instead of computing an undefined
    // index from an overflowed extent or an underflowed cell width.
    for (UnsignedInteger i = 0; i < n1; ++ i)
      for (UnsignedInteger j = 0; j < n2; ++ j)
      {
        Indices pair(2);
        pair[0] = i;
        pair[1] = j;
        pairs.add(pair);
      }
    return pairs;
  }
  std::vector<UnsignedInteger> strides(dimension, 1);
  for (UnsignedInteger k = 1; k < dimension; ++ k)
    strides[k] = strides[k - 1] * cellsPerDim;
  // One entry list per side and per cell: the scan below then visits only the
  // cross-side pairs of a cell instead of testing every same-side pair first.
  std::vector< std::vector<UnsignedInteger> > grid1(totalCells);
  std::vector< std::vector<UnsignedInteger> > grid2(totalCells);
  std::vector<UnsignedInteger> global1(0);
  std::vector<UnsignedInteger> global2(0);
  // First and last cell spanned by each gridded piece, used to emit a pair
  // from its lowest common cell only.
  std::vector<UnsignedInteger> first1(n1 * dimension, 0);
  std::vector<UnsignedInteger> last1(n1 * dimension, 0);
  std::vector<UnsignedInteger> first2(n2 * dimension, 0);
  std::vector<UnsignedInteger> last2(n2 * dimension, 0);
  InsertGridPieces(lower1, upper1, dimension, cellsPerDim, globalLower, cellSize,
                   strides, grid1, first1, last1, global1);
  InsertGridPieces(lower2, upper2, dimension, cellsPerDim, globalLower, cellSize,
                   strides, grid2, first2, last2, global2);
  std::vector<Bool> isGlobal1(n1, false);
  for (UnsignedInteger g = 0; g < global1.size(); ++ g)
    isGlobal1[global1[g]] = true;

  // Emit each candidate pair exactly once, directly, without accumulating a
  // global key list: a piece spanning several cells is paired once from the
  // componentwise lowest cell it shares with the other piece.  The cell index
  // grows with every coordinate, so that lowest cell is the minimum of the two
  // spanned ranges, and no pair can be emitted from a higher cell.
  for (UnsignedInteger cell = 0; cell < totalCells; ++ cell)
  {
    const std::vector<UnsignedInteger> & content1 = grid1[cell];
    const std::vector<UnsignedInteger> & content2 = grid2[cell];
    for (UnsignedInteger a = 0; a < content1.size(); ++ a)
    {
      const UnsignedInteger i = content1[a];
      for (UnsignedInteger b = 0; b < content2.size(); ++ b)
      {
        const UnsignedInteger j = content2[b];
        // exact overlap re-test: sharing a cell is not sufficient
        Bool overlap = true;
        for (UnsignedInteger k = 0; k < dimension; ++ k)
          if ((upper1(i, k) < lower2(j, k)) || (upper2(j, k) < lower1(i, k)))
          {
            overlap = false;
            break;
          }
        if (!overlap)
          continue;
        UnsignedInteger lowestCell = 0;
        for (UnsignedInteger k = 0; k < dimension; ++ k)
          lowestCell += std::max(first1[i * dimension + k], first2[j * dimension + k]) * strides[k];
        if (lowestCell != cell)
          continue;
        Indices pair(2);
        pair[0] = i;
        pair[1] = j;
        pairs.add(pair);
      }
    }
  }
  // Pieces spanning too many cells are paired with the whole other side. The
  // first loop covers every right-hand piece, including another global one:
  // neither global piece can be seen by the cell scan, so a global/global
  // pair would otherwise never be emitted. The second loop excludes the
  // left-hand global pieces, so each pair is emitted exactly once.
  for (UnsignedInteger g = 0; g < global1.size(); ++ g)
    for (UnsignedInteger j = 0; j < n2; ++ j)
    {
      Indices pair(2);
      pair[0] = global1[g];
      pair[1] = j;
      pairs.add(pair);
    }
  for (UnsignedInteger g = 0; g < global2.size(); ++ g)
    for (UnsignedInteger i = 0; i < n1; ++ i)
    {
      if (isGlobal1[i])
        continue;
      Indices pair(2);
      pair[0] = i;
      pair[1] = global2[g];
      pairs.add(pair);
    }
  // Restore the (first, second) order of the former key list, so the kernel
  // and the downstream assembly see the same sequence as the dense path.
  std::sort(pairs.begin(), pairs.end(), PairLess);
  return pairs;
}

struct IntersectionMesherConvexSamplePolicy
{
  const IntersectionMesher & intersectionMesher_;
  const Collection<Sample> & input1_;
  const Collection<Sample> & input2_;
  UnsignedInteger done_;
  Collection<Sample> & output_;
  UnsignedInteger stride_;

  IntersectionMesherConvexSamplePolicy(const IntersectionMesher & intersectionMesher,
                                      const Collection<Sample> & input1,
                                      const Collection<Sample> & input2,
                                      const UnsignedInteger done,
                                      Collection<Sample> & output)
    : intersectionMesher_(intersectionMesher)
    , input1_(input1)
    , input2_(input2)
    , done_(done)
    , output_(output)
    , stride_(input1.getSize())
  {}

  inline void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r) const
  {
    for (UnsignedInteger n = r.begin(); n != r.end(); ++n)
    {
      const UnsignedInteger i = (n + done_) % stride_;
      const UnsignedInteger j = (n + done_) / stride_;
      output_[n] = intersectionMesher_.buildConvexSample({input1_[i], input2_[j]});
    }
  }
};

// Check that vertices span the full ambient dimension, to prune
// lower-dimensional (shared face/edge) pairwise intersections
static Bool isFullDimensional(const Sample & s)
{
  const UnsignedInteger dim = s.getDimension();
  const UnsignedInteger n = s.getSize();
  if (!dim || n <= dim)
    return false;
  const Point eig(s.computeCovariance().computeEigenValues());
  Scalar mx = eig[0];
  Scalar mn = eig[0];
  for (UnsignedInteger i = 1; i < eig.getSize(); ++ i)
  {
    mx = std::max(mx, eig[i]);
    mn = std::min(mn, eig[i]);
  }
  if (!(mx > 0.0))
    return false;
  return !(mn < SpecFunc::Precision * mx);
}

struct IntersectionMesherIndexedPolicy
{
  const IntersectionMesher & intersectionMesher_;
  const Collection<Sample> & input1_;
  const Collection<Sample> & input2_;
  const Collection<Indices> & pairs_;
  Collection<Sample> & output_;

  IntersectionMesherIndexedPolicy(const IntersectionMesher & intersectionMesher,
                                  const Collection<Sample> & input1,
                                  const Collection<Sample> & input2,
                                  const Collection<Indices> & pairs,
                                  Collection<Sample> & output)
    : intersectionMesher_(intersectionMesher)
    , input1_(input1)
    , input2_(input2)
    , pairs_(pairs)
    , output_(output)
  {}

  inline void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r) const
  {
    for (UnsignedInteger n = r.begin(); n != r.end(); ++n)
      output_[n] = intersectionMesher_.buildConvexSample({input1_[pairs_[n][0]], input2_[pairs_[n][1]]});
  }
};

// Pairwise intersection of two convex-piece lists: dense blocked loop for
// small products, AABB-grid candidate pairs above the GridThreshold.
// Returns the non-empty intersections.
static Collection<Sample> IntersectPieceLists(const IntersectionMesher & mesher,
                                              const Collection<Sample> & pieces1,
                                              const Collection<Sample> & pieces2)
{
  Collection<Sample> result(0);
  // drop empty clouds (union members contributing nothing); an emptied list
  // empties the pairwise product
  Collection<Sample> dense1(0);
  for (UnsignedInteger i = 0; i < pieces1.getSize(); ++ i)
    if (pieces1[i].getSize())
      dense1.add(pieces1[i]);
  Collection<Sample> dense2(0);
  for (UnsignedInteger j = 0; j < pieces2.getSize(); ++ j)
    if (pieces2[j].getSize())
      dense2.add(pieces2[j]);
  if (!dense1.getSize() || !dense2.getSize())
    return result;
  // Validate the dimensions before the grid can filter a mismatched pair out:
  // the dense path rejects the pair in buildConvexSample, while the grid
  // compares only the axes of the first piece and would silently drop it,
  // returning an empty mesh instead of the dimension error.
  const UnsignedInteger dimension = dense1[0].getDimension();
  for (UnsignedInteger i = 0; i < dense1.getSize(); ++ i)
    if (dense1[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "IntersectionMesher expected vertices of same dimension";
  for (UnsignedInteger j = 0; j < dense2.getSize(); ++ j)
    if (dense2[j].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "IntersectionMesher expected vertices of same dimension";
  const Collection<Sample> & kept1 = dense1;
  const Collection<Sample> & kept2 = dense2;
  const UnsignedInteger toDoSize = kept1.getSize() * kept2.getSize();
  const UnsignedInteger blockSize = GetUIntKey("IntersectionMesher-BlockSize", 1 << 16);
  // A zero block makes the loops below advance by zero and never terminate.
  if (blockSize == 0)
    throw InvalidArgumentException(HERE) << "The IntersectionMesher-BlockSize resource must be strictly positive";
  const UnsignedInteger gridThreshold = GetUIntKey("IntersectionMesher-GridThreshold", 1 << 10);
  if (toDoSize > gridThreshold)
  {
    const Collection<Indices> pairs(ComputeCandidatePairs(kept1, kept2));
    const UnsignedInteger pairsSize = pairs.getSize();
    LOGDEBUG(OSS() << "Grid filter: " << toDoSize << " pairs -> " << pairsSize << " candidates");
    Collection<Sample> resultChunk(pairsSize);
    for (UnsignedInteger done = 0; done < pairsSize; done += blockSize)
    {
      const UnsignedInteger actualBlockSize = std::min(blockSize, pairsSize - done);
      const IntersectionMesherIndexedPolicy policy(mesher, kept1, kept2, pairs, resultChunk);
      TBBImplementation::ParallelFor(done, done + actualBlockSize, policy);
      // prune empty intersections
      for (UnsignedInteger i0 = done; i0 < done + actualBlockSize; ++ i0)
        if (resultChunk[i0].getSize())
          result.add(resultChunk[i0]);
    }
    return result;
  }
  Collection<Sample> denseChunk(blockSize);
  for (UnsignedInteger done = 0; done < toDoSize; done += blockSize)
  {
    const UnsignedInteger actualBlockSize = std::min(blockSize, toDoSize - done);
    const IntersectionMesherConvexSamplePolicy policy(mesher, kept1, kept2, done, denseChunk);
    TBBImplementation::ParallelFor(0, actualBlockSize, policy);
    // prune empty intersections
    for (UnsignedInteger i0 = 0; i0 < actualBlockSize; ++ i0)
      if (denseChunk[i0].getSize())
        result.add(denseChunk[i0]);
  }
  return result;
}

Mesh IntersectionMesher::build(const Collection<Mesh> & coll) const
{
  const UnsignedInteger size = coll.getSize();
  if (size == 0)
    return Mesh(Sample(0, 0));
  else if (size == 1)
    return coll[0];

  // build decomposition of first mesh. Convex inputs are kept whole (one
  // convex piece) instead of split into simplices: fewer pairs downstream.
  ConvexDecompositionMesher convexDecompositionMesher;
  convexDecompositionMesher.setUseSimplicesDecomposition(useSimplicesDecomposition_);
#if 0
  LOGTRACE(OSS() << "Build decomposition of mesh 0");
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
#endif
  Collection<Sample> unionCurrent;
  if (coll[0].getSimplicesNumber() && (coll[0].isConvex() || ConvexDecompositionMesher::IsConvex(coll[0])))
    unionCurrent.add(ReduceConvexCloud(coll[0].getVertices()));
  else
  {
    const Collection<Mesh> baseDecomposition0(convexDecompositionMesher.build(coll[0]));
    const UnsignedInteger baseDecompositionSize0 = baseDecomposition0.getSize();
    for (UnsignedInteger j = 0; j < baseDecompositionSize0; ++ j)
      unionCurrent.add(baseDecomposition0[j].getVertices());
  }
#if 0
  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const Scalar timeDuration = std::chrono::duration<Scalar>(t1 - t0).count();
  LOGTRACE(OSS() << "Got " << baseDecompositionSize0 << " parts in t=" << timeDuration << "s");
#endif

  // for each remaining mesh i
  for (UnsignedInteger i = 1; i < size; ++i)
  {
    // build decomposition
#if 0
    LOGTRACE(OSS() << "Build decomposition of mesh " << i);
    t0 = std::chrono::steady_clock::now();
#endif
    Collection<Sample> unionNext;
    if (coll[i].getSimplicesNumber() && (coll[i].isConvex() || ConvexDecompositionMesher::IsConvex(coll[i])))
      unionNext.add(ReduceConvexCloud(coll[i].getVertices()));
    else
    {
      const Collection<Mesh> baseDecomposition(convexDecompositionMesher.build(coll[i]));
      const UnsignedInteger baseDecompositionSize = baseDecomposition.getSize();
      //LOGTRACE(OSS() << "Got " << baseDecompositionSize << " parts");
      for (UnsignedInteger j = 0; j < baseDecompositionSize; ++ j)
        unionNext.add(baseDecomposition[j].getVertices());
    }
#if 0
    t1 = std::chrono::steady_clock::now();
    timeDuration = std::chrono::duration<Scalar>(t1 - t0).count();
    LOGTRACE(OSS() << "Got " << baseDecompositionSize << " parts in t=" << timeDuration << "s");
    t0 = std::chrono::steady_clock::now();
#endif
    // loop over intersections (dense or AABB-grid candidates)
    const Collection<Sample> result(IntersectPieceLists(*this, unionCurrent, unionNext));
#if 0
    t1 = std::chrono::steady_clock::now();
    timeDuration = std::chrono::duration<Scalar>(t1 - t0).count();
    LOGTRACE(OSS() << "Done, t=" << timeDuration << "s");
#endif
    // early exit if there are no non-empty intersections at this stage
    unionCurrent = result;
    if (!unionCurrent.getSize())
      return Mesh(Sample(0, coll[i].getDimension()));
  } // for mesh i

  // assemble the surviving convex pieces (single piece: hull+volume mesher)
  return AssembleConvexPieces(unionCurrent, coll[0].getDimension());
}

Mesh IntersectionMesher::buildWithConvexParts(const Mesh & mesh, const SampleCollection & convexPieces) const
{
  ConvexDecompositionMesher convexDecompositionMesher;
  convexDecompositionMesher.setUseSimplicesDecomposition(useSimplicesDecomposition_);
  Collection<Sample> unionCurrent;
  const Collection<Mesh> baseDecomposition0(convexDecompositionMesher.build(mesh));
  for (UnsignedInteger j = 0; j < baseDecomposition0.getSize(); ++ j)
    unionCurrent.add(baseDecomposition0[j].getVertices());

  const Collection<Sample> result(IntersectPieceLists(*this, unionCurrent, convexPieces));
  return AssembleConvexPieces(result, mesh.getDimension());
}

#ifdef OPENTURNS_HAVE_CDDLIB
String cdd_error_to_string(const dd_ErrorType err)
{
  switch (err)
  {
    case dd_DimensionTooLarge:
      return "Dimension too large";
    case dd_ImproperInputFormat:
      return "Improper input format";
    case dd_NegativeMatrixSize:
      return "Negative matrix size";
    case dd_EmptyVrepresentation:
      return "Empty V-representation";
    case dd_EmptyHrepresentation:
      return "Empty H-representation";
    case dd_EmptyRepresentation:
      return "Empty representation";
    case dd_IFileNotFound:
      return "Input file not found";
    case dd_OFileNotOpen:
      return "Output file not open";
    case dd_NoLPObjective:
      return "No LP objective specified";
    case dd_NoRealNumberSupport:
      return "No real number support (library built without GMP?)";
    case dd_NotAvailForH:
      return "Operation not available for H-representation";
    case dd_NotAvailForV:
      return "Operation not available for V-representation";
    case dd_CannotHandleLinearity:
      return "Cannot handle linearity in this context";
    case dd_RowIndexOutOfRange:
      return "Row index out of range";
    case dd_ColIndexOutOfRange:
      return "Column index out of range";
    case dd_LPCycling:
      return "LP cycling detected";
    case dd_NumericallyInconsistent:
      return "Numerical inconsistency detected";
    case dd_NoError:
      return "No error";
    default:
        return "Unknown cddlib error";
  }
}
#endif


// Assemble convex pieces into a mesh: single piece via hull+volume mesher
// (few tetrahedra), several via per-piece Delaunay plus union
// One-dimensional assembly: a convex piece is a segment, which the volume
// meshers reject at their intrinsic-dimension check.  The pieces of a union
// are disjoint intervals, but overlapping or coincident inputs merge into a
// single segment so the union is not counted twice.
static Mesh AssembleSegments(const Collection<Sample> & pieces)
{
  std::vector< std::pair<Scalar, Scalar> > intervals;
  for (UnsignedInteger i = 0; i < pieces.getSize(); ++ i)
  {
    if (!pieces[i].getSize())
      continue;
    const Scalar lower = pieces[i].getMin()[0];
    const Scalar upper = pieces[i].getMax()[0];
    if (upper > lower)
      intervals.push_back(std::make_pair(lower, upper));
  }
  if (intervals.empty())
    return Mesh(Sample(0, 1));
  std::sort(intervals.begin(), intervals.end());
  std::vector< std::pair<Scalar, Scalar> > merged;
  Scalar mergedLower = intervals[0].first;
  Scalar mergedUpper = intervals[0].second;
  for (std::size_t i = 1; i < intervals.size(); ++ i)
  {
    // `<=` merges touching intervals, as their common endpoint carries no
    // length.
    if (intervals[i].first <= mergedUpper)
    {
      mergedUpper = std::max(mergedUpper, intervals[i].second);
      continue;
    }
    merged.push_back(std::make_pair(mergedLower, mergedUpper));
    mergedLower = intervals[i].first;
    mergedUpper = intervals[i].second;
  }
  merged.push_back(std::make_pair(mergedLower, mergedUpper));
  const UnsignedInteger segmentCount = merged.size();
  Sample vertices(2 * segmentCount, 1);
  IndicesCollection simplices(segmentCount, 2);
  for (UnsignedInteger i = 0; i < segmentCount; ++ i)
  {
    vertices(2 * i, 0) = merged[i].first;
    vertices(2 * i + 1, 0) = merged[i].second;
    simplices(i, 0) = 2 * i;
    simplices(i, 1) = 2 * i + 1;
  }
  return Mesh(vertices, simplices);
}

static Mesh AssembleConvexPieces(const Collection<Sample> & pieces,
                                 const UnsignedInteger dimension)
{
  if (!pieces.getSize())
    return Mesh(Sample(0, dimension));
  if (dimension == 1)
    return AssembleSegments(pieces);
  if (pieces.getSize() == 1)
    return VolumeMesher().build(ConvexHullMesher().build(pieces[0]));
  CloudMesher cloudMesher;
  Collection<Mesh> collMesh(pieces.getSize());
  for (UnsignedInteger i = 0; i < pieces.getSize(); ++ i)
    collMesh[i] = cloudMesher.build(pieces[i]);
  return UnionMesher().build(collMesh);
}

Mesh IntersectionMesher::buildConvex(const Collection<Mesh> & coll) const
{
  const UnsignedInteger size = coll.getSize();
  if (size == 0)
    return Mesh(Sample(0, 0));
  else if (size == 1)
    return coll[0];
  // pieces per mesh (union semantics within a mesh), folded pairwise across
  // meshes: split pieces are disjuncts and must flow through the cartesian
  // product plus union, never through a conjunctive tree/mono reduction.
  // An empty piece list (empty mesh) empties the whole intersection.
  const UnsignedInteger dimension = coll[0].getDimension();
  const Sample firstPiece(ReduceConvexCloud(coll[0].getVertices()));
  Collection<Sample> current(0);
  if (firstPiece.getSize())
    current.add(firstPiece);
  if (!current.getSize())
    return Mesh(Sample(0, dimension));
  for (UnsignedInteger i = 1; i < size; ++ i)
  {
    const Sample nextPiece(ReduceConvexCloud(coll[i].getVertices()));
    Collection<Sample> next(0);
    if (nextPiece.getSize())
      next.add(nextPiece);
    if (!next.getSize())
      return Mesh(Sample(0, dimension));
    current = IntersectPieceLists(*this, current, next);
    if (!current.getSize())
    {
      // The pairwise kernel drops an intersection whose vertices do not span
      // the ambient dimension. That is a conditioning test, not a proof of
      // emptiness: an ill-conditioned intermediate can be clipped to a
      // well-conditioned set by a later input. Re-enumerate every convex
      // input in one pass and let the final dimensionality filter decide.
      SampleCollection allPieces(0);
      for (UnsignedInteger k = 0; k < size; ++ k)
      {
        const Sample reduced(ReduceConvexCloud(coll[k].getVertices()));
        if (!reduced.getSize())
          return Mesh(Sample(0, dimension));
        allPieces.add(reduced);
      }
      const Sample total(buildConvexSample(allPieces));
      Collection<Sample> totalPieces(0);
      if (total.getSize())
        totalPieces.add(total);
      return AssembleConvexPieces(totalPieces, dimension);
    }
  }
  return AssembleConvexPieces(current, dimension);
}


Sample IntersectionMesher::buildConvexSample(const Collection<Sample> & coll) const
{
  const UnsignedInteger size = coll.getSize();
  if (size == 0)
    return Sample(0, 0);
  else if (size == 1)
    return coll[0];

  const UnsignedInteger dimension = coll[0].getDimension();
  for (UnsignedInteger i = 1; i < size; ++ i)
    if (coll[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "IntersectionMesher expected vertices of same dimension";

  // An empty conjunct empties the intersection, and the bounds of an empty
  // cloud are undefined: return before evaluating them.
  for (UnsignedInteger i = 0; i < size; ++ i)
    if (coll[i].getSize() == 0)
      return Sample(0, dimension);

  Sample result(0, dimension);
  Point lower1(dimension, -SpecFunc::Infinity);
  Point upper1(dimension, SpecFunc::Infinity);

  // bbox pruning
  Indices remainingIndices;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    const Sample vertices1(coll[i]);
    const Point min1(vertices1.getMin());
    const Point max1(vertices1.getMax());
    Bool pruned = false;
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      pruned = std::max(lower1[k], min1[k]) >= std::min(upper1[k], max1[k]);
      if (pruned)
        break;
    }
    // A pruned input is disjoint from (or only touching) the running box,
    // hence from the running intersection: the total intersection is empty
    // (as a volume; boundary-only contacts carry no d-volume to mesh).
    // Returning now also avoids enumerating the survivors, which would
    // wrongly produce their non-empty intersection.
    if (pruned)
      return Sample(0, dimension);
    for (UnsignedInteger k = 0; k < dimension; ++ k)
    {
      lower1[k] = std::max(lower1[k], min1[k]);
      upper1[k] = std::min(upper1[k], max1[k]);
    }
    remainingIndices.add(i);
  }

  const UnsignedInteger remainingSize = remainingIndices.getSize();
  if (remainingSize == 1)
    return result;
  // Conservative exact-disjointness filter: pairwise separating directions
  // skip the exact enumeration for well-separated clouds (never prunes
  // wrongly; unproven pairs fall through). Runs on bbox survivors only.
  for (UnsignedInteger a = 0; a < remainingSize; ++ a)
    for (UnsignedInteger b = a + 1; b < remainingSize; ++ b)
      if (FindSeparatingDirection(coll[remainingIndices[a]], coll[remainingIndices[b]]))
        return Sample(0, dimension);

#ifdef OPENTURNS_HAVE_CDDLIB

  // initialize cddlib
  dd_ErrorType err = dd_NoError;

  // allocate H-representation of intersection
  dd_MatrixPtr intersectionH = dd_CreateMatrix(0, dimension + 1);
  dd_SetMatrixRepresentationType(intersectionH, dd_Inequality);

  // for each convex
  for (UnsignedInteger i = 0; i < remainingSize; ++ i)
  {
    const Sample vertices1(coll[remainingIndices[i]]);
    const UnsignedInteger nv1 = vertices1.getSize();

    // allocate V-representation
    dd_MatrixPtr m1 = dd_CreateMatrix(nv1, dimension + 1);
    dd_SetMatrixRepresentationType(m1, dd_Generator);
    for (UnsignedInteger i1 = 0; i1 < nv1; ++ i1)
    {
      // homogeneous coordinate
      dd_set_d(m1->matrix[i1][0], 1.0);
      for (UnsignedInteger k = 0; k < dimension; ++ k)
      {
        dd_set_d(m1->matrix[i1][k + 1], vertices1(i1, k));
      }
    }

    dd_PolyhedraPtr p1 = dd_DDMatrix2Poly(m1, &err);
    if (err != dd_NoError)
      throw InternalException(HERE) << "dd_DDMatrix2Poly failed for mesh 1: " << cdd_error_to_string(err);

    // Convert V-representation to H-representation (inequalities)
    dd_MatrixPtr h1 = dd_CopyInequalities(p1);

    // Combine inequalities
    dd_MatrixAppendTo(&intersectionH, h1);

    // free memory
    dd_FreeMatrix(m1);
    dd_FreePolyhedra(p1);
    dd_FreeMatrix(h1);

  } // i loop

  // Convert intersection back to V-representation
  dd_PolyhedraPtr intersectionV = dd_DDMatrix2Poly(intersectionH, &err);
  if (err != dd_NoError)
    throw InternalException(HERE) << "dd_DDMatrix2Poly failed for intersection: " << cdd_error_to_string(err);
  dd_FreeMatrix(intersectionH);

  // retrieve vertices
  dd_MatrixPtr gen = dd_CopyGenerators(intersectionV);
  dd_FreePolyhedra(intersectionV);
  const UnsignedInteger intersectionVerticesNumber = gen->rowsize; // empty intersection if zero
  if (intersectionVerticesNumber >= (dimension + 1))
  {
    // retrieve vertices
    for (UnsignedInteger i = 0; i < intersectionVerticesNumber; ++i)
    {
      // First entry = 1 -> point, 0 -> ray
      if (dd_get_d(gen->matrix[i][0]) != 1.0)
        throw InternalException(HERE) << "assumed only points, no rays";

      Point vertex(dimension);
      for (UnsignedInteger j = 0; j < dimension; ++ j)
        vertex[j] = dd_get_d(gen->matrix[i][j + 1]);
      result.add(vertex);
    }
  }
  dd_FreeMatrix(gen);

  // Only full-dimensional intersections are usable for volume meshing:
  // shared faces/edges of adjacent decomposition pieces yield coplanar
  // vertex sets which would mesh into degenerate simplices and produce
  // mixed-dimension meshes rejected by Mesh::getIntrinsicDimension.
  if (result.getSize() && !isFullDimensional(result))
    return Sample(0, dimension);
  return result;
#else
  throw NotYetImplementedException(HERE) << "No cddlib support";
#endif
}


// Binary-tree pairwise reduction of convex pieces: pairs intersect in
// parallel per level, odd piece carried over, empties pruned per level
// with early exit. Each enumeration stays small while intermediates
// shrink, unlike the monolithic single enumeration of buildConvexSample.
Sample IntersectionMesher::buildConvexTree(const SampleCollection & coll) const
{
  const UnsignedInteger dimension = coll.getSize() ? coll[0].getDimension() : 0;
  // NB: inputs are conjuncts (all intersected); only same-polytope hull
  // reduction applies here, never splitting (split pieces are disjuncts)
  Collection<Sample> current(0);
  for (UnsignedInteger i = 0; i < coll.getSize(); ++ i)
  {
    // An empty conjunct empties the whole intersection: return it explicitly
    // instead of silently intersecting the remaining inputs.
    if (coll[i].getSize() == 0)
      return Sample(0, dimension);
    const Sample reduced(ReduceConvexCloud(coll[i]));
    if (reduced.getSize() == 0)
      return Sample(0, dimension);
    current.add(reduced);
  }
  if (current.getSize() < 2)
    return current.getSize() ? current[0] : Sample(0, dimension);
  while (current.getSize() > 1)
  {
    const UnsignedInteger pairsNumber = current.getSize() / 2;
    const UnsignedInteger oddNumber = current.getSize() % 2;
    Collection<Sample> next(pairsNumber + oddNumber);
    const IntersectionMesherConvexTreePolicy policy(*this, current, next);
    TBBImplementation::ParallelFor(0, pairsNumber, policy);
    if (oddNumber)
      next[pairsNumber] = current[current.getSize() - 1];
    current.resize(0);
    for (UnsignedInteger i = 0; i < next.getSize(); ++ i)
    {
      // Same invariant per level: one empty pair intersection empties the
      // conjunction, so it cannot be pruned like an empty disjunct. A pair
      // result can also be dropped for ill-conditioning rather than for
      // emptiness, so on an empty pair one enumeration over the full
      // conjunctive list decides, as in buildConvex.
      if (next[i].getSize() == 0)
        return buildConvexSample(coll);
      current.add(next[i]);
    }
  }
  return current[0];
}

// True when an interval intersection has no positive extent in some
// bounded direction (touching boxes carry zero volume and are treated as
// empty, consistently with the convex-kernel bounding-box pruning).
static Bool IsIntervalIntersectionEmpty(const Interval & interval)
{
  const UnsignedInteger dimension = interval.getDimension();
  const Point lower(interval.getLowerBound());
  const Point upper(interval.getUpperBound());
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    if (finiteLower[k] && finiteUpper[k] && !(lower[k] < upper[k]))
      return true;
  return false;
}

// Reorder the axes of an interval: new axis k is old axis permutation[k].
static Interval ReorderInterval(const Interval & interval,
                                const Indices & permutation)
{
  const UnsignedInteger dimension = interval.getDimension();
  const Point lower(interval.getLowerBound());
  const Point upper(interval.getUpperBound());
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  Point reorderedLower(dimension);
  Point reorderedUpper(dimension);
  Interval::BoolCollection reorderedFiniteLower(dimension);
  Interval::BoolCollection reorderedFiniteUpper(dimension);
  for (UnsignedInteger k = 0; k < dimension; ++ k)
  {
    const UnsignedInteger j = permutation[k];
    reorderedLower[k] = lower[j];
    reorderedUpper[k] = upper[j];
    reorderedFiniteLower[k] = finiteLower[j];
    reorderedFiniteUpper[k] = finiteUpper[j];
  }
  return Interval(reorderedLower, reorderedUpper,
                  reorderedFiniteLower, reorderedFiniteUpper);
}

// Cylinder factorization applies when all cylinders share the same injection
// coordinate set (possibly in a different order). The canonical injection is
// sorted; the returned permutation maps canonical axes to a cylinder's axes.
static Bool FindCommonInjection(const Collection<Cylinder> & coll,
                                Indices & canonicalInjection)
{
  canonicalInjection = Indices();
  if (!coll.getSize())
    return true;
  canonicalInjection = coll[0].getInjection();
  std::sort(canonicalInjection.begin(), canonicalInjection.end());
  const UnsignedInteger extensionDimension = canonicalInjection.getSize();
  for (UnsignedInteger i = 1; i < coll.getSize(); ++ i)
  {
    const Indices injection(coll[i].getInjection());
    if (injection.getSize() != extensionDimension)
      return false;
    Indices sortedInjection(injection);
    std::sort(sortedInjection.begin(), sortedInjection.end());
    for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
      if (sortedInjection[k] != canonicalInjection[k])
        return false;
  }
  return true;
}

static Indices InjectionPermutation(const Indices & injection,
                                    const Indices & canonicalInjection)
{
  const UnsignedInteger extensionDimension = canonicalInjection.getSize();
  Indices permutation(extensionDimension);
  for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
  {
    UnsignedInteger found = extensionDimension;
    for (UnsignedInteger j = 0; j < extensionDimension; ++ j)
      if (injection[j] == canonicalInjection[k])
      {
        found = j;
        break;
      }
    if (found == extensionDimension)
      throw InvalidArgumentException(HERE) << "Injection is not compatible with the common injection";
    permutation[k] = found;
  }
  return permutation;
}

// Embed the Cartesian product of a base vertex cloud with the corners of an
// extension box into the cylinder ambient space. Only the box corners are
// needed for a convex hull: interior grid points are convex combinations of
// them, so the full tensor-product grid is never materialized.
static Sample CombineBaseAndCorners(const Sample & baseVertices,
                                    const Interval & extension,
                                    const Indices & injection)
{
  const UnsignedInteger baseDimension = baseVertices.getDimension();
  const UnsignedInteger extensionDimension = extension.getDimension();
  const UnsignedInteger dimension = baseDimension + extensionDimension;
  if ((injection.getSize() != extensionDimension) || !injection.check(dimension))
    throw InvalidArgumentException(HERE) << "Injection is not compatible with base and extension dimensions";
  const Indices complement(injection.complement(dimension));
  const Point lower(extension.getLowerBound());
  const Point upper(extension.getUpperBound());
  const Interval::BoolCollection finiteLower(extension.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(extension.getFiniteUpperBound());
  for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
    if (!finiteLower[k] || !finiteUpper[k])
      throw InvalidArgumentException(HERE) << "Cylinder extension must be bounded";
  UnsignedInteger cornerCount = 1;
  for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
  {
    if (cornerCount > std::numeric_limits<UnsignedInteger>::max() / 2)
      throw InvalidArgumentException(HERE) << "Cylinder extension dimension is too large";
    cornerCount *= 2;
  }
  Sample result(0, dimension);
  for (UnsignedInteger i = 0; i < baseVertices.getSize(); ++ i)
    for (UnsignedInteger mask = 0; mask < cornerCount; ++ mask)
    {
      Point point(dimension);
      for (UnsignedInteger j = 0; j < baseDimension; ++ j)
        point[complement[j]] = baseVertices(i, j);
      for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
        point[injection[k]] = ((mask >> k) & 1u) ? upper[k] : lower[k];
      result.add(point);
    }
  return result;
}

// Intersect a collection of full-dimensional base meshes (union semantics
// within a mesh, conjunction across meshes), returning convex pieces in the
// base dimension. This is the cylinder algorithm applied in the lower
// dimension b instead of the ambient dimension b+e.
static Collection<Sample> IntersectBodies(const IntersectionMesher & mesher,
                                          const Collection<Mesh> & bodies,
                                          const Bool useSimplicesDecomposition)
{
  const UnsignedInteger size = bodies.getSize();
  if (!size)
    return Collection<Sample>(0);
  Collection<Sample> unionCurrent;
  Indices nonConvex;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    if (bodies[i].getSimplicesNumber() && (bodies[i].isConvex() || ConvexDecompositionMesher::IsConvex(bodies[i])))
      unionCurrent.add(ReduceConvexCloud(bodies[i].getVertices()));
    else
      nonConvex.add(i);
  }
  if (unionCurrent.getSize() > 1)
  {
    const Sample convexIntersection(mesher.buildConvexSample(unionCurrent));
    if (!convexIntersection.getSize())
      return Collection<Sample>(0);
    unionCurrent = {convexIntersection};
  }

  ConvexDecompositionMesher convexDecompositionMesher;
  convexDecompositionMesher.setUseSimplicesDecomposition(useSimplicesDecomposition);
  const UnsignedInteger nonConvexSize = nonConvex.getSize();
  UnsignedInteger startNonConvex = 0;
  if (nonConvexSize == size)
  {
    const Collection<Mesh> baseDecomposition(convexDecompositionMesher.build(bodies[nonConvex[0]]));
    for (UnsignedInteger j = 0; j < baseDecomposition.getSize(); ++ j)
      if (baseDecomposition[j].getSimplicesNumber())
        unionCurrent.add(baseDecomposition[j].getVertices());
    startNonConvex = 1;
  }

  for (UnsignedInteger i = startNonConvex; i < nonConvexSize; ++ i)
  {
    Collection<Sample> unionNext;
    const Collection<Mesh> baseDecomposition(convexDecompositionMesher.build(bodies[nonConvex[i]]));
    for (UnsignedInteger j = 0; j < baseDecomposition.getSize(); ++ j)
      if (baseDecomposition[j].getSimplicesNumber())
        unionNext.add(baseDecomposition[j].getVertices());
    unionCurrent = IntersectPieceLists(mesher, unionCurrent, unionNext);
    if (!unionCurrent.getSize())
      return Collection<Sample>(0);
  }
  return unionCurrent;
}

struct PrismVertex
{
  UnsignedInteger baseVertex = 0;
  uint64_t gridIndex = 0;
};

struct PrismVertexKey
{
  UnsignedInteger baseVertex;
  uint64_t gridIndex;

  Bool operator==(const PrismVertexKey & other) const
  {
    return (baseVertex == other.baseVertex) && (gridIndex == other.gridIndex);
  }
};

struct PrismVertexKeyHash
{
  std::size_t operator()(const PrismVertexKey & key) const
  {
    uint64_t h = key.gridIndex * 0x9e3779b97f4a7c15ULL;
    h ^= static_cast<uint64_t>(key.baseVertex) * 0xbf58476d1ce4e5b9ULL + (h << 6) + (h >> 2);
    return static_cast<std::size_t>(h ^ (h >> 32));
  }
};

static Bool PrismVertexLess(const PrismVertex & a, const PrismVertex & b)
{
  if (a.baseVertex != b.baseVertex)
    return a.baseVertex < b.baseVertex;
  return a.gridIndex < b.gridIndex;
}

// Lazy tensor-product meshing: given a base mesh in dimension b and an
// extension box in dimension e, triangulate every prism (base simplex times
// extension grid cell) by iterated staircase extrusion. The triangulation is
// conforming across shared base facets and extension cells because each
// simplex is ordered by a global vertex key before each extrusion. Output
// vertices are created only when a final simplex references them.
static Mesh BuildPrismMesh(const Mesh & baseMesh,
                           const Interval & extension,
                           const Indices & injection,
                           const UnsignedInteger discretization)
{
  const UnsignedInteger baseDimension = baseMesh.getDimension();
  const UnsignedInteger extensionDimension = extension.getDimension();
  const UnsignedInteger dimension = baseDimension + extensionDimension;
  if ((injection.getSize() != extensionDimension) || !injection.check(dimension))
    throw InvalidArgumentException(HERE) << "Injection is not compatible with base and extension dimensions";
  if ((extensionDimension > 0) && (discretization == 0))
    throw InvalidArgumentException(HERE) << "Cylinder discretization must be positive";
  const Indices complement(injection.complement(dimension));
  const Point lower(extension.getLowerBound());
  const Point upper(extension.getUpperBound());
  const Interval::BoolCollection finiteLower(extension.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(extension.getFiniteUpperBound());
  std::vector< std::vector<Scalar> > gridValues(extensionDimension);
  for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
  {
    if (!finiteLower[k] || !finiteUpper[k])
      throw InvalidArgumentException(HERE) << "Cylinder extension must be bounded";
    gridValues[k].resize(discretization + 1);
    for (UnsignedInteger i = 0; i <= discretization; ++ i)
      gridValues[k][i] = lower[k] + (upper[k] - lower[k]) * (1.0 * i / discretization);
  }

  // Grid strides: axis 0 is the most significant digit so gridIndex order
  // matches lexicographic order on grid coordinates.
  std::vector<uint64_t> strides(extensionDimension, 1);
  uint64_t gridVerticesPerAxis = discretization + 1;
  uint64_t totalGridVertices = 1;
  for (UnsignedInteger k = extensionDimension; k-- > 0;)
  {
    strides[k] = totalGridVertices;
    if (totalGridVertices > std::numeric_limits<uint64_t>::max() / gridVerticesPerAxis)
      throw InvalidArgumentException(HERE) << "Cylinder extension grid is too large";
    totalGridVertices *= gridVerticesPerAxis;
  }
  uint64_t totalCells = 1;
  for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
  {
    if (totalCells > std::numeric_limits<uint64_t>::max() / discretization)
      throw InvalidArgumentException(HERE) << "Cylinder extension grid is too large";
    totalCells *= discretization;
  }

  const Sample baseVertices(baseMesh.getVertices());
  const IndicesCollection baseSimplices(baseMesh.getSimplices());
  const UnsignedInteger baseSimplicesNumber = baseSimplices.getSize();
  Sample outputVertices(0, dimension);
  std::unordered_map<PrismVertexKey, UnsignedInteger, PrismVertexKeyHash> vertexMap;
  Collection<Indices> outputSimplices;

  auto getVertexIndex = [&](const UnsignedInteger baseVertex, const uint64_t gridIndex) -> UnsignedInteger
  {
    const PrismVertexKey key{baseVertex, gridIndex};
    const auto found = vertexMap.find(key);
    if (found != vertexMap.end())
      return found->second;
    Point point(dimension);
    for (UnsignedInteger j = 0; j < baseDimension; ++ j)
      point[complement[j]] = baseVertices(baseVertex, j);
    for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
    {
      const UnsignedInteger gridCoordinate = static_cast<UnsignedInteger>((gridIndex / strides[k]) % (discretization + 1));
      point[injection[k]] = gridValues[k][gridCoordinate];
    }
    const UnsignedInteger index = outputVertices.getSize();
    outputVertices.add(point);
    vertexMap.emplace(key, index);
    return index;
  };

  for (UnsignedInteger s = 0; s < baseSimplicesNumber; ++ s)
  {
    std::vector<PrismVertex> baseSimplex(baseDimension + 1);
    for (UnsignedInteger j = 0; j <= baseDimension; ++ j)
      baseSimplex[j].baseVertex = baseSimplices(s, j);
    std::vector<UnsignedInteger> cellCoordinate(extensionDimension, 0);
    for (uint64_t cellIndex = 0; cellIndex < totalCells; ++ cellIndex)
    {
      uint64_t cellGridIndex = 0;
      for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
        cellGridIndex += static_cast<uint64_t>(cellCoordinate[k]) * strides[k];
      std::vector<PrismVertex> initialSimplex(baseSimplex.size());
      for (UnsignedInteger j = 0; j < baseSimplex.size(); ++ j)
        initialSimplex[j] = PrismVertex{baseSimplex[j].baseVertex, cellGridIndex};
      std::vector< std::vector<PrismVertex> > current(1, initialSimplex);
      for (UnsignedInteger axis = 0; axis < extensionDimension; ++ axis)
      {
        std::vector< std::vector<PrismVertex> > next;
        for (auto & currentSimplex : current)
        {
          std::sort(currentSimplex.begin(), currentSimplex.end(), PrismVertexLess);
          const UnsignedInteger currentDimension = currentSimplex.size() - 1;
          for (UnsignedInteger r = 0; r <= currentDimension; ++ r)
          {
            std::vector<PrismVertex> extruded;
            extruded.reserve(currentDimension + 2);
            for (UnsignedInteger i = 0; i <= r; ++ i)
              extruded.push_back(currentSimplex[i]);
            for (UnsignedInteger i = r; i <= currentDimension; ++ i)
            {
              PrismVertex top(currentSimplex[i]);
              top.gridIndex += strides[axis];
              extruded.push_back(top);
            }
            next.push_back(std::move(extruded));
          }
        }
        current = std::move(next);
      }
      for (const auto & finalSimplex : current)
      {
        Indices simplex(dimension + 1);
        for (UnsignedInteger j = 0; j <= dimension; ++ j)
          simplex[j] = getVertexIndex(finalSimplex[j].baseVertex, finalSimplex[j].gridIndex);
        outputSimplices.add(simplex);
      }
      for (UnsignedInteger k = 0; k < extensionDimension; ++ k)
      {
        ++ cellCoordinate[k];
        if (cellCoordinate[k] < discretization)
          break;
        cellCoordinate[k] = 0;
      }
    }
  }

  Mesh result(outputVertices, IndicesCollection(outputSimplices));
  if (result.getSimplicesNumber())
    result.fixOrientation();
  result.setIsConvex(baseMesh.isConvex());
  return result;
}

// we intersect the convex cylinders in one pass first (if any) to initialize a list of unions of convexes represented as their vertices
// the main loop iterates the list of non-convex cylinders, with each cylinder is decomposed as a union of convexes
// if there were no convex cylinders at the previous step we decompose the first non-convex cylinder to initialize the list of unions
// then for each new cylinder we compute all the intersections of each convex in the current union list with each convex in its decomposition
// then the current list of unions is updated, removing the empty intersections
// the last union of convexes obtained after visiting all cylinders is returned

// Core logic for cylinder intersection, returning the convex decomposition
Collection<Sample> IntersectionMesher::buildCylinderConvex(const Collection<Cylinder> & coll) const
{
  const UnsignedInteger size = coll.getSize();
  if (size == 0)
    return Collection<Sample>(0);
  const UnsignedInteger dimension = coll[0].getDimension();
  for (UnsignedInteger i = 1; i < size; ++ i)
    if (coll[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "IntersectionMesher expected cylinders of same dimension";

  Indices canonicalInjection;
  if (FindCommonInjection(coll, canonicalInjection))
  {
    // Factorization: (B1 x E1) cap ... cap (Bn x En)
    //             = (B1 cap ... cap Bn) x (E1 cap ... cap En).
    Interval extension;
    Collection<Mesh> bases(size);
    for (UnsignedInteger i = 0; i < size; ++ i)
    {
      const Cylinder & cylinder = coll[i];
      const Indices permutation(InjectionPermutation(cylinder.getInjection(), canonicalInjection));
      const Interval reordered(ReorderInterval(cylinder.getExtension(), permutation));
      if (i == 0)
        extension = reordered;
      else
        extension = extension.intersect(reordered);
      bases[i] = cylinder.getBase();
    }
    if (IsIntervalIntersectionEmpty(extension))
      return Collection<Sample>(0);
    const Collection<Sample> basePieces(IntersectBodies(*this, bases, useSimplicesDecomposition_));
    Collection<Sample> result(0);
    for (UnsignedInteger j = 0; j < basePieces.getSize(); ++ j)
      if (basePieces[j].getSize())
        result.add(CombineBaseAndCorners(basePieces[j], extension, canonicalInjection));
    return result;
  }

  // Mixed injections: keep the general ambient-dimension convex intersection.
  // intersect all convex cylinders first
  Collection<Sample> unionCurrent;
  Indices nonConvex;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    if (coll[i].isConvex())
      unionCurrent.add(CombineBaseAndCorners(coll[i].getBase().getVertices(),
                                             coll[i].getExtension(),
                                             coll[i].getInjection()));
    else
      nonConvex.add(i);
  }
  if (unionCurrent.getSize() > 1)
  {
    const Sample convexIntersection(buildConvexSample(unionCurrent));
    if (!convexIntersection.getSize())
      return Collection<Sample>(0);
    unionCurrent = {convexIntersection};
  }

  // if there are only non-convex cylinders we must decompose the first one to initialize unionCurrent
  ConvexDecompositionMesher convexDecompositionMesher;
  convexDecompositionMesher.setUseSimplicesDecomposition(useSimplicesDecomposition_);
  const UnsignedInteger nonConvexSize = nonConvex.getSize();
  UnsignedInteger startNonConvex = 0;
  if (nonConvexSize == size)
  {
    // build decomposition of first non-convex cylinder
    const Cylinder cylinder0(coll[nonConvex[0]]);
    const Collection<Mesh> baseDecomposition(convexDecompositionMesher.build(cylinder0.getBase()));

    for (UnsignedInteger j = 0; j < baseDecomposition.getSize(); ++ j)
      if (baseDecomposition[j].getSimplicesNumber())
        unionCurrent.add(CombineBaseAndCorners(baseDecomposition[j].getVertices(),
                                               cylinder0.getExtension(),
                                               cylinder0.getInjection()));

    // start at index 1
    startNonConvex = 1;
  }

  // for each remaining (non-convex) cylinder i
  for (UnsignedInteger i = startNonConvex; i < nonConvexSize; ++ i)
  {
    // build decomposition
    Collection<Sample> unionNext;
    const Cylinder cylinderI(coll[nonConvex[i]]);
    const Collection<Mesh> baseDecomposition(convexDecompositionMesher.build(cylinderI.getBase()));
    for (UnsignedInteger j = 0; j < baseDecomposition.getSize(); ++ j)
      if (baseDecomposition[j].getSimplicesNumber())
        unionNext.add(CombineBaseAndCorners(baseDecomposition[j].getVertices(),
                                            cylinderI.getExtension(),
                                            cylinderI.getInjection()));

    // loop over intersections (dense or AABB-grid candidates)
    unionCurrent = IntersectPieceLists(*this, unionCurrent, unionNext);

    // early exit if there are no non-empty intersections at this stage
    if (!unionCurrent.getSize())
      return Collection<Sample>(0);
  } // for cylinder i

  return unionCurrent;
}

// intersect cylinders and assemble into a single mesh
Mesh IntersectionMesher::buildCylinder(const Collection<Cylinder> & coll) const
{
  const UnsignedInteger size = coll.getSize();
  if (size == 0)
    return Mesh(Sample(0, 0));
  const UnsignedInteger dimension = coll[0].getDimension();
  for (UnsignedInteger i = 1; i < size; ++ i)
    if (coll[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "IntersectionMesher expected cylinders of same dimension";

  Indices canonicalInjection;
  if (FindCommonInjection(coll, canonicalInjection))
  {
    Interval extension;
    UnsignedInteger discretization = 0;
    Collection<Mesh> bases(size);
    for (UnsignedInteger i = 0; i < size; ++ i)
    {
      const Cylinder & cylinder = coll[i];
      const Indices permutation(InjectionPermutation(cylinder.getInjection(), canonicalInjection));
      const Interval reordered(ReorderInterval(cylinder.getExtension(), permutation));
      if (i == 0)
        extension = reordered;
      else
        extension = extension.intersect(reordered);
      bases[i] = cylinder.getBase();
      discretization = std::max(discretization, cylinder.getDiscretization());
    }
    if (IsIntervalIntersectionEmpty(extension))
      return Mesh(Sample(0, dimension));
    Mesh baseMesh;
    if (size == 1)
      baseMesh = bases[0];
    else
    {
      const Collection<Sample> basePieces(IntersectBodies(*this, bases, useSimplicesDecomposition_));
      if (!basePieces.getSize())
        return Mesh(Sample(0, dimension));
      baseMesh = AssembleConvexPieces(basePieces, bases[0].getDimension());
    }
    if (!baseMesh.getSimplicesNumber())
      return Mesh(Sample(0, dimension));
    return BuildPrismMesh(baseMesh, extension, canonicalInjection, discretization);
  }

  const SampleCollection convexPieces = buildCylinderConvex(coll);
  if (!convexPieces.getSize())
    return Mesh(Sample(0, dimension));

  // Mixed injections: assemble the ambient-dimension convex pieces. A single
  // piece goes through the convex hull + volume mesher, which discards
  // near-duplicate vertices instead of producing welded sliver simplices.
  return AssembleConvexPieces(convexPieces, dimension);
}


/* Recompression flag accessor */
void IntersectionMesher::setRecompress(const Bool recompress)
{
  recompress_ = recompress;
}

Bool IntersectionMesher::getRecompress() const
{
  return recompress_;
}

/* Simplices decomposition flag accessor */
void IntersectionMesher::setUseSimplicesDecomposition(const Bool useSimplicesDecomposition)
{
  useSimplicesDecomposition_ = useSimplicesDecomposition;
}

Bool IntersectionMesher::getUseSimplicesDecomposition() const
{
  return useSimplicesDecomposition_;
}

/* Method save() stores the object through the StorageManager */
void IntersectionMesher::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("recompress_", recompress_);
  adv.saveAttribute("useSimplicesDecomposition_", useSimplicesDecomposition_);
}

/* Method load() reloads the object from the StorageManager */
void IntersectionMesher::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute("recompress_", recompress_);
  adv.loadAttribute("useSimplicesDecomposition_", useSimplicesDecomposition_);
}

struct IntersectionMesher_init
{
  IntersectionMesher_init()
  {
    ResourceMap::AddAsUnsignedInteger("IntersectionMesher-BlockSize", 1 << 16);
    ResourceMap::AddAsUnsignedInteger("IntersectionMesher-GridThreshold", 1 << 10);
    ResourceMap::AddAsScalar("ConvexDecompositionMesher-Threshold", 0.05);
#ifdef OPENTURNS_HAVE_CDDLIB
    dd_set_global_constants();
#endif
  }

  ~IntersectionMesher_init()
  {
#ifdef OPENTURNS_HAVE_CDDLIB
    dd_free_global_constants();
#endif
  }
};

static IntersectionMesher_init __IntersectionMesher_initializer;

}
