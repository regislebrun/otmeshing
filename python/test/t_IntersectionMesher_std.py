#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott
import otmeshing

ot.TESTPREAMBLE()

mesher = otmeshing.IntersectionMesher()
print("mesher=", mesher)
print(mesher.getRecompress())

# intersection of two cubes
for compression in [False, True]:
    mesher.setRecompress(compression)
    for dim in range(2, 6):
        mesh1 = ot.IntervalMesher([1] * dim).build(ot.Interval([0.0] * dim, [3.0] * dim))
        mesh2 = ot.IntervalMesher([1] * dim).build(ot.Interval([1.0] * dim, [4.0] * dim))
        intersection = mesher.build([mesh1, mesh2])
        volume = intersection.getVolume()
        print(f"{dim=} {compression=} intersection={intersection} {volume=:.3g}")
        ott.assert_almost_equal(volume, 2.0**dim)

        if (dim == 3) and compression:
            bmesh = ot.BoundaryMesher().build(intersection)
            print(bmesh)
            # bmesh.exportToVTKFile("/tmp/boundary.vtk")

# empty/self intersection
dim = 3
mesh1 = ot.IntervalMesher([1] * dim).build(ot.Interval([0.0] * dim, [1.0] * dim))
mesh2 = ot.IntervalMesher([1] * dim).build(ot.Interval([3.0] * dim, [4.0] * dim))
intersection = mesher.build([mesh1, mesh2])
volume = intersection.getVolume()
print(f"{dim=} {compression=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, 0.0)
intersection = mesher.build([])
volume = intersection.getVolume()
print(f"{dim=} {compression=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, 0.0)
intersection = mesher.build([mesh1])
volume = intersection.getVolume()
print(f"{dim=} {compression=} intersection={intersection} {volume=:.3g}")
assert volume == mesh1.getVolume()
intersection = mesher.build([mesh1, mesh1])
volume = intersection.getVolume()
print(f"{dim=} {compression=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, mesh1.getVolume())

# 3-d cylinder intersection: Steinmetz solid
M = 2
dim = 3
R = 2.0
H = 2.5 * R
nTheta = 32
cirle1 = []
cirle2 = []
star3 = []
for i in range(nTheta):
    theta = i * 2.0 * math.pi / nTheta
    x1 = R * math.cos(theta)
    y1 = R * math.sin(theta)
    cirle1.append([x1, y1])
    y2 = R * math.cos(theta)
    z2 = R * math.sin(theta)
    cirle2.append([y2, z2])
    star3.append([x1, y1] if i % 2 == 0 else [x1 * 1.5, y1 * 1.5])
disc1 = otmeshing.PolygonMesher().build(cirle1)
disc2 = otmeshing.PolygonMesher().build(cirle2)
disc3 = otmeshing.PolygonMesher().build(star3)
disc4 = ot.IntervalMesher([2] * 2).build(ot.Interval([-20] * 2, [-10] * 2))

extension1 = ot.Interval([-H / 2] * (dim - 2), [H / 2] * (dim - 2))
injection1 = [2]  # add z component
cyl1 = otmeshing.Cylinder(disc1, extension1, injection1, M)
# cylinder 3 is non-convex (star-shaped base)
cyl3 = otmeshing.Cylinder(disc3, extension1, injection1, M)

extension2 = ot.Interval([-H / 2] * (dim - 2), [H / 2] * (dim - 2))
injection2 = [0]  # add x component
cyl2 = otmeshing.Cylinder(disc2, extension2, injection2, M)

# cylinder 4 is far away
extension4 = ot.Interval(-50, -40)
cyl4 = otmeshing.Cylinder(disc4, extension4, injection1, M)

mesh1 = otmeshing.CloudMesher().build(cyl1.getVertices())
mesh2 = otmeshing.CloudMesher().build(cyl2.getVertices())
# mesh1.exportToVTKFile("mesh1.vtk")
# mesh2.exportToVTKFile("mesh2.vtk")
volume_ref = 16.0 / 3.0 * R**3

# compute intersection with buildConvexSample
assert cyl1.isConvex() and cyl2.isConvex()
interSample = otmeshing.IntersectionMesher().buildConvexSample([cyl1.getVertices(), cyl2.getVertices()])
inter12 = otmeshing.CloudMesher().build(interSample)
volume = inter12.getVolume()
print("inter(sample) volume=", volume)
ott.assert_almost_equal(volume, volume_ref, 1e-2)

# compute intersection with buildCylinder
inter12 = otmeshing.IntersectionMesher().buildCylinder([cyl1, cyl2])
volume = inter12.getVolume()
print("inter(cylinder) volume=", volume)
ott.assert_almost_equal(volume, volume_ref, 1e-2)
# inter12.exportToVTKFile("inter12.vtk")

# compute non-convex intersection with buildCylinder
inter32 = otmeshing.IntersectionMesher().buildCylinder([cyl3, cyl2])
volume = inter32.getVolume()
print("inter(cylinder, non-convex) volume=", volume)
ott.assert_almost_equal(volume, 53.4976)

# non-convex only intersection
inter33 = otmeshing.IntersectionMesher().buildCylinder([cyl3, cyl3])
ott.assert_almost_equal(inter33.getVolume(), cyl3.getVolume())

# non-convex-only/emtpy intersection
inter334 = otmeshing.IntersectionMesher().buildCylinder([cyl3, cyl3, cyl4])
ott.assert_almost_equal(inter334.getVolume(), 0.0)

# convex/empty intersection
inter24 = otmeshing.IntersectionMesher().buildCylinder([cyl2, cyl4])
ott.assert_almost_equal(inter24.getVolume(), 0.0)

# convex intersection
for dim in range(2, 6):
    for N in range(1, 25, 5):
        discr = [N, N] + [1] * (dim - 2)
        mesh1 = ot.IntervalMesher(discr).build(ot.Interval([0.0] * dim, [3.0] * dim))
        mesh2 = ot.IntervalMesher(discr).build(ot.Interval([1.0] * dim, [4.0] * dim))
        intersection = mesher.buildConvex([mesh1, mesh2])
        volume = intersection.getVolume()
        print(f"{dim=} {N=} intersection={intersection} {volume=:.3g}")
        ott.assert_almost_equal(volume, 2.0**dim)

# empty/self convex intersection
dim = 3
discr = [2] * dim
mesh1 = ot.IntervalMesher(discr).build(ot.Interval([0.0] * dim, [1.0] * dim))
mesh2 = ot.IntervalMesher(discr).build(ot.Interval([3.0] * dim, [4.0] * dim))
intersection = mesher.buildConvex([mesh1, mesh2])
volume = intersection.getVolume()
print(f"{dim=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, 0.0)
intersection = mesher.buildConvex([])
volume = intersection.getVolume()
print(f"{dim=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, 0.0)
intersection = mesher.buildConvex([mesh1])
volume = intersection.getVolume()
print(f"{dim=} intersection={intersection} {volume=:.3g}")
assert volume == mesh1.getVolume()
intersection = mesher.buildConvex([mesh1, mesh1])
volume = intersection.getVolume()
print(f"{dim=} intersection={intersection} {volume=:.3g}")
ott.assert_almost_equal(volume, mesh1.getVolume())

# disjoint chain: pairwise-overlapping but globally empty intersection.
# Must be empty (not the survivors' ghost): prune-fix regression test
for dim in range(2, 5):
    chain = []
    for i in range(16):
        lo = [0.25 * i] * dim
        hi = [3.0 + 0.25 * i] * dim
        chain.append(ot.IntervalMesher([2] * dim).build(ot.Interval(lo, hi)))
    samples = [m.getVertices() for m in chain]
    ott.assert_almost_equal(mesher.buildConvexSample(samples).getSize(), 0)
    ott.assert_almost_equal(mesher.buildConvexTree(samples).getSize(), 0)
    ott.assert_almost_equal(mesher.buildConvex(chain).getVolume(), 0.0)
    ott.assert_almost_equal(mesher.build(chain).getVolume(), 0.0)
    print(f"disjoint chain dim={dim}: all empty as expected")

# empty conjuncts: an empty input empties the intersection instead of being
# skipped, and so does an empty pair intersection in the tree reduction
boxA = ot.IntervalMesher([1] * 2).build(ot.Interval([0.0] * 2, [1.0] * 2))
boxB = ot.IntervalMesher([1] * 2).build(ot.Interval([2.0] * 2, [3.0] * 2))
boxC = ot.IntervalMesher([1] * 2).build(ot.Interval([0.0] * 2, [1.0] * 2))
emptySample = ot.Sample(0, 2)
ott.assert_almost_equal(mesher.buildConvexSample([boxA.getVertices(), emptySample]).getSize(), 0)
ott.assert_almost_equal(mesher.buildConvexTree([boxA.getVertices(), emptySample]).getSize(), 0)
# (boxA, boxB) is empty while boxC survives: the tree must not return boxC
ott.assert_almost_equal(
    mesher.buildConvexTree([boxA.getVertices(), boxB.getVertices(), boxC.getVertices()]).getSize(), 0
)
ott.assert_almost_equal(mesher.buildConvexSample([boxA.getVertices(), boxB.getVertices()]).getSize(), 0)
print("empty conjuncts: all empty as expected")

# tree vs monolithic consistency on overlapping convex inputs
for dim in range(2, 5):
    overlapping = []
    for i in range(6):
        lo = [0.5 * i] * dim
        hi = [3.0 + 0.5 * i] * dim
        overlapping.append(ot.IntervalMesher([2] * dim).build(ot.Interval(lo, hi)))
    samples = [m.getVertices() for m in overlapping]
    monoVolume = otmeshing.IntersectionMesher().buildConvex(overlapping).getVolume()
    treeSamples = mesher.buildConvexTree(samples)
    # common intersection is [2.5, 3.0]^dim
    ott.assert_almost_equal(monoVolume, 0.5**dim)
    ott.assert_almost_equal(mesher.build(overlapping).getVolume(), 0.5**dim)
    print(f"overlapping dim={dim}: volume={monoVolume:.3g} (exact {0.5**dim:.3g})")

# grid vs dense equivalence above the candidate threshold (non-convex pair)
nTheta = 64
starPoints = []
for i in range(nTheta):
    angle = 2.0 * math.pi * i / nTheta
    radius = 1.0 if i % 2 == 0 else 1.5
    starPoints.append([radius * math.cos(angle), radius * math.sin(angle)])
starMesh = otmeshing.PolygonMesher().build(starPoints)
refinedBox = ot.IntervalMesher([24] * 2).build(ot.Interval([-1.0] * 2, [1.0] * 2))
assert starMesh.getSimplicesNumber() * 1 > 0
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 2**31 - 1)
denseInter = mesher.build([starMesh, refinedBox])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 0)
gridInter = mesher.build([starMesh, refinedBox])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 1 << 10)
ott.assert_almost_equal(gridInter.getVolume(), denseInter.getVolume())
ott.assert_almost_equal(gridInter.getSimplicesNumber(), denseInter.getSimplicesNumber())
ott.assert_almost_equal(gridInter.getVertices(), denseInter.getVertices(), 1e-12, 1e-12)
print(f"grid/dense equivalence: vol={gridInter.getVolume():.3g}")


# thin strips spanning several cells: every candidate pair is emitted once,
# from its lowest common cell (no duplicated pieces in the result)
def strips_mesh(horizontal):
    vertices = ot.Sample(0, 2)
    simplices = []
    for i in range(8):
        lo, hi = 0.25 * i, 0.25 * i + 0.05
        if horizontal:
            quad = [[0.0, lo], [4.0, lo], [4.0, hi], [0.0, hi]]
        else:
            quad = [[lo, 0.0], [lo, 4.0], [hi, 4.0], [hi, 0.0]]
        base = vertices.getSize()
        vertices.add(quad)
        simplices += [[base, base + 1, base + 2], [base, base + 2, base + 3]]
    return ot.Mesh(vertices, simplices)


horizontalStrips = strips_mesh(True)
verticalStrips = strips_mesh(False)
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 2**31 - 1)
denseStrips = mesher.build([horizontalStrips, verticalStrips])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 0)
gridStrips = mesher.build([horizontalStrips, verticalStrips])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 1 << 10)
print(f"strip grid volume={gridStrips.getVolume():.6g} dense volume={denseStrips.getVolume():.6g}")
ott.assert_almost_equal(gridStrips.getVolume(), 64 * 0.05 * 0.05)
ott.assert_almost_equal(gridStrips.getVolume(), denseStrips.getVolume())

# high dimension: the cell count must be capped before it wraps on 64 bits.
# Two pieces on one side give two cells per dimension, hence 2^64 cells at
# dimension 64; an unchecked product wraps to zero and the grid insertion
# indexes an empty grid.
dim64 = 64


def simplex64(origin, count=1, gap=3.0):
    vertices = ot.Sample(0, dim64)
    simplices = []
    for s in range(count):
        base = vertices.getSize()
        o = origin + s * gap
        vertices.add([[o] * dim64])
        for k in range(dim64):
            row = [o] * dim64
            row[k] = o + 1.0
            vertices.add([row])
        simplices.append(list(range(base, base + dim64 + 1)))
    return ot.Mesh(vertices, simplices)


mesh64a = simplex64(0.0, 2)
mesh64b = simplex64(20.0)
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 0)
far64 = mesher.build([mesh64a, mesh64b])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-GridThreshold", 1 << 10)
ott.assert_almost_equal(far64.getVolume(), 0.0)
print("high-dimension grid: no overflow")

# ill-conditioned intermediate: the first pair spans 2^40 x 0.5, its
# eigenvalue ratio 2^-80 fails the conditioning filter, but the last box clips
# the result to the well-conditioned unit square. The monolithic fallback must
# recover it instead of returning an empty mesh.
H = 2.0**40
bigA = ot.IntervalMesher([1] * 2).build(ot.Interval([-H, 0.0], [1.0, H]))
bigB = ot.IntervalMesher([1] * 2).build(ot.Interval([0.0, 0.0], [H, H]))
unit = ot.IntervalMesher([1] * 2).build(ot.Interval([0.0, 0.0], [1.0, 1.0]))
ott.assert_almost_equal(mesher.buildConvex([bigA, bigB, unit]).getVolume(), 1.0)
ott.assert_almost_equal(
    mesher.buildConvexTree([bigA.getVertices(), bigB.getVertices(), unit.getVertices()]).getSize(),
    4,
)
print("ill-conditioned intermediate: unit square recovered")

# 1-D: the intersection is a segment, which VolumeMesher rejects at its
# intrinsic-dimension check; the assembly must build it directly.
segA = ot.Mesh(ot.Sample([[0.0], [2.0]]), [[0, 1]])
segB = ot.Mesh(ot.Sample([[1.0], [3.0]]), [[0, 1]])
segment = mesher.buildConvex([segA, segB])
ott.assert_almost_equal(segment.getVolume(), 1.0)
print("1-D convex intersection:", segment)

# a 2-D/3-D dimension mismatch must raise even when the grid would silently
# drop the pair before the kernel can validate it
tri2 = ot.Mesh(ot.Sample([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]), [[0, 1, 2]])
box3 = ot.IntervalMesher([1] * 3).build(ot.Interval([0.0] * 3, [1.0] * 3))
with ott.assert_raises(TypeError):
    mesher.build([tri2, box3])
print("dimension mismatch rejected")

# a zero block size must raise instead of advancing by zero forever
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-BlockSize", 0)
with ott.assert_raises(TypeError):
    mesher.buildConvex([boxA, boxC])
ot.ResourceMap.SetAsUnsignedInteger("IntersectionMesher-BlockSize", 1 << 16)
print("zero block size rejected")

# Reset-proof: module keys survive ResourceMap.Reset()
ot.ResourceMap.Reset()
resetInter = mesher.build(
    [
        ot.IntervalMesher([1] * 2).build(ot.Interval([0.0] * 2, [3.0] * 2)),
        ot.IntervalMesher([1] * 2).build(ot.Interval([1.0] * 2, [4.0] * 2)),
    ]
)
ott.assert_almost_equal(resetInter.getVolume(), 4.0)

# Cylinder factorization: cylinders sharing an injection set satisfy
# (B1 x E1) cap (B2 x E2) = (B1 cap B2) x (E1 cap E2), so the intersection
# is computed in base dimension and extruded lazily.
# 2D rectangles: base 1D intervals, extension along y.
base1 = ot.IntervalMesher([2]).build(ot.Interval([0.0], [2.0]))
base2 = ot.IntervalMesher([3]).build(ot.Interval([1.0], [3.0]))
ext1 = ot.Interval([0.0], [4.0])
ext2 = ot.Interval([2.0], [5.0])
cyl1 = otmeshing.Cylinder(base1, ext1, [1], 2)
cyl2 = otmeshing.Cylinder(base2, ext2, [1], 2)
inter = mesher.buildCylinder([cyl1, cyl2])
print(f"factorized 2D: {inter} vol={inter.getVolume():.6g}")
assert inter.isValid()
ott.assert_almost_equal(inter.getVolume(), 2.0)

# 2D empty intersection on disjoint extensions and on disjoint bases.
cyl3 = otmeshing.Cylinder(base1, ot.Interval([10.0], [11.0]), [1], 2)
assert mesher.buildCylinder([cyl1, cyl3]).getVolume() == 0.0
base4 = ot.IntervalMesher([2]).build(ot.Interval([5.0], [7.0]))
cyl4 = otmeshing.Cylinder(base4, ext1, [1], 2)
assert mesher.buildCylinder([cyl1, cyl4]).getVolume() == 0.0

# Single-cylinder mesh conversion through the prism path.
single = cyl1.computeMesh()
assert single.isValid()
ott.assert_almost_equal(single.getVolume(), cyl1.getVolume())

# 3D parallel prisms: convex polygonal bases, common injection along z.
n = 16
circle1 = [[math.cos(2.0 * math.pi * i / n), math.sin(2.0 * math.pi * i / n)] for i in range(n)]
circle2 = [[0.5 + math.cos(2.0 * math.pi * i / n), math.sin(2.0 * math.pi * i / n)] for i in range(n)]
disc1 = otmeshing.PolygonMesher().build(circle1)
disc2 = otmeshing.PolygonMesher().build(circle2)
cylA = otmeshing.Cylinder(disc1, ot.Interval([0.0], [2.0]), [2], 2)
cylB = otmeshing.Cylinder(disc2, ot.Interval([1.0], [4.0]), [2], 2)
interAB = mesher.buildCylinder([cylA, cylB])
assert interAB.isValid()
baseInter = otmeshing.CloudMesher().build(
    mesher.buildConvexSample([disc1.getVertices(), disc2.getVertices()])
)
ott.assert_almost_equal(interAB.getVolume(), baseInter.getVolume())

# Non-convex base with common injection: self-intersection is the cylinder.
star = [
    [
        math.cos(2.0 * math.pi * i / n) * (1.0 if i % 2 == 0 else 1.5),
        math.sin(2.0 * math.pi * i / n) * (1.0 if i % 2 == 0 else 1.5),
    ]
    for i in range(n)
]
starDisc = otmeshing.PolygonMesher().build(star)
cylStar = otmeshing.Cylinder(starDisc, ot.Interval([0.0], [1.0]), [2], 2)
interStar = mesher.buildCylinder([cylStar, cylStar])
assert interStar.isValid()
ott.assert_almost_equal(interStar.getVolume(), cylStar.getVolume())

# Permuted injection sets are canonicalized before factorization.
baseA = ot.IntervalMesher([2]).build(ot.Interval([0.0], [2.0]))
baseB = ot.IntervalMesher([2]).build(ot.Interval([1.0], [3.0]))
cylPermA = otmeshing.Cylinder(baseA, ot.Interval([0.0, 10.0], [4.0, 20.0]), [1, 2], 2)
cylPermB = otmeshing.Cylinder(baseB, ot.Interval([10.0, 2.0], [20.0, 5.0]), [2, 1], 2)
interPerm = mesher.buildCylinder([cylPermA, cylPermB])
assert interPerm.isValid()
ott.assert_almost_equal(interPerm.getVolume(), 20.0)

# Three-cylinder common injection: associative intersection.
cylC = otmeshing.Cylinder(base1, ot.Interval([1.0], [3.0]), [1], 2)
inter3 = mesher.buildCylinder([cyl1, cyl2, cylC])
assert inter3.isValid()
ott.assert_almost_equal(inter3.getVolume(), 1.0)
