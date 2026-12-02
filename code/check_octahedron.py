"""Exact checks using the eight supporting inequalities of an octahedral ball."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

SIGNS = tuple(product((-1, 1), repeat=3))
VERTICES = tuple(tuple(s if i == j else 0 for i in range(3))
                 for j in range(3) for s in (-1, 1))
EDGES = tuple((a, b) for a, b in combinations(VERTICES, 2)
              if any(x + y for x, y in zip(a, b)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def distance(a, b):
    return sum(abs(x-y) for x, y in zip(a, b))


def clip(polygon, normal, bound):
    result = []
    for first, last in zip(polygon, polygon[1:] + polygon[:1]):
        start = dot(first, normal) - bound
        end = dot(last, normal) - bound
        if start <= 0:
            result.append(first)
        if start * end < 0:
            point = []
            for a, b in zip(first, last):
                pos, rem = divmod(b*start-a*end, start-end)
                assert rem == 0  # doubled grid, coordinate cuts on a facet
                point.append(pos)
            result.append(tuple(point))
    return result


def facet_trace(height, signs, bounds):
    polygon = [tuple(height*s if i == j else 0 for i, s in enumerate(signs))
               for j in range(3)]
    for normal, bound in bounds:
        polygon = clip(polygon, normal, bound)
        if not polygon:
            break
    area = abs(sum(a[0]*b[1]-a[1]*b[0]
                   for a, b in zip(polygon, polygon[1:] + polygon[:1])))
    # Twice the projected planar area. Each whole facet measures height**2.
    return polygon, area


def edge_interval(height, edge, bounds):
    a, b = edge
    low, high = 0, height
    for normal, bound in bounds:
        slope = dot(a, normal) - dot(b, normal)
        rhs = bound - height*dot(b, normal)
        if slope == 0:
            if rhs < 0:
                return None
        else:
            t, rem = divmod(rhs, slope)
            assert rem == 0
            if slope > 0:
                high = min(high, t)
            else:
                low = max(low, t)
    return (low, high) if low <= high else None


def audit_balls(denominator):
    height = 2*denominator
    stats = Counter()
    for grid in combinations_with_replacement(range(2*denominator+1), 3):
        center = tuple(2*x for x in grid)
        magnitude = sum(center)
        for radius in range(2, height, 2):
            if abs(magnitude-height) > radius:
                continue
            stats["balls"] += 1
            corner = any(distance(center, tuple(height*x for x in v)) <= radius
                         for v in VERTICES)
            bounds = [(n, radius + dot(n, center)) for n in SIGNS]
            edges = {edge: interval for edge in EDGES
                     if (interval := edge_interval(height, edge, bounds)) is not None}
            lengths = [hi-lo for lo, hi in edges.values()]
            stats["tangent_edges"] += lengths.count(0)
            assert max(lengths, default=0) <= radius
            three = len(edges) == 3 and not corner
            if not corner:
                assert len(edges) <= 3
                for (v, w), interval in edges.items():
                    i = next(i for i in range(3) if v[i])
                    j = next(i for i in range(3) if w[i])
                    k = 3-i-j
                    assert v[i] == w[j] == 1
                    assert interval[1]-interval[0] == radius-center[k]
                if three:
                    assert sum(lengths) == 3*radius-magnitude
                    assert 4*radius-sum(lengths) >= height+2*(height-radius)
                    stats["three_edge"] += 1
                else:
                    stats["other_noncorner"] += 1
            else:
                stats["corner"] += 1
            areas = {}
            costs = {}
            for signs in SIGNS:
                poly, area = facet_trace(height, signs, bounds)
                areas[signs] = area
                if not poly:
                    costs[signs] = 0
                    continue
                stats["nonempty_traces"] += 1
                if area == 0:
                    stats["zero_area_traces"] += 1
                if corner:
                    continue
                # Independently read the smallest positive enclosing triangle
                # from the actual vertices of the clipped polygon.
                minima = [min(signs[i]*x[i] for x in poly) for i in range(3)]
                costs[signs] = height-sum(minima)
                margin = min(radius, min(center))
                if signs == (1, 1, 1) and min(center) > 0:
                    assert (costs[signs] == height) == three
                    if not three:
                        assert costs[signs] <= radius + margin
                        if costs[signs] > radius:
                            stats["actual_surcharge"] += 1
                else:
                    assert costs[signs] <= radius-margin
            assert sum(areas.values()) <= 4*radius**2
            if sum(areas.values()) == 4*radius**2:
                stats["area_equality"] += 1
            if not corner:
                for signs in SIGNS:
                    opposite = tuple(-s for s in signs)
                    assert not (areas[signs] and areas[opposite])
    return dict(sorted(stats.items()))


def face_edges(signs):
    return frozenset(edge for edge in EDGES
                     if all(dot(vertex, signs) == 1 for vertex in edge))


def check_triples():
    histogram = Counter()
    for signs in combinations_with_replacement(SIGNS, 3):
        left = set(EDGES).difference(*(face_edges(s) for s in signs))
        assert any(not set(triple[0]).intersection(*triple[1:])
                   for triple in combinations(left, 3))
        histogram[len(left)] += 1
    return dict(sorted(histogram.items()))


def grid(height):
    return [p for p in product(range(-height, height+1), repeat=3)
            if sum(map(abs, p)) <= height]


def corners(height):
    points = grid(height)
    checks = 0
    shifts = 0
    for a, b in product(range(1, height), repeat=2):
        c = height-a-b
        if c < 1:
            continue
        threshold = (a, b, c)
        balls = [(tuple(v[j]*threshold[j] for j in range(3)),
                  height-threshold[i])
                 for i in range(3) for v in VERTICES if v[i]]
        for x in points:
            assert any(distance(x, z) <= r for z, r in balls)
            checks += 1
        # For the positive first-axis ball, all six unit shifts lose
        # at least one of its four necessary limiting facet points.
        required = [(a, s*b, t*c) for s, t in product((-1, 1), repeat=2)]
        for shift in VERTICES:
            z = (a+shift[0], shift[1], shift[2])
            assert max(distance(z, x) for x in required) > height-a
            shifts += 1
    return checks, shifts


def powered_constructions(n):
    # Double resolution samples midpoint cases between construction sites.
    points = grid(2*n)
    equator = [(0, 2*j, 2*k) for j, k in product(range(-n, n+1), repeat=2)
               if abs(j)+abs(k) == n-5]
    assert len(equator) == 4*(n-5)
    shell = [tuple(2*t for t in p) for p in grid(n-4)
             if sum(map(abs, p)) == n-4]
    extra = [0, 0]
    for x in points:
        if min(distance(x, (s*2, 0, 0)) for s in (-1, 1)) > 2*(n-1):
            assert any(distance(x, z) <= 10 for z in equator)
            extra[0] += 1
        if sum(map(abs, x)) > 2*(n-1):
            assert any(distance(x, z) <= 8 for z in shell)
            extra[1] += 1
    return len(points), len(equator), len(shell), tuple(extra)


if __name__ == "__main__":
    for denominator in (8, 9):
        print(f"Exact supporting-plane clipping, denominator {denominator}:", audit_balls(denominator))
    print("All unordered triples of preferred facets, by edges left:", check_triples())
    print("Equality-cover point tests and center shift tests:", corners(9))
    print("Powered constructions (targets, equator centers, shell centers, repairs):",
          powered_constructions(9))
