"""Independent off-track contact fixture. Run with geographiclib==2.1."""
from math import atan2, cos, radians, sin
from geographiclib.geodesic import Geodesic

R = 6371.0  # km
earth = Geodesic(R * 1000, 0)
vertices = [(1, 0), (5, 2), (5, -2)]  # latitude, longitude in degrees
edges = [earth.InverseLine(*a, *b)
         for a, b in zip(vertices, vertices[1:] + vertices[:1])]


def distance(edge, t):
    """Minimum central angle along this short arc near the equator."""
    def angle(s):
        p = edge.Position(s)
        return earth.Inverse(0, t - 30, p["lat2"], p["lon2"])["a12"]

    # All vertices are within 33 degrees of the track throughout this
    # query. Distance along each minor arc has at most one minimum.
    lo, hi = 0, edge.s13
    for _ in range(55):
        a, b = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
        if angle(a) < angle(b):
            hi = b
        else:
            lo = a
    return min(angle(0), angle(edge.s13), angle((lo + hi) / 2))


def outside(t):
    arc = radians(min(distance(edge, t) for edge in edges))
    # Resolve the spacecraft-to-ground vector along and across nadir.
    look = atan2(R * sin(arc), 7000 - R * cos(arc))
    return R > 7000 * cos(arc) or look > radians(23.5)


for lo, hi in [(0, 30), (30, 60)]:
    initial = outside(lo)
    assert initial != outside(hi)
    for _ in range(40):
        mid = (lo + hi) / 2
        if outside(mid) == initial:
            lo = mid
        else:
            hi = mid
    print(f"{mid:.9f} s")
