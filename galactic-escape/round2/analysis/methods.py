"""Methods for registered field catalogues, energy and orientation sensitivity.
Coordinates in one local tangent plane (arcsec). All velocities in km/s.
"""
import numpy as np
from scipy.spatial import cKDTree


def four_epochs(early, end, checks, years, axes_early, axes_end,
                max_radius=2.1, min_radius=.15, tolerance=.09):
    """Apply the strict selection to four pre-registered catalogues.
    checks = [(points_mid, hull_mid), (points_late, hull_late)], with each
    hull a scipy.spatial.Delaunay of the registration references.
    years = [early, end, mid, late]. Axes are per-source major/minor ratios.
    Run for each end image. Deduplicate overlapping fields separately.
    """
    early, end = np.asarray(early), np.asarray(end)
    if len(checks) != 2 or len(years) != 4 or years[0] == years[1]:
        raise ValueError('Four epochs and nonzero time baseline required')
    t0, t1 = cKDTree(early), cKDTree(end)
    pairs = t0.sparse_distance_matrix(t1, max_radius, output_type='coo_matrix')
    i, j, r = pairs.row, pairs.col, pairs.data
    dd, ind = t1.query(early[i], k=2)
    second = np.where(ind[:, 0] == j, dd[:, 1], dd[:, 0])
    old = (r < .55) & (ind[:, 0] == j) & (t0.query(end[j])[1] == i)
    good = (r > min_radius) & (np.asarray(axes_early)[i] < 1.35)
    good &= (np.asarray(axes_end)[j] < 1.55) & (second > 1.)
    good &= t0.query(early[i], k=2)[0][:, 1] > 1.
    motion = (end[j] - early[i]) / (years[1] - years[0])
    for (points, footprint), year in zip(checks, years[2:]):
        points = np.asarray(points)
        prediction = early[i] + motion * (year - years[0])
        err, k = cKDTree(points).query(prediction)
        good &= (err < tolerance) & (footprint.find_simplex(prediction) >= 0)
        good &= np.linalg.norm(points[k] - early[i], axis=1) > err
    return i[good], j[good], 1000 * motion[good], old[good]


def energy_window(velocity_at_zero_rv, line_of_sight, escape):
    """Return minimum GC speed, RV at minimum, bound interval and flag.
    A negative gap means that every trial RV is above the escape speed.
    The nominal line of sight and velocity must be in the same frame.
    """
    v, n = np.asarray(velocity_at_zero_rv), np.asarray(line_of_sight)
    if not np.allclose(np.linalg.norm(n, axis=-1), 1):
        raise ValueError('Unit line-of-sight vector required')
    optimal = -np.sum(v * n, axis=-1)
    floor = np.linalg.norm(v + optimal[..., None] * n, axis=-1)
    gap = np.asarray(escape)**2 - floor**2
    width = np.sqrt(np.where(gap >= 0, gap, np.nan))
    return floor, optimal, optimal - width, optimal + width, gap < 0


def count_distribution(probabilities):
    """Number of compatible stars under independent direction draws."""
    dist = np.ones(1)
    for p in probabilities:
        if not 0 <= p <= 1:
            raise ValueError('Invalid Bernoulli parameter')
        dist = np.convolve(dist, [1 - p, p])
    return dist


def angle_weighted_fraction(floors, hit, sigma=None):
    """Conditional angular fraction after cuts. None gives uniform weights."""
    f = np.asarray(floors, dtype=float)
    if sigma is None:
        return float(np.mean(hit))
    if sigma <= 0:
        raise ValueError('Positive dispersion required')
    weights = np.exp(-.5 * (f**2 - f.min()**2) / sigma**2)
    return float(np.average(hit, weights=weights))
