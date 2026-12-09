"""
When permute=True and the first random permutation puts collinear nodes first
(trmesh ier=-2), the triangulation is retried with a new permutation. The
stored permutation must still map back to the caller's original ordering,
otherwise .x/.y (or .lons/.lats) and every shuffled field come back scrambled.
"""

import numpy as np
import pytest
import stripy


def _forced_retry(monkeypatch, cls, npoints):
    """First permutation is a reversal, which moves the 3 collinear nodes
    (placed last in the input) to the front; later ones are random, so at
    least one retry is needed. A non-identity first permutation is essential:
    composing with the identity would hide an ordering bug."""
    real = cls._generate_permutation
    calls = {"n": 0}

    def gen(self, n):
        calls["n"] += 1
        if calls["n"] == 1:
            p = np.arange(n)[::-1].copy()
            ip = np.empty_like(p)
            ip[p] = np.arange(n)
            return p, ip
        return real(self, n)

    monkeypatch.setattr(cls, "_generate_permutation", gen)
    return calls


def test_cartesian_retry_preserves_order(monkeypatch):
    rng = np.random.default_rng(42)
    # scattered points, then three collinear points last
    x = np.r_[rng.random(50), 1.0, 0.5, 0.0]
    y = np.r_[rng.random(50) + 0.1, 0.0, 0.0, 0.0]

    calls = _forced_retry(monkeypatch, stripy.Triangulation, x.size)
    tri = stripy.Triangulation(x, y, permute=True)

    assert calls["n"] >= 2, "test did not exercise the retry path"
    np.testing.assert_array_equal(tri.x, x)
    np.testing.assert_array_equal(tri.y, y)


def test_spherical_retry_preserves_order(monkeypatch):
    rng = np.random.default_rng(42)
    # scattered nodes, then three on one great circle (the equator) last
    lons = np.r_[rng.uniform(-np.pi, np.pi, 50), 1.0, 0.5, 0.0]
    lats = np.r_[rng.uniform(0.1, 1.4, 50), 0.0, 0.0, 0.0]

    calls = _forced_retry(monkeypatch, stripy.sTriangulation, lons.size)
    tri = stripy.sTriangulation(lons, lats, permute=True)

    assert calls["n"] >= 2, "test did not exercise the retry path"
    np.testing.assert_allclose(tri.lons, lons)
    np.testing.assert_allclose(tri.lats, lats)
