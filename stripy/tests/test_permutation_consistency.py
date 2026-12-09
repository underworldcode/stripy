"""
Nodes are stored in an internal order (random with permute=True; with the
spherical seed reordering, non-identity even with permute=False). Methods
must give the same answers whatever that order is.
"""

import numpy as np
import pytest
import stripy


def _sphere(permute):
    mesh = stripy.spherical_meshes.icosahedral_mesh(refinement_levels=3)
    return stripy.sTriangulation(mesh.lons, mesh.lats, permute=permute)


@pytest.mark.parametrize("permute", [False, True])
def test_spherical_tension_default_gradient(permute):
    # grad=None must give the same tensions as passing the gradient explicitly
    # (the default path used to shuffle the data twice).
    tri = _sphere(permute)
    z = np.sin(3 * tri.lons) * np.cos(tri.lats)

    sigma_default = tri.get_spline_tension_factors(z)
    grad = np.vstack(tri.gradient_xyz(z, tol=1e-3))
    sigma_explicit = tri.get_spline_tension_factors(z, grad=grad)
    np.testing.assert_allclose(sigma_default, sigma_explicit)

    # with the double shuffle the RMS error here was ~0.75; correct is ~0.007
    rng = np.random.default_rng(0)
    lons = rng.uniform(-np.pi, np.pi, 2000)
    lats = np.arcsin(rng.uniform(-1.0, 1.0, 2000))
    zi, _ = tri.interpolate_cubic(lons, lats, z, sigma=sigma_default)
    rms = np.sqrt(np.mean((zi - np.sin(3 * lons) * np.cos(lats)) ** 2))
    assert rms < 0.02


@pytest.mark.parametrize("permute", [False, True])
def test_cartesian_tension_default_gradient(permute):
    rng = np.random.default_rng(3)
    x, y = rng.random(400), rng.random(400)
    tri = stripy.Triangulation(x, y, permute=permute)
    z = np.sin(4 * x) * np.cos(3 * y)

    sigma_default = tri.get_spline_tension_factors(z)
    grad = np.vstack(tri.gradient(z, tol=1e-3))
    sigma_explicit = tri.get_spline_tension_factors(z, grad=grad)
    np.testing.assert_allclose(sigma_default, sigma_explicit)


@pytest.mark.parametrize("permute", [False, True])
def test_spherical_segments_ordered(permute):
    tri = _sphere(permute)
    seg = tri.identify_segments()
    assert np.all(seg[:, 0] < seg[:, 1])
    # every edge exactly once
    assert len(np.unique(seg, axis=0)) == len(seg) == 3 * tri.npoints - 6


@pytest.mark.parametrize("permute", [False, True])
def test_cartesian_segments_ordered(permute):
    rng = np.random.default_rng(4)
    tri = stripy.Triangulation(rng.random(300), rng.random(300), permute=permute)
    seg = tri.identify_segments()
    assert np.all(seg[:, 0] < seg[:, 1])
    assert len(np.unique(seg, axis=0)) == len(seg)
