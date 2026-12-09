"""
gh-120: symmetric meshes contain exact antipodal pairs. If one is inserted
while the partial triangulation still has a boundary, STRIPACK's TRFIND can
loop forever (or the triangulation is corrupted, ierr=815). The spherical
triangulation now starts from four nodes enclosing the origin.
"""

import subprocess
import sys
import textwrap

import numpy as np
import pytest
import stripy
from stripy.spherical import _seed_order


def test_symmetric_meshes_do_not_hang():
    # Seeds 48 and 51 hung triangulated_soccerball_mesh before the fix. Run in
    # a subprocess so a regression fails with a timeout instead of hanging.
    code = textwrap.dedent("""
        import numpy as np, stripy
        sm = stripy.spherical_meshes
        for seed in [48, 51] + list(range(20)):
            np.random.seed(seed)
            sm.triangulated_soccerball_mesh(refinement_levels=1)
            sm.icosahedral_mesh(refinement_levels=1, include_face_points=True)
            sm.octahedral_mesh(refinement_levels=1, include_face_points=True)
            sm.uniform_ring_mesh(resolution=6, refinement_levels=1)
    """)
    subprocess.run([sys.executable, "-c", code], check=True, timeout=120)


def _encloses_origin(pts):
    # -p3 = a p0 + b p1 + c p2 with a, b, c > 0
    coeffs = np.linalg.solve(pts[:3].T, -pts[3])
    return np.all(coeffs > 0)


def test_seed_order_global_nodes():
    mesh = stripy.spherical_meshes.icosahedral_mesh(refinement_levels=1)
    pts = np.column_stack((mesh.x, mesh.y, mesh.z))
    order = _seed_order(*pts.T)
    assert np.array_equal(np.sort(order), np.arange(len(pts)))
    assert _encloses_origin(pts[order[:4]])


def test_seed_order_hemisphere_is_identity():
    rng = np.random.default_rng(0)
    lons = rng.uniform(-1.0, 1.0, 50)
    lats = rng.uniform(0.1, 1.2, 50)
    x, y, z = stripy.spherical.lonlat2xyz(lons, lats)
    assert np.array_equal(_seed_order(x, y, z), np.arange(50))


@pytest.mark.parametrize("permute", [False, True])
def test_caller_order_preserved(permute):
    # nodes are reordered internally; every public output is in caller order
    rng = np.random.default_rng(1)
    lons = rng.uniform(-np.pi, np.pi, 300)
    lats = np.arcsin(rng.uniform(-1.0, 1.0, 300))
    tri = stripy.sTriangulation(lons, lats, permute=permute)

    np.testing.assert_allclose(tri.lons, lons)
    np.testing.assert_allclose(tri.lats, lats)
    f = np.sin(lats)
    fi, err = tri.interpolate_linear(lons, lats, f)
    np.testing.assert_allclose(fi, f, atol=1e-12)


@pytest.mark.parametrize("permute", [False, True])
def test_identify_vertex_neighbours_matches_simplices(permute):
    rng = np.random.default_rng(2)
    lons = rng.uniform(-np.pi, np.pi, 200)
    lats = np.arcsin(rng.uniform(-1.0, 1.0, 200))
    tri = stripy.sTriangulation(lons, lats, permute=permute)

    for v in range(tri.npoints):
        nbrs = set(np.asarray(tri.identify_vertex_neighbours(v)).tolist())
        expected = set(np.unique(tri.simplices[(tri.simplices == v).any(axis=1)]).tolist()) - {v}
        assert nbrs == expected, v
