# Stripy changelog

## 2.3.4

 - Build against NumPy 2.x so wheels run on both NumPy 1.x and 2.x at runtime ([#114](https://github.com/underworldcode/stripy/issues/114)).
 - Replace NumPy aliases removed in NumPy 1.24 (`np.int`, `np.bool`) for NumPy 2.x compatibility.
 - Fix the release wheel workflow for `actions/upload-artifact@v4` (unique per-job artifact names).
 - Meson build robustness fixes and CI modernisation; remove the obsolete `numpy.distutils` `setup.py` build path.
 - Fix `permute=True` retries (after a collinear `ier=-2`) compounding permutations, which returned nodes and fields in the wrong order; a successful final retry no longer raises.
 - Fix spherical triangulations of symmetric node sets (e.g. `triangulated_soccerball_mesh`) occasionally hanging in STRIPACK or failing with `ierr=815` when a node was inserted next to its antipode ([#120](https://github.com/underworldcode/stripy/issues/120)): triangulation now starts from four nodes enclosing the origin.
 - Fix `sTriangulation.identify_vertex_neighbours`, which returned the neighbours of the wrong vertex.
 - Fix `sTriangulation.get_spline_tension_factors` with the default `grad=None`, which shuffled the data twice and returned tensions for the wrong nodes.
 - `identify_segments` returns each pair as (n1, n2) with n1 < n2 in the caller's numbering (was in the internal numbering).
 - Wheels pin the NumPy C-API target to 1.25 (`NPY_TARGET_VERSION`) and declare `numpy>=1.25`, the oldest NumPy they run on.
 - Release workflow triggers only on `release: published`, so concurrent release events can no longer cancel the PyPI upload.
 - Require Python >= 3.10 (3.9 is end-of-life); macOS arm64 wheels now built on macos-15 (macos-14 runners retired), so they need macOS 15+.
 - Documentation: one `docs.yml` workflow builds the jupyter-book and pdoc API reference and deploys both together (book at `/`, API at `/api/`); notebooks are re-executed on every build and a cell error fails the build. Notebooks updated for NumPy 2.x / Matplotlib 3.9.

## 2.1.0 

 - Jupyterbook
 - Bug fixes


## 2.0.5 (beta) 2

  - [Notebooks](https://underworldcode.github.io/stripy/2.0.5b2)
  - [API docs](https://underworldcode.github.io/stripy/2.0.5b2_api)
    - Moving the notebook examples under a jupyterbook build for the purposes of providing browseable documentation.  
    - Updating workflows to autobuild / deploy conda on geo-down-under channel 
    - Improved testing

## 2.0.0

  - Spline tensions exposed
  - Voronoi diagrams (See Notebook example #9) 

## 1.x.x

  - JOSS publication release

