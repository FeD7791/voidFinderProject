Statistics
==========

.. note::

   Runnable version: :doc:`../notebooks/guide_03_statistics`.

Void profiles
-------------

The shortest way is ``voids.stats``: the distance bins are given directly
(any iterables) and the stacking uses the bins of the properties
(``voids.distribution.bins``, see below). Default distance bins:
``radial_bins=np.linspace(0, 60, 31)``,
``mu_s_bins=(np.linspace(-1, 1, 20), np.linspace(0, 60, 31))`` and
``sigma_pi_bins=(np.linspace(0, 60, 31), np.linspace(0, 60, 31))``;
``None`` leaves them out:

.. code-block:: python

   out = ens_id.stats(
       radial_bins=np.linspace(0, 60, 31),
       mu_s_bins=(np.linspace(-1, 1, 11), np.linspace(0, 60, 16)),
       batches=4,
   )
   out.single                  # one profile per void
   out.stacked.radius          # stacked by distribution.bins.radius
   out.radius_denv             # {1: Profiles, ..., 144: Profiles}, one per grid cell

Everything available is computed: besides ``single`` and ``stacked`` (by
every numeric property), one ``<x>_<y>`` per pair of numeric properties
stacks the voids of each cell of ``voids.distribution.grid(x, y)``, with the
same keys as the grid (e.g. ``radius_denv``; three numeric properties give
three of them).

The rest of this section uses ``VoidStatistics`` directly.

``VoidStatistics`` searches the tracers around every void once (batch by
batch) and keeps the binned sums of every void. The bins say what is
computed:

.. code-block:: python

   import numpy as np

   from voidfindertk.core.binning import BinArray, BinsScheeme
   from voidfindertk.core.voids.stats import VoidStatistics

   bins = BinsScheeme(
       radial_bins=BinArray(np.linspace(0, 60, 31)),            # densities, velocities
       mu_s_bins=(BinArray(np.linspace(-1, 1, 11)),              # xi(mu, s), multipoles
                  BinArray(np.linspace(0, 60, 16))),
       sigma_pi_bins=(BinArray(np.linspace(0, 60, 16)),          # xi(sigma, pi)
                      BinArray(np.linspace(0, 60, 16))),
   )

   stats = VoidStatistics(bins_scheeme=bins)(ens_id, batches=4)

``ens_id`` can be a ``VoidsSingle`` or a ``VoidsEnsemble``. Distances are in
the units of the box. The search reaches the largest scale of the bins
(``VoidStatistics(bins).max_scale``); a smaller ``r_max`` passed explicitly
gives a warning.

The result keeps the context of the sample:

.. code-block:: python

   len(stats)             # number of voids
   stats.volume, stats.n_tracers, stats.mean_density
   stats.catalogue_id     # catalogue of each void
   stats.properties_      # properties of the sample (for stacking)

Individual profiles
~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   single = stats.single()
   single.integrated_density      # (n_voids, n_radial_bins)
   single.diff_density
   single.obs_frame_radial_velocity
   single.obs_frame_velocity_x_dispersion   # also y, z

Stacked profiles
~~~~~~~~~~~~~~~~

Stack by bins of one or more numeric properties. The bins of each numeric
property are in ``voids.distribution`` (by default 50 between its min and
max); set them with ``set_bins`` (the edges, ``arange=<width>`` or
``linspace=<n_bins>``):

.. code-block:: python

   ens_id.distribution.set_bins("radius", [10, 14, 18, 25])
   ens_id.distribution.set_bins("denv", linspace=4)
   ens_id.distribution.bins               # Namespace of BinArray

   stacked = stats.stacked(ens_id.distribution.bins)
   stacked = stats.stacked({"radius": [10, 14, 18, 25]})   # only radius

   stacked.radius.integrated_density    # (n_radius_bins, n_radial_bins)
   stacked.radius.xi_mu_s_map           # (n_radius_bins, n_mu, n_s)
   stacked.radius.monopole_moment       # also dipole_moment, quadrupole_moment
   stacked.denv.integrated_density

Or by any grouping of void indices, for example one stack per catalogue of
an ensemble (useful to estimate errors from the scatter between
realisations):

.. code-block:: python

   per_catalogue = stats.stack([
       np.flatnonzero(stats.catalogue_id == i) for i in range(ens_id.n_catalogues)
   ])
   per_catalogue.integrated_density     # (n_catalogues, n_radial_bins)

Stacking reuses the stored sums: no new pair search. Stacked and individual
profiles share the format ``(n_groups, ...)``; empty groups give NaN.

Plotting a profile:

.. code-block:: python

   import matplotlib.pyplot as plt

   r = bins.radial_bins.mids
   for profile in stacked.radius.integrated_density:
       plt.plot(r, profile)

Available profiles
~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 35 30 35

   * - Profile
     - Needs
     - In
   * - ``integrated_density``, ``diff_density``
     - radial bins
     - ``single()``, ``stack()``
   * - ``obs_frame_radial_velocity``, ``obs_frame_velocity_{x,y,z}_dispersion``
     - radial bins and tracer velocities in the box
     - ``single()``, ``stack()``
   * - ``void_frame_radial_velocity``, ``void_frame_velocity_{x,y,z}_dispersion``
     - the above plus a ``velocity`` property of the voids, a float array of
       shape ``(n_voids, 3)``, known for at least one void (voids with a NaN
       velocity are left out of these profiles)
     - ``single()``, ``stack()``
   * - ``xi_mu_s_map``, ``monopole_moment``, ``dipole_moment``,
       ``quadrupole_moment``
     - ``mu_s_bins``
     - ``stack()``
   * - ``xi_sigma_pi_map``
     - ``sigma_pi_bins``
     - ``stack()``

Missing inputs give ``None``. Radial velocities are positive when tracers
move away from the void center.

Memory
~~~~~~

The stored sums take, per void, one row per quantity: ``n_radial_bins``
values for the tracer counts, seven more per velocity frame, and the full
(mu, s) / (sigma, pi) grids when those bins are given. Request only the bins
you need for large ensembles.

Void size and environment functions
-----------------------------------

``ens_id.distribution`` has a fixed set of properties (``centers``,
``radius``, ``denv``, ``geometry``, ``tracers``, ``velocity``); only the
numeric ones have a distribution. Each one is, by default, the property of
``properties_`` with that name; ``set`` replaces it only in
``distribution`` (``properties_`` is not changed). Distributions are
normalised by the volume of the sample.

Generic distributions, for any numeric property, use the bins of
``ens_id.distribution.bins`` (by default 50 between the min and the max;
change them with ``ens_id.distribution.set_bins``):

.. code-block:: python

   ens_id.distribution.names                    # ['radius', 'denv']
   ens_id.distribution.set(velocity=Radius(v_modulus))   # now also 'velocity'

   ens_id.distribution.single("radius")         # dN / (V dx)
   ens_id.distribution.joint("radius", "denv")  # dN / (V dx dy): .dist (2D)

Preset distributions:

.. code-block:: python

   vsf = ens_id.distribution.preset.radius()    # VSF, 30 log-spaced bins
   vsf.vsf, vsf.err_pos, vsf.err_neg, vsf.bins  # log10 values, valid bins only

   # + power law / Schechter fit and the shot-noise radius
   vsf = ens_id.distribution.preset.radius(np.geomspace(8, 30, 8), shot_noise=True)
   vsf.shot_noise_radius, vsf.power_law, vsf.schechter

   ens_id.distribution.preset.denv()                   # VEF
   ens_id.distribution.preset.joint("radius", "denv")  # VSF-VEF (also "denv", "radius")

The plane of two properties can be divided in a grid: each side (from the
min to the max of the property) in ``n`` parts, and the voids of each cell
are found with ``filter_by_bins``:

.. code-block:: python

   cells = ens_id.distribution.grid("radius", "denv", n=4)   # {1: idx, ..., 16: idx}

The plots are in ``ens_id.distribution.plot`` (the 2D maps use ``RdBu_r``);
``grid`` draws only the cells on given axes (e.g. those of a 2D map), with
the key of each cell:

.. code-block:: python

   ens_id.distribution.plot.single("radius")
   ax = ens_id.distribution.plot.joint("radius", "denv")
   ens_id.distribution.plot.grid("radius", "denv", n=4, ax=ax, labels=True)

   ens_id.distribution.plot.preset.radius(shot_noise=True)
   ens_id.distribution.plot.preset.denv()
   ens_id.distribution.plot.preset.joint("radius", "denv")

The same functions work on any values with an explicit volume:
``properties.radius.distribution.vsf``, ``properties.denv.distribution.vef``
and ``distributions.d1`` / ``d2`` / ``vsf_vef``.

For an ensemble, ``ens_id.volume`` is the sum of the volumes of all its
catalogues.

Void shapes
-----------

``properties_.geometry`` holds the shape of each void as a closed triangle
mesh relative to its center (see :doc:`frameworks`). Its derived quantities:

.. code-block:: python

   geometry = ens_id.properties_.geometry

   geometry.volume()             # (n_voids,)
   geometry.effective_radius()   # radius of the sphere with that volume
   geometry.axes()               # (n_voids, 3) semi-axes, largest first
   geometry.axes_directions()    # (n_voids, 3, 3) unit vector of each axis
   geometry.random(1000)         # uniform random points inside each void
   geometry.contains(points)     # which points (one array per void) are inside

The semi-axes are those of the ellipsoid with the same shape tensor (second
moments) as the void, computed exactly; a Monte Carlo estimate with
``random`` converges to them. Voids without a geometry give NaN.

Voronoi geometry
~~~~~~~~~~~~~~~~

The strategy ``voronoi_hull_geometry`` gives each void the convex hull of
the Voronoi cells of its tracers (``properties_.tracers``, e.g. those given
by the void finder). No framework uses it yet; assign it by hand:

.. code-block:: python

   from voidfindertk.core.frameworks.strategies.geometry import (
       voronoi_hull_geometry,
   )
   from voidfindertk.core.voids.properties import Geometry

   vertices, faces = voronoi_hull_geometry(voids, batches=4)
   voids.properties_.geometry = Geometry(vertices=vertices, faces=faces)

The tessellation is computed per void, on its tracers plus their neighbours
up to the farthest void tracer and a margin of ``buffer_separations`` (default
3) mean tracer separations, with positions relative to the center: the
result is the same as with the tessellation of the whole periodic box. A
void whose cells do not close (margin too small) or without tracers gets no
geometry, with a warning.

Plotting a slab
~~~~~~~~~~~~~~~

``geometry.plot.slice`` draws the section of the voids by the plane in the
middle of a slab ``z_range``, spanning the whole box in x and y. Only voids
whose **center** lies in the slab are drawn; sections that cross the edge of
the periodic box appear on both sides. It works on one box, so for an
ensemble plot one catalogue at a time:

.. code-block:: python

   import matplotlib.pyplot as plt

   voids = ens_id.load_member(0)
   z_range = (100, 110)
   fig, ax = plt.subplots()
   voids.box.plot.slice(*z_range, ax=ax, color="lightgray")   # all tracers
   voids.properties_.geometry.plot.slice(                      # sections
       voids.centers_, z_range, voids.box.size, ax=ax, color="tab:red"
   )
   voids.properties_.tracers.plot.slice(                       # void tracers
       voids.centers_, voids.box, z_range, ax=ax, color="tab:blue"
   )
   voids.centers_.plot.slice(z_range, ax=ax, color="k")        # centers (x)

The geometry, the void tracers and the centers are drawn for the same voids:
those whose center lies in the slab. Of their tracers, only those inside
the slab are drawn. Each plot uses the current axes when ``ax`` is not given
and returns it; extra keyword arguments go to ``matplotlib.patches.Polygon``
for the sections (default: filled, ``alpha=0.2``) and to ``ax.scatter`` for
the tracers (default ``s=1``) and the centers (default marker ``"x"``).

``voids.centers_`` is a ``Centers`` property (a vector property that
behaves like the ``(n_voids, 3)`` array); it is not given by frameworks.

Ellipticity
~~~~~~~~~~~

There are several definitions of ellipticity; all are functions of the
semi-axes :math:`a \ge b \ge c` (the size cancels out), so compute the one
you need from ``axes()``:

.. code-block:: python

   a, b, c = geometry.axes().T

   axis_ratio = 1 - c / a
   vide = 1 - ((b**2 + c**2) / (a**2 + b**2)) ** 0.25
   bbks_e = (a - c) / (2 * (a + b + c))
   bbks_p = (a - 2 * b + c) / (2 * (a + b + c))

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Name
     - Formula
     - Meaning
   * - Axis ratio
     - :math:`1 - c/a`
     - 0 for a sphere; compares only the largest and smallest axes.
   * - VIDE
     - :math:`1 - (J_{min}/J_{max})^{1/4}`
     - With the eigenvalues :math:`J` of the inertia tensor; with the
       semi-axes, :math:`1 - ((b^2 + c^2)/(a^2 + b^2))^{1/4}`.
   * - BBKS
     - :math:`e = (a - c)/(2(a + b + c))`,
       :math:`p = (a - 2b + c)/(2(a + b + c))`
     - Two numbers that describe the full shape: :math:`e` how far from a
       sphere, :math:`p` its kind (:math:`p < 0` prolate, :math:`p > 0`
       oblate).

To stack by an ellipticity, group the voids by its bins and pass the groups
to ``stack``:

.. code-block:: python

   edges = np.linspace(0, 0.6, 7)
   groups = [
       np.flatnonzero((axis_ratio >= lo) & (axis_ratio < hi))
       for lo, hi in zip(edges[:-1], edges[1:])
   ]
   by_shape = stats.stack(groups)

The geometry of ``SphereGeometry`` has ellipticity close to 0 by
construction.

Low level: the pair search
--------------------------

Frameworks and ``VoidStatistics`` are built on ``search_batches``, which is
available for custom analyses. It yields ``(batch, counts)`` for every
batch, in the order of ``properties_``; ``counts`` holds the neighbours of
the voids of that batch (``counts.dist``, ``counts.index``, ``counts.xyz``)
in that batch's own box:

.. code-block:: python

   results = []
   for batch, counts in ens_id.search_batches(
       4, r_min=0.0, r_max=40.0, search_type="fixed_scale"
   ):
       results.append(my_reduction(counts, ens_id.mean_density))
       del batch, counts          # release them before the next batch
   results = np.concatenate(results)      # aligned with ens_id.properties_

Turn ``counts`` into something small inside the loop and do not keep it.
Delete the loop variables at the end of each iteration (and avoid
``enumerate`` over the generator): otherwise the previous batch and its
counts stay in memory while the next ones are computed.

With ``search_type="scaled_radius"`` (the default), ``r_min`` and ``r_max``
are in units of each void radius (``properties_.radius``).
