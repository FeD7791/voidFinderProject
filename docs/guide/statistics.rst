Statistics
==========

.. note::

   Runnable version: :doc:`../notebooks/guide_03_statistics`.

Void profiles
-------------

``VoidStatistics`` searches the tracers around every void once (batch by
batch) and keeps the binned sums of every void. The bins say what is
computed:

.. code-block:: python

   import numpy as np

   from voidfindertk.core.binning import BinArray, BinsProperties, BinsScheeme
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

Stack by bins of one or more properties:

.. code-block:: python

   stacked = stats.stacked(BinsProperties(
       radius=BinArray([10, 14, 18, 25]),
       denv=BinArray(np.linspace(-1, 1, 5)),
   ))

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
       shape ``(n_voids, 3)``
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

The void size function (VSF) and void environment function (VEF) are
normalised by the volume of the sample, which is passed explicitly:

.. code-block:: python

   vsf = ens_id.properties_.radius.distribution(
       BinArray(np.geomspace(8, 30, 8)), volume=ens_id.volume
   )
   vsf.vsf, vsf.err_pos, vsf.err_neg, vsf.bins     # log10 values, valid bins only
   vsf.plot()

   vef = ens_id.properties_.denv.distribution(
       BinArray(np.linspace(-1, 1, 6)), volume=ens_id.volume
   )

For an ensemble, ``ens_id.volume`` is the sum of the volumes of all its
catalogues.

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
