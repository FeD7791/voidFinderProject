Frameworks
==========

.. note::

   Runnable version: :doc:`../notebooks/guide_02_frameworks`.

A framework is the rule that gives voids their properties. Every framework
provides the same properties, computed in this order (later ones may use
earlier ones):

* ``radius``: radius of each void (``Radius``);
* ``denv``: environment density contrast of each void (``DeltaEnv``);
* ``tracers``: indices, in its own box, of the tracers of each void
  (``Tracers``);
* ``velocity``: velocity of each void, an array of shape ``(n_voids, 3)``
  (``Velocity``);
* ``geometry``: shape of each void, a closed triangle mesh (vertices and
  faces) relative to its center (``Geometry``). Volume, effective radius,
  principal axes, ``contains`` and uniform ``random`` points are derived
  from it.

Applying a framework returns a **new** sample of the same kind
(``VoidsSingle`` or ``VoidsEnsemble``); the input is not modified:

.. code-block:: python

   voids_id = framework(voids, batches=4)

``batches`` bounds the memory of the pair searches (per catalogue, for an
ensemble). ``progress=True`` shows a progress bar over the batches of the
shared pair search, for frameworks that have one (such as
``IntegratedDensityFramework``):

.. code-block:: python

   voids_id = framework(voids, batches=4, progress=True)

Properties the framework does not compute are "not available":
NaN (a NaN row per void for ``velocity``), an empty index array per void
for ``tracers``, or empty vertex and face arrays for ``geometry``. Other
properties the input already had are kept.

The applied framework is recorded, with its parameters, and saved with the
sample:

.. code-block:: python

   voids_id.framework
   # FrameworkInfo(name='IntegratedDensityFramework',
   #               parameters={'delta': -0.8, 'bins_scheeme': {...}, ...})

DefaultFramework
----------------

Every ``VoidsSingle`` built without an explicit framework gets the
``DefaultFramework`` on construction: the properties the void finder already
provided in ``extra_`` become properties, **by name**:

.. list-table::
   :header-rows: 1

   * - ``extra_`` entry
     - Property
     - If missing
   * - ``extra_.radius``
     - ``radius``
     - NaN
   * - ``extra_.denv``
     - ``denv``
     - NaN
   * - ``extra_.tracers`` (one index array per void)
     - ``tracers``
     - empty arrays
   * - ``extra_.velocity`` (shape ``(n_voids, 3)``)
     - ``velocity``
     - NaN
   * - (not read: finders do not give it)
     - ``geometry``
     - not available

So, with ``extra_columns={"radius": 3}`` (see :doc:`loading`), the radius
given by the finder is available right away:

.. code-block:: python

   voids.framework.name          # 'DefaultFramework'
   voids.properties_.radius      # column 3 of the centers file

An ensemble built from such catalogues has the ``DefaultFramework`` too.
Properties passed explicitly in ``properties_`` when building a
``VoidsSingle`` are kept; only the missing ones are taken from ``extra_``.
To go back to the finder values after applying another framework:

.. code-block:: python

   from voidfindertk.core.frameworks import DefaultFramework

   voids_default = DefaultFramework()(voids_id)

IntegratedDensityFramework
--------------------------

.. code-block:: python

   import numpy as np

   from voidfindertk.core.binning import BinArray, BinsScheeme
   from voidfindertk.core.frameworks import IntegratedDensityFramework

   bins = BinsScheeme(radial_bins=BinArray(np.linspace(0, 60, 31)))
   framework = IntegratedDensityFramework(bins_scheeme=bins, delta=-0.8)

   ens_id = framework(ens, batches=4)

It computes:

* ``radius``: the largest distance at which the integrated density
  contrast of the void, :math:`\Delta(<r) = N(<r) / (\bar n\,V(r)) - 1`, is
  still below ``delta``. Neighbours are searched up to the last radial bin,
  so the bins must reach beyond the largest expected radius.
* ``denv``: the individual integrated density profiles (radial bins) are
  normalised by each radius, :math:`\Delta(r/R)`. The scale ``kmax`` that
  maximises the entropy of the distribution of :math:`\Delta(k)` over the
  **whole sample** is found, and ``denv`` is each profile at ``kmax``.
* ``tracers``: tracers within the radius of each void.
* ``velocity`` (only with ``velocity_range``): mean velocity of the tracers
  in the shell :math:`k_{min} R < d \le k_{max} R` around each void. NaN
  when the radius is NaN or the shell is empty; without ``velocity_range``,
  NaN for every void.
* ``geometry``: the sphere of the radius of each void, given by 200 points
  on its surface (a convex polyhedron inscribed in it). It is an
  approximation: its volume is about 97 % of the sphere's (strategy
  ``sphere_geometry``, whose ``n_points`` sets the precision).

They come from a single pair search per batch (see
`Sharing a pair search`_): applying the framework searches once. That search
reaches the last radial bin; for the velocity, the voids whose shell goes
beyond it (:math:`k_{max} R` larger than the last bin) are completed with a
shell search (``grispy_shell``) from the last bin to :math:`k_{max} R`, so
the radius is never limited by the velocity shell. The boxes must have
tracer velocities (``v_xyz`` when loading); otherwise it fails.

.. code-block:: python

   framework = IntegratedDensityFramework(
       bins_scheeme=bins, delta=-0.8, velocity_range=(0.8, 1.2)
   )
   ens_id = framework(ens, batches=4)
   ens_id.properties_.velocity          # (n_voids, 3)

:math:`\bar n` is ``voids.mean_density``: for an ensemble, the density of
the whole ensemble, and ``kmax`` is a single scale for all its catalogues.

Parameters:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Parameter
     - Meaning
   * - ``bins_scheeme``
     - Its ``radial_bins`` set the profiles used for ``denv`` and the extent
       of the radius search. Required.
   * - ``delta``
     - Integrated density contrast that defines the radius (default -0.8).
   * - ``k_bins``
     - Scales (in units of the radius) where the entropy is evaluated
       (default ``np.arange(1, 2.5, 0.01)``).
   * - ``discretization_bins``
     - Bins of :math:`\Delta` used to compute the entropy at each scale
       (default ``np.arange(-0.8, 1, 0.1)``).
   * - ``velocity_range``
     - Shell ``(k_min, k_max)``, in units of the radius, where the void
       velocity is measured, e.g. ``(0.8, 1.2)``. Default ``None``: no
       velocity.

The entropy analysis
~~~~~~~~~~~~~~~~~~~~

How ``denv`` was obtained is stored inside the property:

.. code-block:: python

   analysis = ens_id.properties_.denv.entropy_analysis

   analysis.kmax, analysis.entropymax
   analysis.entropy, analysis.k_bins       # entropy at each scale
   analysis.threshold_radius               # radius of each void
   analysis.integrated_delta               # (n_voids, n_bins) individual profiles
   analysis.dist                           # radial positions of those profiles
   analysis.norm_profiles                  # splines of Delta(r / R), rebuilt on demand

   analysis.plot.entropy()
   analysis.plot.normalized_delta_profiles()

It describes the sample ``denv`` was computed on: filtering the voids keeps
it unchanged. It is saved with ``io.save_ensemble``.

Saving the result
-----------------

Properties and the framework are saved with the ensemble:

.. code-block:: python

   io.save_ensemble(ens_id, "data/my_ensemble_id")
   ens_id = io.read_ensemble("data/my_ensemble_id", cosmo=cosmo)

How frameworks are organised
----------------------------

A framework is the set of strategies that characterises it: one per
property. The package ``voidfindertk.core.frameworks`` keeps the frameworks
at its top level and their strategies in ``strategies``, with one
subpackage per property and one module per method:

.. code-block:: text

   frameworks/
       framework_abc.py                  FrameworksABC
       shared_counts.py                  SharedCounts
       default_framework.py              DefaultFramework
       integrated_density_framework.py   IntegratedDensityFramework (+ its shared search)
       strategies/
           radius/integrated_delta.py    integrated_delta_radius
           denv/entropy.py               DeltaEnvCalculator, EntropyAnalysis
           tracers/within_radius.py      tracers_within_radius, find_tracers
           velocity/within_radius_range.py  mean_velocity_within_radius_range
           geometry/sphere.py            sphere_geometry
           geometry/voronoi_hull.py      voronoi_hull_geometry

A new framework can combine existing strategies with new ones; a new
strategy goes in the subpackage of its property.

Writing a framework
-------------------

Subclass ``FrameworksABC`` and override the properties you compute. Each
method receives the sample (with the properties computed so far) and
``batches``, and returns the property. Write it with ``voids.batches`` /
``voids.search_batches`` (or ``VoidStatistics``) so it works on single
catalogues and ensembles alike, and normalise with ``voids.mean_density`` /
``voids.volume``:

.. code-block:: python

   import attrs
   import numpy as np

   from voidfindertk.core.frameworks.framework_abc import FrameworksABC
   from voidfindertk.core.voids.properties import DeltaEnv, Radius

   @attrs.define
   class ScaledRadius(FrameworksABC):
       """Finder radius times a constant factor."""

       factor: float = 1.0

       def radius(self, voids, batches=1):
           values = [
               self.factor * np.asarray(batch.extra_.radius)
               for batch in voids.batches(batches)
           ]
           return Radius(radius=np.concatenate(values))

   scaled = ScaledRadius(factor=2.0)(ens)
   scaled.framework   # FrameworkInfo(name='ScaledRadius', parameters={'factor': 2.0})

The ``attrs`` fields of the framework are recorded as its parameters; they
must be numbers, strings, arrays, ``BinArray`` or ``BinsScheeme``
(otherwise override ``parameters()``).

Sharing a pair search
~~~~~~~~~~~~~~~~~~~~~

When several properties come from the same pair search, run it once with a
``SharedCounts``:

1. Subclass ``SharedCounts``: ``_run()`` does the search over
   ``self.voids`` (with ``self.batches``) and returns what the properties
   need; add one method per property that takes it from ``self.results()``.
   For a progress bar, create it with ``bar = self.progress_bar()``, call
   ``bar.update(1)`` after each batch and ``bar.close()`` at the end (it
   stays hidden unless ``progress`` is requested).
2. Return it from the framework's ``shared_counts(voids, batches)``.
3. Give the property methods a ``shared=None`` argument: use it when given
   (``shared.check(voids)`` verifies it belongs to that sample), otherwise
   build a new one.

``framework(voids)`` builds one ``SharedCounts`` per application and passes
it to every property method, so the search runs once. The search is lazy
(nothing runs until a property asks) and its results live only in that
object, so the framework keeps no state. A property method called on its own
still works: it builds its own ``SharedCounts``. Frameworks that share
nothing need none of this (``shared_counts`` returns ``None`` by default and
their methods are called without ``shared``).

.. code-block:: python

   from types import SimpleNamespace

   from voidfindertk.core.frameworks import SharedCounts

   @attrs.define
   class NeighbourCounts(SharedCounts):
       """Neighbours within r_max, searched once."""

       r_max: float = attrs.field(kw_only=True)

       def _run(self):
           n = []
           for batch, counts in self.voids.search_batches(
               self.batches, r_min=0.0, r_max=self.r_max,
               search_type="fixed_scale",
           ):
               n.append([len(d) for d in counts.dist])
               del batch, counts
           return SimpleNamespace(n=np.concatenate(n))

       def radius(self):
           return self.results().n

       def denv(self):
           return self.results().n

   @attrs.define
   class CountsFramework(FrameworksABC):
       """Toy framework: two properties from one search."""

       r_max: float = 20.0

       def shared_counts(self, voids, batches):
           return NeighbourCounts(voids, batches, r_max=self.r_max)

       def _shared(self, voids, batches, shared):
           if shared is None:
               return self.shared_counts(voids, batches)
           shared.check(voids)
           return shared

       def radius(self, voids, batches=1, shared=None):
           n = self._shared(voids, batches, shared).radius()
           return Radius(radius=np.cbrt(n))            # any rule

       def denv(self, voids, batches=1, shared=None):
           n = self._shared(voids, batches, shared).denv()
           return DeltaEnv(denv=n / voids.mean_density)

   out = CountsFramework()(ens)       # one search for radius and denv

Several properties can also share a search when computed one by one:

.. code-block:: python

   fw = IntegratedDensityFramework(bins_scheeme=bins)
   shared = fw.shared_counts(ens, batches=4)
   radius = fw.radius(ens, shared=shared)      # runs the search
   tracers = fw.tracers(ens, shared=shared)    # reuses it

``IntegratedDensityFramework`` works this way: ``radius``, ``denv`` and
``tracers`` come from one fixed-scale search per batch
(``IntegratedDensityCounts``).
