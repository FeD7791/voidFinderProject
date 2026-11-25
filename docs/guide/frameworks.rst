Frameworks
==========

.. note::

   Runnable version: :doc:`../notebooks/guide_02_frameworks`.

A framework is the rule that gives voids their properties. Every sample has
the same five properties:

* ``radius``: radius of each void (``Radius``);
* ``denv``: environment density contrast of each void (``DeltaEnv``);
* ``tracers``: indices, in its own box, of the tracers of each void
  (``Tracers``);
* ``velocity``: velocity of each void, an array of shape ``(n_voids, 3)``
  (``Velocity``);
* ``geometry``: shape of each void, a closed triangle mesh (vertices and
  faces) relative to its center (``Geometry``).

Strategies
----------

A **strategy** computes ONE property. It is built with the settings it
needs and called on a sample (``VoidsSingle`` or ``VoidsEnsemble``); it
runs the pair search it needs itself and returns the property:

.. code-block:: python

   from voidfindertk.core.frameworks import IntegratedDeltaRadius

   radius = IntegratedDeltaRadius(r_max=60, delta=-0.8)
   radius(voids, batches=4)          # Radius of every void

``batches`` bounds the memory of the pair search (per catalogue, for an
ensemble). A strategy may use properties the sample already has (e.g. the
tracers within the radius need ``voids.properties_.radius``).

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Strategy
     - Property
     - What it computes
   * - ``IntegratedDeltaRadius(r_max, delta=-0.8)``
     - radius
     - Largest distance at which the integrated density contrast
       :math:`\Delta(<r) = N(<r) / (\bar n\,V(r)) - 1` is still below
       ``delta``, searched up to ``r_max`` (NaN if it never is).
   * - ``EntropyDenv(k_bins, discretization_bins)``
     - denv
     - :math:`\Delta(<kR)` of every void at the scales ``k`` of ``k_bins``
       (in units of its radius); ``denv`` is the contrast at the scale
       ``kmax`` that maximises the entropy of its distribution over the
       **whole sample** (see `The entropy analysis`_). Uses the radius.
   * - ``TracersWithinRadius()``
     - tracers
     - Tracers within the radius of each void. Uses the radius.
   * - ``MeanVelocityInShell(radius_range=(0.8, 1.2))``
     - velocity
     - Mean velocity of the tracers in the shell
       :math:`k_{min} R < d \le k_{max} R`. Uses the radius; needs tracer
       velocities in the boxes (``v_xyz`` when loading).
   * - ``SphereGeometry(n_points=200)``
     - geometry
     - The sphere of the radius, given by ``n_points`` on its surface (an
       approximation: about 97 % of the volume with 200 points). Uses the
       radius.
   * - ``VoronoiHullGeometry(buffer_separations=3)``
     - geometry
     - Convex hull of the Voronoi cells of the tracers of each void. Uses
       the tracers (see :doc:`statistics`).
   * - ``FromExtra(property_name)``
     - any
     - The property as given by the void finder in ``extra_``.
   * - ``NotAvailable(property_name)``
     - any
     - "Not available": NaN (a NaN row per void for ``velocity``), empty
       index arrays (``tracers``) or empty arrays (``geometry``).

Voids with a NaN radius get NaN (or empty) values in the strategies that
use the radius. :math:`\bar n` is ``voids.mean_density``: for an ensemble,
the density of the whole ensemble.

Framework
---------

A ``Framework`` is the set of strategies that characterises it, one per
property; the ones not given are ``NotAvailable``:

.. code-block:: python

   import numpy as np

   from voidfindertk.core.frameworks import (
       EntropyDenv, Framework, IntegratedDeltaRadius, MeanVelocityInShell,
       SphereGeometry, TracersWithinRadius,
   )

   framework = Framework(
       radius=IntegratedDeltaRadius(r_max=60, delta=-0.8),
       denv=EntropyDenv(),
       tracers=TracersWithinRadius(),
       velocity=MeanVelocityInShell(radius_range=(0.8, 1.2)),
       geometry=SphereGeometry(),
   )
   ens_id = framework(ens, batches=4)

Applying it calls each strategy in the order of the properties above
(radius, denv, tracers, velocity, geometry) on a sample that holds the
properties computed so far, so later strategies use the **new** radius. It
returns a **new** sample of the same kind with only these five properties
(properties the input had are not kept: add any other one afterwards); the
input is not modified. Each strategy runs its own pair search.

The name of the framework is the union of the names of its strategies, and
it is recorded, with the parameters of every strategy, in the processed
sample:

.. code-block:: python

   ens_id.framework.name
   # 'IntegratedDeltaRadius+EntropyDenv+TracersWithinRadius+MeanVelocityInShell+SphereGeometry'
   ens_id.framework.parameters["radius"]
   # {'strategy': 'IntegratedDeltaRadius',
   #  'parameters': {'r_max': 60.0, 'delta': -0.8}}

Properties from the void finder
-------------------------------

Every ``VoidsSingle`` built without an explicit framework takes, on
construction, the properties the void finder already provided in
``extra_``, **by name**, and records the framework as ``"DefaultFramework"``:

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

An ensemble built from such catalogues has them too. Properties passed
explicitly in ``properties_`` when building a ``VoidsSingle`` are kept;
only the missing ones are taken from ``extra_``. To read the finder values
again (e.g. inside a framework), use ``FromExtra``:

.. code-block:: python

   from voidfindertk.core.frameworks import FromExtra

   finder_radius = FromExtra("radius")(ens_id)

The entropy analysis
--------------------

How ``EntropyDenv`` obtained ``denv`` is stored inside the property, with
the contrasts in units of the radius:

.. code-block:: python

   analysis = ens_id.properties_.denv.entropy_analysis

   analysis.kmax, analysis.entropymax
   analysis.entropy, analysis.k_bins       # entropy at each scale
   analysis.integrated_delta               # (n_voids, n_k) Delta(<k R) of each void
   analysis.dist                           # the scales k (= k_bins)

   analysis.plot.entropy()
   analysis.plot.normalized_delta_profiles()

``kmax`` is a single scale for the whole sample (all the catalogues of an
ensemble). Scales where the entropy is undefined (e.g. at ``k = 1``, where
every contrast is the radius threshold) are ignored; if no void has a
radius, ``kmax`` and every ``denv`` are NaN. The analysis describes the
sample ``denv`` was computed on: filtering the voids keeps it unchanged. It
is saved with ``io.save_ensemble``.

Saving the result
-----------------

Properties and the framework are saved with the ensemble:

.. code-block:: python

   io.save_ensemble(ens_id, "data/my_ensemble_id")
   ens_id = io.read_ensemble("data/my_ensemble_id", cosmo=cosmo)

How frameworks are organised
----------------------------

.. code-block:: text

   frameworks/
       framework.py                      Framework
       strategy_abc.py                   StrategyABC
       default_framework.py              properties from extra_ on construction
       strategies/
           not_available.py              NotAvailable
           from_extra.py                 FromExtra
           radius/integrated_delta.py    IntegratedDeltaRadius
           denv/entropy_denv.py          EntropyDenv
           denv/entropy.py               DeltaEnvCalculator, EntropyAnalysis
           tracers/within_radius.py      TracersWithinRadius
           velocity/within_radius_range.py  MeanVelocityInShell
           geometry/sphere.py            SphereGeometry
           geometry/voronoi_hull.py      VoronoiHullGeometry

A strategy goes in the subpackage of its property, next to the functions it
uses.

Writing a strategy
------------------

Subclass ``StrategyABC``: declare the settings as ``attrs`` fields and
implement ``compute(voids, batches)``, returning the property. Calling the
strategy validates ``voids`` and ``batches`` and then calls ``compute``.
Write it with ``voids.batches`` / ``voids.search_batches`` so it works on
single catalogues and ensembles alike, and normalise with
``voids.mean_density`` / ``voids.volume``:

.. code-block:: python

   import attrs
   import numpy as np

   from voidfindertk.core.frameworks import Framework, StrategyABC
   from voidfindertk.core.voids.properties import Radius

   @attrs.define
   class ScaledRadius(StrategyABC):
       """Finder radius times a constant factor."""

       factor: float = 1.0

       def compute(self, voids, batches):
           values = [
               self.factor * np.asarray(batch.extra_.radius)
               for batch in voids.batches(batches)
           ]
           return Radius(radius=np.concatenate(values))

   ScaledRadius(factor=2.0)(ens)                      # alone
   Framework(radius=ScaledRadius(factor=2.0))(ens)    # in a framework

The ``attrs`` fields of a strategy are recorded as its parameters; they must
be numbers, strings, tuples, arrays, ``BinArray`` or ``BinsScheeme``
(otherwise override ``parameters()``).
