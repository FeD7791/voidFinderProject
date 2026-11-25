Complete workflow
=================

.. note::

   Runnable version: :doc:`../notebooks/guide_04_workflow`.

From hundreds of catalogues in text files to stacked profiles. Each step is
explained in the previous pages; this page puts them together.

The example assumes, for every catalogue ``NNN``:

* ``data/tracers_NNN.txt``: ``x y z vx vy vz`` of the tracers of a periodic
  box of side 1000;
* ``data/voids_NNN.txt``: ``x y z radius`` of the voids found in that box.

1. Build the ensemble (once)
----------------------------

.. code-block:: python

   import pathlib, re

   import numpy as np

   from voidfindertk import io
   from voidfindertk.core.catalogue import VFTKCosmology

   cosmo = VFTKCosmology.from_dict({
       "Om0": 0.285, "Ode0": 0.715, "H0": 69.5,
       "sigma8": 0.828, "ns": 0.9632, "Ob0": 0.045,
   })

   def key(path):
       return int(re.search(r"(\d+)", path.stem).group(1))

   data = pathlib.Path("data")
   tracers = {key(p): p for p in data.glob("tracers_*.txt")}
   centers = {key(p): p for p in data.glob("voids_*.txt")}
   ids = sorted(tracers)

   ens = io.raw_ensemble(
       [tracers[i] for i in ids], [centers[i] for i in ids],
       box_size=1000.0, cosmo=cosmo, method="my_finder",
       v_xyz=(3, 4, 5),
       extra_columns={"radius": 3},     # finder radius -> properties_.radius
   )
   io.save_ensemble(ens, "data/ensemble_raw")

From now on, open it without reading any box:

.. code-block:: python

   ens = io.read_ensemble("data/ensemble_raw", cosmo=cosmo)

At this point ``ens.framework`` is the ``DefaultFramework`` and
``ens.properties_.radius`` holds the radius given by the finder (see
:doc:`frameworks`).

2. Apply a framework (once)
---------------------------

.. code-block:: python

   from voidfindertk.core.frameworks import (
       EntropyDenv, Framework, IntegratedDeltaRadius, SphereGeometry,
       TracersWithinRadius,
   )

   framework = Framework(
       radius=IntegratedDeltaRadius(r_max=60, delta=-0.8),
       denv=EntropyDenv(),
       tracers=TracersWithinRadius(),
       geometry=SphereGeometry(),
   )
   ens_id = framework(ens, batches=4)
   io.save_ensemble(ens_id, "data/ensemble_id")

``ens_id`` has the radius, ``denv``, tracers and geometry given by those
strategies (its velocity is not available), and the entropy analysis in
``ens_id.properties_.denv.entropy_analysis``. Choose an ``r_max`` that
reaches beyond the largest radius you expect.

3. Select voids
---------------

.. code-block:: python

   ens_id = io.read_ensemble("data/ensemble_id", cosmo=cosmo)

   radius = ens_id.properties_.radius
   valid = radius.filter_by_range((10.0, np.inf))   # also drops NaN radii
   sample = ens_id.filter_by_index(valid)           # reads nothing

4. Statistics
-------------

.. code-block:: python

   from voidfindertk.core.binning import BinsProperties
   from voidfindertk.core.voids.stats import VoidStatistics

   bins = BinsScheeme(
       radial_bins=BinArray(np.linspace(0, 60, 31)),
       mu_s_bins=(BinArray(np.linspace(-1, 1, 11)), BinArray(np.linspace(0, 60, 16))),
   )
   stats = VoidStatistics(bins_scheeme=bins)(sample, batches=4)

   single = stats.single()                         # one profile per void
   stacked = stats.stacked(BinsProperties(
       radius=BinArray([10, 15, 20, 30]),
       denv=BinArray(np.linspace(-1, 1, 5)),
   ))
   per_catalogue = stats.stack([
       np.flatnonzero(stats.catalogue_id == i) for i in range(sample.n_catalogues)
   ])

   vsf = sample.properties_.radius.distribution(
       BinArray(np.geomspace(10, 40, 10)), volume=sample.volume
   )

``stats`` keeps the sums of every void: stack again with other bins or
groupings at no extra cost.

Checklist
---------

* Pair the tracer and centers files by catalogue number, not by sorting.
* Check one catalogue first: ``ens.load_member(0)``.
* Save the ensemble after building it and after applying a framework.
* Normalise with the sample: ``volume=sample.volume`` for the VSF / VEF.
* Raise ``batches`` if a single catalogue does not fit in memory during the
  pair search.
* All catalogues of an ensemble are assumed to have the same mean tracer
  density.
