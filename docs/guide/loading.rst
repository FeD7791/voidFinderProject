Loading voids
=============

.. note::

   Runnable version: :doc:`../notebooks/guide_01_loading`.

This page shows how to build void samples from text files: one catalogue
(``VoidsSingle``) or many catalogues treated as one sample
(``VoidsEnsemble``).

Every example uses a cosmology, which ``voidfindertk.io.read_table``
requires:

.. code-block:: python

   import numpy as np

   from voidfindertk import io
   from voidfindertk.core.catalogue import VFTKCosmology

   cosmo = VFTKCosmology.from_dict({
       "Om0": 0.285, "Ode0": 0.715, "H0": 69.5,
       "sigma8": 0.828, "ns": 0.9632, "Ob0": 0.045,
   })

Input files
-----------

Each catalogue is made of two text tables:

* **Tracers** of the periodic box: positions and, optionally, velocities
  and masses. It is read with ``io.read_table``, so any layout accepted by
  ``pandas.read_table`` works (whitespace, commas, tabs...).
* **Void centers**: ``x y z`` in the first three columns by default, plus
  any other columns the void finder wrote (radius, number of particles...).
  It is read with ``io.read_centers``: columns separated by commas and/or
  whitespace, lines starting with ``#`` are comments.

.. _guide-single:

A single catalogue
------------------

With ``RawSource``
~~~~~~~~~~~~~~~~~~

``io.RawSource`` describes how to read one catalogue; ``load()`` reads it:

.. code-block:: python

   source = io.RawSource(
       tracers="data/tracers_000.txt",
       centers="data/voids_000.txt",
       box_size=1000.0,                  # side of the periodic box
       cosmo=cosmo,
       method="my_finder",               # name of the void finder
       xyz=(0, 1, 2),                    # tracer position columns (default)
       v_xyz=(3, 4, 5),                  # tracer velocity columns (optional)
       extra_columns={"radius": 3},      # other center columns (optional)
   )
   voids = source.load()                 # VoidsSingle

Options for the files:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Situation
     - What to pass
   * - Tracers separated by commas / tabs
     - ``tracers_kwargs={"sep": ","}`` / ``{"sep": "\t"}``
   * - Tracer file with a header row
     - ``tracers_kwargs={"skiprows": 1}`` (``header`` cannot be used:
       ``read_table`` always uses ``header=None``)
   * - Tracer columns with names
     - ``tracers_kwargs={"names": ["x", "y", "z", "vx", "vy", "vz"]}`` and
       ``xyz=("x", "y", "z")``
   * - Centers not in the first three columns
     - ``centers_kwargs={"usecols": [1, 2, 3]}``
   * - Centers file with a header without ``#``
     - ``centers_kwargs={"skiprows": 1}``
   * - Keep other columns of the centers file
     - ``extra_columns={"radius": 3, "n_part": 4}``

``extra_columns`` is read only when you give it. The columns end up in
``voids.extra_`` (``voids.extra_.n_part``). Columns named like a framework
property (``radius``, ``denv``) also become that property through the
``DefaultFramework`` (see :doc:`frameworks`).

By hand
~~~~~~~

The same, step by step:

.. code-block:: python

   from voidfindertk.core.voids.periodic import VoidsSingle

   catalogue = io.read_table("data/tracers_000.txt", name="box_000", cosmo=cosmo)
   box = catalogue.to_box(size=1000.0, xyz=[0, 1, 2], v_xyz=[3, 4, 5])
   centers = io.read_centers("data/voids_000.txt")

   voids = VoidsSingle(
       method="my_finder",
       box=box,
       centers_=centers,
       extra_={"radius": io.read_columns("data/voids_000.txt", {"radius": 3})["radius"]},
   )

.. warning::

   ``box_size`` must be the real side of the box. ``RawSource`` converts it
   to ``float``; when building a ``Box`` by hand, pass a ``float``
   (``1000.0``), otherwise the size is inferred from the tracer positions.

What a sample offers
~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   len(voids)               # number of voids
   voids.volume             # box.size ** 3
   voids.n_tracers          # number of tracers
   voids.mean_density       # n_tracers / volume
   voids.centers_           # (n_voids, 3)
   voids.extra_             # raw finder output
   voids.properties_        # radius, denv, tracers, ...
   voids.framework          # FrameworkInfo(name='DefaultFramework', ...)

Filtering
~~~~~~~~~

``filter_by_index`` returns a new sample; the volume does not change (voids
are removed, not volume):

.. code-block:: python

   idx = voids.properties_.radius.filter_by_range((15.0, np.inf))
   big = voids.filter_by_index(idx)

Integer indices and boolean masks are accepted.

.. _guide-ensemble:

Many catalogues: ``VoidsEnsemble``
----------------------------------

Pairing the files
~~~~~~~~~~~~~~~~~

``io.raw_ensemble`` pairs the tracer file ``i`` with the centers file ``i``
**by position**. Pair them by name rather than relying on ``sorted()``
(which puts ``cat_10`` before ``cat_2``):

.. code-block:: python

   import pathlib, re

   def key(path):                      # catalogue number in the file name
       return int(re.search(r"(\d+)", path.stem).group(1))

   tracers = {key(p): p for p in pathlib.Path("data").glob("tracers_*.txt")}
   centers = {key(p): p for p in pathlib.Path("data").glob("voids_*.txt")}
   if tracers.keys() != centers.keys():
       raise ValueError(f"Unpaired catalogues: {tracers.keys() ^ centers.keys()}")
   ids = sorted(tracers)

Building and saving
~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   ens = io.raw_ensemble(
       [tracers[i] for i in ids],
       [centers[i] for i in ids],
       box_size=1000.0,            # one value for all, or one per catalogue
       cosmo=cosmo,
       method="my_finder",
       v_xyz=(3, 4, 5),
       extra_columns={"radius": 3},
   )                               # every RawSource option is accepted
   io.save_ensemble(ens, "data/my_ensemble")

``raw_ensemble`` reads every catalogue **once**, one at a time, to record
its size; this is slow for many large boxes. Save the result and, from then
on, open it instantly:

.. code-block:: python

   ens = io.read_ensemble("data/my_ensemble", cosmo=cosmo)   # reads no box

The saved folder holds ``manifest.json`` (paths of the files, description
of each member, framework, structure of the properties) and ``arrays.npz``
(selections and property values). The text files are referenced, not
copied, with absolute paths: moving them breaks the saved ensemble.

.. tip::

   Try a few catalogues first (``ids[:3]``) and look at one member
   (``ens.load_member(0)``) to check columns and box size before processing
   hundreds.

Using an ensemble
~~~~~~~~~~~~~~~~~

An ensemble offers the same interface as a single catalogue:

.. code-block:: python

   len(ens)               # voids of all catalogues
   ens.volume             # sum of the box volumes
   ens.mean_density       # total tracers / total volume
   ens.catalogue_id       # catalogue of each void: [0, 0, ..., 1, 1, ...]
   ens.properties_        # concatenated properties, in catalogue order

   idx = ens.properties_.radius.filter_by_range((15.0, np.inf))
   big = ens.filter_by_index(idx)      # reads nothing; keeps every catalogue

   member = ens.load_member(0)         # VoidsSingle, reads one catalogue

Indices given to ``filter_by_index`` refer to the concatenated voids. The
result is grouped by catalogue and keeps every catalogue, even an empty
one, so its volume does not change.

Batches
-------

``batches(n)`` yields ``VoidsSingle`` pieces, in the same order as
``properties_``. For an ensemble, each catalogue is loaded, split in up to
``n`` batches and released before loading the next one. Every batch keeps
the full box of its catalogue. You rarely need it directly: frameworks and
statistics take a ``batches`` argument and iterate for you. Increase it
when a single catalogue does not fit in memory during the pair search.
