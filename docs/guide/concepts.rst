Concepts
========

This page explains the ideas behind the API. The following pages show how
to use it.

Samples: single, ensemble and batches
-------------------------------------

There are three different things that are easy to confuse:

.. list-table::
   :header-rows: 1
   :widths: 15 40 20 25

   * - Concept
     - What it is
     - Volume
     - Class
   * - **Single**
     - One void catalogue found in one periodic box.
     - ``box.size ** 3``
     - ``VoidsSingle``
   * - **Ensemble**
     - Many catalogues (e.g. realisations of a simulation) treated as one
       sample.
     - sum over catalogues
     - ``VoidsEnsemble``
   * - **Batch**
     - A piece of a single catalogue, only used to bound memory during the
       pair search.
     - *not a catalogue*
     - a ``VoidsSingle``, produced by ``batches(n)``

Both ``VoidsSingle`` and ``VoidsEnsemble`` implement ``VoidsABC``, so they
offer the same interface:

* ``len(voids)``: number of voids.
* ``voids.volume``, ``voids.n_tracers``, ``voids.mean_density``
  (``n_tracers / volume``), ``voids.n_catalogues``.
* ``voids.catalogue_id``: for each void, the catalogue it comes from
  (all zeros for a single catalogue).
* ``voids.properties_``: per-void properties (radius, denv, tracers, ...).
* ``voids.framework``: the framework that gave those properties.
* ``voids.filter_by_index(index)``: a new sample keeping only some voids.
* ``voids.batches(n)`` and ``voids.search_batches(n, ...)``: memory-bounded
  iteration and pair search.

Ensembles are loaded on demand
------------------------------

An ensemble does **not** keep its catalogues in memory. It keeps:

* how to load each member (a *source*, e.g. the paths of its text files);
* a small description of each member (number of voids, volume, number of
  tracers);
* which voids of each member belong to the sample (filtering only changes
  this, nothing is read);
* the per-void properties of the whole sample, already concatenated.

Boxes are read from disk only when they are needed (``load_member``,
``batches``), **one box at a time**. An ensemble can be saved to a folder
and read back instantly, without reading any box (see :doc:`loading`).

Properties of an ensemble are the source of truth: they are never written
back to the members. When a member is loaded it receives its slice of the
ensemble properties.

Normalisation
-------------

Quantities of the whole sample are always normalised with the sample, never
with a batch:

* densities with ``voids.mean_density``;
* the void size / environment functions with ``voids.volume``.

A batch keeps the full box of its catalogue, so it is valid to search pairs
on it, but it is not a catalogue: its volume must never be accumulated.

.. note::

   An ensemble is treated as a single sample: its ``mean_density`` (total
   tracers over total volume) normalises every void, whatever catalogue it
   comes from. This assumes all catalogues have, on average, the same tracer
   density, which holds for realisations of the same set-up. It is not
   checked.

The pair search does not live in the voids
------------------------------------------

Searching the tracers around every void is the expensive step. Its result
(distances and indices of the neighbours) is never stored in the voids: it
is computed batch by batch, turned into what is needed (profiles, radii)
and discarded. This is what keeps memory bounded for large samples. In
practice, frameworks and ``VoidStatistics`` do it for you.

Frameworks give the properties
------------------------------

A *framework* is the rule that defines the properties of a void:

* ``radius``: the radius of each void;
* ``denv``: the environment density contrast of each void;
* ``tracers``: indices (in its own box) of the tracers of each void.

Applying a framework to a sample returns a **new** sample of the same kind
with those properties and with ``voids.framework`` recording the framework
name and its parameters. Properties a framework does not compute are "not
available": NaN, or an empty index array per void for ``tracers``.

Every void is born with the ``DefaultFramework``, which takes the properties
the void finder already gave in ``extra_`` (``extra_.radius``,
``extra_.denv``, ``extra_.tracers``).

Statistics: individual sums, stacking by indices
-------------------------------------------------

``VoidStatistics`` runs the pair search once and keeps, for every void, its
**binned sums**: number of tracers per radial bin, sums of velocities and of
squared velocities, counts in (mu, s) and (sigma, pi) cells. Sums are
additive, so the sums of any group of voids are the sum of their individual
sums. From those sums:

* the profile of each void (``single()``);
* stacked profiles of any grouping (``stack(indexes)``), for example by
  radius or denv bins (``stacked()``, by ``properties_.bins``) or by catalogue.

Stacking can be repeated with different groupings without searching again.
