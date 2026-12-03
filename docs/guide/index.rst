User guide
==========

This guide explains how to use the void containers, frameworks and
statistics of ``voidfindertk``: from loading void catalogues stored as text
files to computing stacked profiles.

The workflow has three stages:

.. code-block:: text

   text files ──►  voids sample  ──►  framework  ──►  voids sample  ──►  statistics
   (tracers,       VoidsSingle or     radius, denv,    with properties    profiles per
    centers)       VoidsEnsemble      tracers                             void, stacked

1. **Build a sample of voids.** A :ref:`single catalogue <guide-single>`
   (``VoidsSingle``) or :ref:`many catalogues treated as one sample
   <guide-ensemble>` (``VoidsEnsemble``).
2. **Apply a framework.** A framework is the rule that gives voids their
   properties (radius, environment density contrast, tracers).
3. **Compute statistics.** Individual profiles of every void, stacked
   profiles by property bins, void size and environment functions.

The same code works on a single catalogue and on an ensemble of hundreds of
catalogues: everything is written against the common interface of both.

.. toctree::
   :maxdepth: 2

   concepts
   loading
   frameworks
   statistics
   workflow
   adapting_void_finder
   adapting_void_finder_es

Runnable notebooks
------------------

The same content as Jupyter notebooks, ready to run: each one writes small
synthetic catalogues in a temporary folder, so it works out of the box.
Point ``DATA`` to your own folder to run it on your catalogues. They live in
``docs/notebooks``.

.. toctree::
   :maxdepth: 1

   ../notebooks/guide_01_loading
   ../notebooks/guide_02_frameworks
   ../notebooks/guide_03_statistics
   ../notebooks/guide_04_workflow
