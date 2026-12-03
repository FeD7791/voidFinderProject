.. _guide-adapting:

Adapting a void finder
======================

Instructions to add a new void finder to the toolkit, meant to be used as a
prompt for an assistant (Claude Code) or as a manual checklist. Replace the
variables in the header before using it.
Spanish version: :ref:`guide-adapting-es`.

.. code-block:: text

   Instructions: Adapting a Void Finder to VoidFinderToolkit

   Variables:
     VF        = <short name of the void finder, e.g. versus>
     CLASS     = <class name, e.g. VersusVoidFinder>
     VF_REPO   = <public fork of the void finder, e.g. https://github.com/FeD7791/VFTK-VERSUS>
     PRIOR_REF = <previous implementation to review, if any>

   Repositories:
     - Target (toolkit):     /home/jorgefederico/voidFinderProject   (current branch; do not touch main)
     - Image builder:        /home/jorgefederico/vftk_images_project
     - Void finder code:     VF_REPO (own fork; tagged to pin the version)
     - Prior implementation: PRIOR_REF (read only; reference, not copied)

   Python environments:
     - Toolkit: conda env `vftk_env` (~/miniconda3/envs/vftk_env/bin/python)
     - Image builder: needs attrs and google-api-python-client
       (create a venv in the scratchpad if `uv` is not available)

   ----------------------------------------------------------------------------
   1. Analysis (before writing code)
   ----------------------------------------------------------------------------
     - Read voidfindertk/core/finders/vfinder_abc.py (VoidFinderABC / FileBasedVoidFinderABC).
     - Read at least two already adapted finders as style reference
       (pylians, epaillasvf, avism) and their tests.
     - From VF_REPO determine:
         a) Inputs: parameters of the constructor and of the search method.
         b) Usage: how data is passed and how it runs (Python API, CLI, binary).
         c) Output: which attributes/files it produces, units and conventions.
         d) Mapping to VoidFinderABC: centers, tracers_in_voids, extra (at least radius).
     - If PRIOR_REF exists: assess what it meets and what not from these
       rules, and what is worth keeping (e.g. a validated conversion).

   ----------------------------------------------------------------------------
   2. Void finder class (voidfindertk/VF/_VF.py)
   ----------------------------------------------------------------------------
     - attrs class: @attrs.define(repr=False, kw_only=True), inheriting from
       FileBasedVoidFinderABC (or VoidFinderABC if it uses no files).
     - Attributes:
         - Those inherited from vfinder_abc.py (environment, workdir, ...).
         - One per native parameter of the void finder, with its NATIVE NAME,
           private with alias and a read-only @property
           (e.g. _cellsize = attrs.field(default=4.0, alias="cellsize")).
         - Data dependent values (box size/centre, etc.) are init=False and
           inferred from the Box in preprocess.
     - __attrs_post_init__: only super().__attrs_post_init__() (the base class
       sets the environment from VOID_FINDER_MODELS).
     - Methods:
         - preprocess(box): takes what is needed from the Box and writes inputs.
         - model_find(box): writes parameters and runs with self._env
           (run / python / mpirun). Returns {"box": box}.
         - build_voids(model_find_parameters): reads outputs and returns
           (tracers_in_voids, centers, extra).
         - _recover_files(box=None): box = self._load_box() if None, then
           reuses build_voids. Enables build_from_existing_files().
     - numpydoc docstring with the parameters and their physical meaning.

   ----------------------------------------------------------------------------
   3. Auxiliary modules (voidfindertk/VF/)
   ----------------------------------------------------------------------------
     - __init__.py     : exports CLASS.
     - _VF.py          : the class and a FILENAMES (frozen attrs) with file names.
     - _wrapper.py     : helpers for preprocess/model_find (save inputs,
                         build parameter file, copy _run.py).
     - _postprocess.py : helpers for build_voids (read outputs, assign tracers).
     - _run.py         : only if the void finder runs as a Python script.
                         The minimum to reproduce the documented upstream usage;
                         save outputs with the same names/format as the
                         upstream CLI when there is one.

   ----------------------------------------------------------------------------
   4. Registration in the toolkit
   ----------------------------------------------------------------------------
     - voidfindertk/environments/images.py: FileImages.VF_001 (name, version,
       Drive id, sha256, container_exe_path or container_python_path).
     - voidfindertk/core/finders/vfinder_abc.py: VOID_FINDER_MODELS["CLASS"].

   ----------------------------------------------------------------------------
   5. Image (image builder repository)
   ----------------------------------------------------------------------------
     - Tag VF_REPO (e.g. v0.0.1): that is the image version.
       Pushing the tag is authorized by these instructions.
     - Add an entry to src/vftk_images/repositories.toml.
     - Create src/vftk_images/VF.py following the existing ones (pylians.py, epaillasvf.py):
         - Pin versions of ALL dependencies, including those upstream leaves
           unpinned (git dependencies -> pin a commit).
         - No -march=native (the image must run on any x86_64).
         - %runscript 'exec "$@"' (no cd); %test with a minimal import.
     - Generate the .def, build the .sif (in the background) and record the sha256.
     - Test in tests/vftk_images/test_VF.py: apptainer test + a synthetic case
       (uniform box with a known empty sphere the void finder must find).
     - Upload to Google Drive: check credentials (credentials.json/token.json).
       If missing or a login is needed, STOP and ask me to do it.
       Then fill in id and sha256 in FileImages.

   ----------------------------------------------------------------------------
   6. Toolkit tests (tests/VF/test_VF.py)
   ----------------------------------------------------------------------------
     - Unit tests without Apptainer: _postprocess functions and preprocess.
     - With Apptainer (skipif when missing): default environment, search of the
       empty sphere (centre and radius within tolerance), recovery with
       build_from_existing_files.
     - If tracer assignment depends on a mesh, check it once against the real
       mesh of the void finder (ad hoc script in the scratchpad).
     - Also run the affected suites and compare failures before/after the
       change to tell regressions from pre-existing failures.

   ----------------------------------------------------------------------------
   Rules
   ----------------------------------------------------------------------------
     - Minimal code: no validations, except in methods the user interacts with.
     - Always use the library tools; if a generic function already exists in
       another finder, move it to utils and reuse it.
     - Imports only at the top of the module.
     - No try/except unless strictly necessary (e.g. catching runtime failures
       of the algorithm).
     - _run*.py scripts run only inside the void finder environment
       (image or Host(python_env=...)). They may import its libraries, but are
       never imported from voidfindertk, and those libraries are not toolkit
       requirements.
     - No commits or pushes to the toolkit unless asked.

   ----------------------------------------------------------------------------
   Deliverables
   ----------------------------------------------------------------------------
     - Assessment of PRIOR_REF against these rules.
     - voidfindertk/VF/ module, registration in FileImages and VOID_FINDER_MODELS, tests.
     - Image generator + .def + test in the image repository; tag in VF_REPO.
     - Final summary: version/tag, sha256, upload status, passing tests and
       failing ones (stating whether they are pre-existing).
