[![codecov](https://codecov.io/gh/FeD7791/voidFinderProject/graph/badge.svg?token=VYCG6SSNPA)](https://codecov.io/gh/FeD7791/voidFinderProject)
[![Documentation Status](https://readthedocs.org/projects/voidfinderproject/badge/?version=latest)](https://voidfinderproject.readthedocs.io/en/latest/?badge=latest)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![https://github.com/leliel12/diseno_sci_sfw](https://img.shields.io/badge/DiSoftCompCi-FAMAF-ffda00)](https://github.com/leliel12/diseno_sci_sfw)
[![CI](https://github.com/FeD7791/voidFinderProject/actions/workflows/ci.yml/badge.svg)](https://github.com/FeD7791/voidFinderProject/actions/workflows/ci.yml)

# Void Finder Toolkit (VFTK)

**Void Finder Toolkit** is a Python package whose main goal is to make the
**comparison of cosmic void catalogues** easy. It runs several widely used void
finders through one common interface, casts all their results into one common
representation, and lets you describe every catalogue with the **same
definition of a void** so that catalogues of different finders can be compared
on equal footing.

## Why

Cosmic voids are the vast underdense regions of the large-scale structure.
Their abundance (the void size function), their density and velocity profiles
and their cross-correlation with galaxies are powerful cosmological probes.

Voids are identified with *void finders*, and there are many of them. They
differ in how they estimate the density, where they put the boundary of a
void, what they call its centre and its radius, and how they post-process the
result. The same tracers can then give catalogues that differ in the number,
size, shape and even the existence of individual voids. Using them
together is also hard in practice: each finder is a separate code, with its
own installation, input files, parameters and output formats.

The comparison of five finders done with VFTK
([Bustillos et al. 2026](https://arxiv.org/abs/2612.04198)) shows that many of these differences come from the
**conventions** each finder uses (for example, its definition of the void
radius), not from different void physics. Once the voids are described with a
common definition, the catalogues give consistent results.

VFTK is built for this kind of analysis:

* **Accessibility.** The finders run inside ready-made Apptainer images,
  downloaded the first time they are used: no need to compile or install each
  code. Parameters are plain Python arguments, and the files, runs and outputs
  are managed for you.
* **A common interface.** Every finder is used in the same way,
  `voids = Finder(**params).find(box)`, and every search returns the same
  kind of object, whatever algorithm produced it.
* **A common definition of a void.** The *framework* system (below) recomputes
  the properties of any catalogue with one explicit, recorded definition.
* **Reproducibility.** Each processed catalogue records the strategies and the
  settings that produced its properties.

## Main ideas

### One representation for every catalogue

The tracers are given as a `Box` (a periodic simulation box). A search returns
a `VoidsSingle`: the void centres, the box, the raw output of the finder (in
`extra_`) and the void **properties** (`properties_`). Several catalogues (for
example, many realisations of a simulation) can be treated as one sample with
a `VoidsEnsemble`, which loads its boxes on demand. Both offer the same
interface: filtering, plots, distributions, statistics and frameworks.

### Voids as centres, then a definition: properties and frameworks

The key idea of VFTK is to separate **where** the voids are from **how** they
are described. A void is first taken as its **centre**, the most robust
output of any finder. Its properties are then **defined** around that centre
by an explicit rule, instead of being inherited from the conventions of each
finder.

Every sample has the same five properties:

| Property   | Meaning                                                    |
|------------|------------------------------------------------------------|
| `radius`   | radius of each void                                        |
| `denv`     | environment density contrast $\Delta_{\rm env}$ of each void |
| `tracers`  | the tracers that belong to each void                       |
| `velocity` | bulk velocity of each void                                 |
| `geometry` | shape of each void (a closed triangle mesh)                |

A **strategy** computes one property; a **framework** chooses one strategy per
property. For example, the preset `"spherical_integrated_density"` defines

* the radius as the distance at which the integrated density contrast around
  the centre reaches $\Delta(<R) = -0.8$;
* $\Delta_{\rm env}$ as the integrated density contrast at the scale that
  maximises the Shannon entropy of the catalogue (a continuous measure of the
  void-in-void / void-in-cloud evolutionary state, independent of the finder);
* the tracers inside $R$, the velocity of a shell around $R$ and a spherical
  geometry.

```python
voids = voids.to_framework(preset="spherical_integrated_density", r_max=50)
voids.framework   # which strategies and settings gave the properties
```

Any property can use another strategy (for example `geometry="voronoi_hull"`,
the hull of the Voronoi cells of the void tracers), keep the value given by the
finder (`"from_extra"`), or be left out (`"not_available"`). New strategies are
plain Python functions. Two catalogues taken to the same framework can be
compared directly.

### Statistics

On top of the common representation VFTK provides:

* distributions of the properties: the void size function (VSF), the void
  environment function (VEF) and the joint VSF-VEF;
* profiles of each void and stacked profiles (integrated density contrast,
  radial velocity, ...), by bins of size, environment or both;
* void-galaxy cross-correlation maps;
* plots by property (slices of the box with centres, geometry, tracers and
  velocities).

## Supported void finders

| Finder | Class | Kind |
|---|---|---|
| ZOBOV ([Neyrinck 2008](https://arxiv.org/abs/0712.3049)) | `voidfindertk.zobov.ZobovVF` | watershed (Voronoi) |
| Revolver ([Nadathur et al. 2019](https://github.com/seshnadathur/Revolver)) | `voidfindertk.revolver.RevolverVoxelVoidFinder`, `RevolverZobovVoidFinder` | watershed (voxels / Voronoi) |
| Sparkling ([Ruiz et al. 2015](https://arxiv.org/abs/1501.02120)) | `voidfindertk.sparkling.BoxSparkling` | spherical |
| Spherical Popcorn ([Paz et al. 2023](https://ui.adsabs.harvard.edu/abs/2023MNRAS.522.2553P/abstract)) | `voidfindertk.svf_popcorn.SVFPopCorn` | spherical |
| Popcorn ([Paz et al. 2023](https://ui.adsabs.harvard.edu/abs/2023MNRAS.522.2553P/abstract)) | `voidfindertk.popcorn.PopCorn`, `spherical_to_popcorn` | unions of spheres |
| Pylians3 ([Villaescusa-Navarro 2018](https://ui.adsabs.harvard.edu/abs/2018ascl.soft11008V)) | `voidfindertk.pylians.PyliansVoidFinder` | spherical (density grid) |
| `voidfinder` of E. Paillas ([Paillas et al. 2019](https://arxiv.org/abs/1810.02864)) | `voidfindertk.epaillasvf.EpaillasVF` | spherical |
| AVISM ([Monllor-Berbegal et al. 2025](https://doi.org/10.1051/0004-6361/202554513)) | `voidfindertk.avism.AVISM` | velocity-field based |
| VERSUS ([Findlay et al. 2026](https://arxiv.org/abs/2605.03779)) | `voidfindertk.versus.VersusVoidFinder` | spherical (density mesh) |

Catalogues of other finders can be used too: build a `VoidsSingle` from their
centres (and any extra information) and take it to a framework.

## Quick start

```python
from voidfindertk.datasets import get_dataset
from voidfindertk.sparkling import BoxSparkling
from voidfindertk.zobov import ZobovVF

# A periodic box of 205 Mpc/h with ~430,000 tracers (positions and velocities)
box = get_dataset().to_box(
    size="infer", xyz=["x", "y", "z"], v_xyz=["vx", "vy", "vz"]
)

# Two finders, the same interface
spk = BoxSparkling().find(box)
zbv = ZobovVF(buffer_size=0.3).find(box)

# The same definition of a void for both catalogues
spk = spk.to_framework(preset="spherical_integrated_density", r_max=50)
zbv = zbv.to_framework(preset="spherical_integrated_density", r_max=50)

# Void size and environment functions
spk.distribution.plot.preset.radius()
zbv.distribution.plot.preset.denv()
```

The [notebooks](docs/notebooks) show each part in a few lines: the input data,
the search, the void objects, the properties, the frameworks, the statistics,
and one notebook per void finder (`04_finder_*.ipynb`) with its algorithm,
parameters and outputs.

## Installation

```bash
pip install voidfindertk
```

Development installation:

```bash
git clone https://github.com/FeD7791/voidFinderProject.git
cd voidFinderProject
pip install -e .
```

### Requirements

* Python 3.13+.
* [Apptainer](https://apptainer.org/) to run the void finders: the image of
  each finder is downloaded to `~/.cache/voidfindertk` the first time it is
  used. Local installations of the finders can be used instead with the
  `Host` environment (see the finder notebooks).

## Documentation

The documentation is at
[voidfinderproject.readthedocs.io](https://voidfinderproject.readthedocs.io/en/latest/).

## About our dependencies

VFTK is built on top of many codes provided by the cosmological community. We
thank and recognise the efforts and contributions of all of them. See
[dependencies.md](dependencies.md).

## Citation

If you use VFTK, please cite:

> Bustillos, J. F., Correa, C. M., Paz, D. J., Ruiz, A. N., Schachner, A. R.,
> Gualpa, S. R., Maiti, S., Cabral, J. B. (2026). *The importance of void
> environment in cosmological statistics: A comparison across different void
> definitions*. Preprint,
> [arXiv:2612.04198](https://arxiv.org/abs/2612.04198).

and the papers of the void finders you use (see the table above).

## Authors

- Federico Bustillos (federicobustillos@mi.unc.edu.ar)
- Sebastian Gualpa (srgualpa@unc.edu.ar)
