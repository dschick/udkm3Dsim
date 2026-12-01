---
sd_hide_title: true
---

# Welcome

::::::{div} landing-title
:style: "padding: 0.1rem 0.5rem 0.6rem 0; background-image: linear-gradient(315deg, #222533 0%, #3C415A 89%); clip-path: polygon(0px 0px, 100% 0%, 100% 100%, 0% calc(100% - 1.5rem)); -webkit-clip-path: polygon(0px 0px, 100% 0%, 100% 100%, 0% calc(100% - 1.5rem));"

::::{grid}
:gutter: 2 3 3 3
:margin: 4 4 1 2

:::{grid-item}
:columns: 12
:child-align: justify
:class: sd-text-white sd-fs-3

Welcome to\
**udkm3Dsim**.

```{button-ref} getting_started
:ref-type: doc
:outline:
:color: white
:class: sd-px-4 sd-fs-5

Get Started
```

:::
::::

::::::

-----------

:::{card}
**udkm3Dsim** simulates laterally inhomogeneous ("3D") resonant X-ray and XUV scattering on top of
the [udkm1Dsim](https://udkm1dsim.readthedocs.io) toolbox.
The sample is pixelated laterally into columns, each of which is a udkm1Dsim multilayer with its
own magnetization per layer.
The near field and the diffraction orders in reflection and transmission follow from the column
approximation or the distorted-wave Born approximation (DWBA).
:::

:::{warning}
**udkm3Dsim** is a pre-alpha draft. Its API will change.
:::

:::{admonition} Credits
:class: seealso
The DWBA of **udkm3Dsim** follows the work of Samuel Flewett, whose Python package
[3D_XRMS](https://github.com/sflewett/3D_XRMS) simulates the X-ray resonant magnetic scattering
of 3D magnetization distributions, e.g. from micromagnetic simulations.
Please also cite his publications when using the DWBA:

- S. Flewett, E. Burgos-Parra, M. Garrido Strelow, Y. Sassi, C. Léveillé, F. Ajejas, N. Reyren,
  and N. Jaouen, _General treatment of off-specular resonant soft x-ray magnetic scattering using
  the distorted-wave Born approximation: Numerical algorithm and experimental studies with hybrid
  chiral domain structures_,
  [Phys. Rev. B 103, 184401 (2021)](https://doi.org/10.1103/PhysRevB.103.184401).
- C. Léveillé, S. Flewett, E. Burgos-Parra, Y. Sassi, W. Legrand, F. Ajejas, V. Cros, N. Reyren,
  and N. Jaouen, _Chiral spin spiral in synthetic antiferromagnets probed by circular dichroism in
  x-ray resonant magnetic scattering_,
  [Phys. Rev. B 104, L060402 (2021)](https://doi.org/10.1103/PhysRevB.104.L060402).
- E. Burgos-Parra, Y. Sassi, W. Legrand, F. Ajejas, C. Léveillé, P. Gargiani, M. Valvidares,
  N. Reyren, V. Cros, N. Jaouen, and S. Flewett, _Probing of three-dimensional spin textures in
  multilayers by field dependent X-ray resonant magnetic scattering_,
  [Sci. Rep. 13, 11711 (2023)](https://doi.org/10.1038/s41598-023-38029-5).
:::

-----------

::::{grid} 1 2 2 3
:gutter: 1 1 1 2

:::{grid-item-card} {material-regular}`photo_library;2em` Examples
:link: examples/index
:link-type: doc

Jupyter notebook examples closely aligned with scientific publications.

:::

:::{grid-item-card} {material-regular}`code;2em` API
:link: api
:link-type: doc

Documentation of all classes and functions.

:::

:::{grid-item-card} {material-regular}`live_help;2em` Issues
:link: https://github.com/dschick/udkm3Dsim/issues

Found a bug or have a feature request? We'd love to hear from you.

:::

::::

```{toctree}
:caption: General
:hidden:
:maxdepth: 1

getting_started
Examples <examples/index>
```

```{toctree}
:caption: Reference
:hidden:
:titlesonly:
:maxdepth: 1

api
references
changelog
Project Page <https://github.com/dschick/udkm3Dsim>
```
