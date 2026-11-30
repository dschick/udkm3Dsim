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
