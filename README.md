![Three red heaters warm a metal plate. The amber patches spread and the mesh gets finer.](assets/demo.gif)

HeatPlate lets you click a metal plate to warm it and see the finite elements carrying heat across it.

## Try it

```julia
]add https://github.com/JuliaPlay/HeatPlate.jl GLMakie
using GLMakie, HeatPlate
explore()
```

## What you're seeing

Click the plate to set down a red heater. The metal turns amber around the ring as heat spreads into cooler parts. Click the ring again to pick it up and watch the warm patch fade. With cold edges, heat escapes through the rim. Switch to insulated edges, clear the heaters, and watch the colours even out while the total heat holds steady. Turn on **Show mesh** and slide **Mesh detail** to see how a handful of broad squares becomes a fine grid around the same warm patch.

## How it works

Imagine cutting a sheet of metal into little rectangles called elements. Each corner is a node that holds one temperature. Inside an element, four shape functions blend its corner temperatures. Their slopes tell us how heat flows across that piece. Shared corners connect the pieces. Ferrite.jl adds up each element's contributions in one sparse system of equations. Most entries are zero because only nodes sharing an element interact directly. FEniCS and Gridap.jl solve problems with the same finite element idea. [FEniCS](https://fenicsproject.org/) · [Gridap.jl](https://gridap.github.io/Gridap.jl/stable/)

The plate spans 2 by 1 in scaled units. Temperature $u$ follows the heat equation with heat capacity $c=1$, conductivity $k$, and heat supplied per unit area $q$. Backward Euler advances it by $\Delta t=0.01$ in the live window.

```math
c\,\partial_t u = \nabla\!\cdot(k\nabla u) + q
```

```math
(M + \Delta t\,kK)\,u_{n+1} = M\,u_n + \Delta t\,f
```

The mass matrix $M$ measures how much heat the elements store. The stiffness matrix $K$ describes heat flow at unit conductivity. Ferrite assembles both once per mesh. A sparse Cholesky factorization of the left side serves every frame until the mesh, conductivity, time step or edge condition changes. **Conductivity** ranges from 0.25 to 4, with 1 in the middle. Cold edges hold the original rim at zero. Insulation blocks flow across an edge, including every newly exposed edge around the hole or the L-shaped cut.

Each heater supplies a Gaussian patch with a width (standard deviation) of 0.08. On placement, Ferrite integrates the patch against each element's shape functions. The load vector $f$ adds those contributions, weighted by the power each heater had when placed. Up to eight heaters fit on the plate. Refining the mesh carries the existing temperatures onto the new nodes and assembles fresh heater loads. The colour scale stays fixed from 0 to 0.6, so the same amber means the same temperature on every mesh. Temperatures above 0.6 appear off-white.

The default 40 × 20 mesh has 861 nodes and 800 elements. Once Julia has warmed up, one solver step takes a small fraction of a millisecond. Rebuilding the finest mesh usually takes around ten milliseconds, which you barely notice when you drag the detail slider.

## Built with

- Ferrite.jl builds the mesh, assembles the element matrices and applies the boundary conditions. [Ferrite.jl](https://ferrite-fem.github.io/Ferrite.jl/stable/)
- Makie.jl draws the temperature field and handles clicks. GLMakie opens the live window. CairoMakie renders the screenshot and the frames for `demo("assets/demo.gif")`, which FFmpeg packs into a GIF. [Makie.jl](https://docs.makie.org/stable/)

## Play with the code

- Move a heater along a circle and see how far the warmest spot trails behind it.
- Give one half of the plate a lower conductivity and see how heat crosses the seam.
- Try second-order elements and measure how fast the error falls when you halve the element width.

Pick a [good first issue](https://github.com/JuliaPlay/HeatPlate.jl/labels/good%20first%20issue) to get started.

## Where to go next

- [Gridap.jl](https://github.com/gridap/Gridap.jl) lets you write a weak form in Julia and assembles the finite element system for you.
- [Trixi.jl](https://github.com/trixi-framework/Trixi.jl) uses high-order methods for waves and shocks, a good next step once heat flow feels familiar.
- [WaterLily.jl](https://github.com/WaterLily-jl/WaterLily.jl) simulates viscous flow around moving bodies.
