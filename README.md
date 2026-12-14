![Five drops grow into a network of branching purple stripes as the Gray–Scott simulation runs.](assets/demo.gif)

GrayScott is a little Julia chemistry set where two rates decide whether a drop grows into spots, stripes or coral.

## Try it

```julia
]add https://github.com/JuliaPlay/GrayScott.jl GLMakie
using GLMakie, GrayScott
explore()
```

## What you're seeing

Bright patches show where the chemical you paint is most concentrated. It feeds on a second chemical that flows in across the whole square. Drag across an empty patch and watch what happens along the edge of your drop. Pick **Mitosis** and press **Reset** to watch cells pinch in two, or click the pattern map to see what a change of rates does to a shape that has already grown. A strand that reaches one edge of the square comes back through the opposite edge.

## How it works

The two concentrations are `u` (food) and `v` (the bright chemical). Where they meet, two units of `v` help turn one unit of `u` into another unit of `v`. Feed `F` replenishes the food, and the combined rate `F + k` removes the bright chemical. Both diffuse, with the food spreading twice as fast. J. E. Pearson explored how these rates produce different families of patterns in “Complex patterns in a simple system”, *Science* **261**, 189–192 (1993). [Read Pearson’s paper](https://doi.org/10.1126/science.261.5118.189)

```math
\begin{aligned}
\partial_t u &= D_u \nabla^2 u - uv^2 + F(1-u) \\
\partial_t v &= D_v \nabla^2 v + uv^2 - (F+k)v
\end{aligned}
```

A five-point stencil on a periodic 256 × 256 grid handles diffusion. The domain measures 2.5 units on each side, with diffusion coefficients of 0.00002 and 0.00001. Five noisy squares start the reaction. The six map labels are friendly names for behaviours you can find in Pearson’s classes. [Explore the pattern atlas](https://www.mrob.com/pub/comp/xmorphia/pearson-classes.html)

OrdinaryDiffEq’s adaptive ROCK2 method advances the grid. Its extra stages let it take longer steps when diffusion would make a simple explicit step unstable. The window keeps one integrator alive with `init` and `step!`. A click on the map changes its rates, and painting changes its concentrations. **Speed** sets how much model time passes per frame. **Reset** restores the original seeds at the rates you have selected.

On Julia 1.12.7, ROCK2 moves a developed Coral field forward by more than 10,000 units of model time per second, not counting drawing.

## Built with

- OrdinaryDiffEqStabilizedRK integrates the reaction and diffusion together. [Stabilized Runge–Kutta methods](https://docs.sciml.ai/OrdinaryDiffEq/stable/semiimplicit/StabilizedRK/)
- Makie draws the concentration field and handles painting and controls. Use GLMakie for the live window or CairoMakie for files, including `demo("assets/demo.gif")`. [Makie documentation](https://docs.makie.org/stable/)

## Play with the code

- Vary the feed rate from left to right so a single field shows a whole row of the pattern map.
- Stack the grid into a 3-D volume and slice through it to see whether the spots grew into balls or tubes.
- Swap the Gray–Scott reaction for FitzHugh–Nagumo, an excitable medium, and watch a drop set off travelling waves and spirals.

Pick a [good first issue](https://github.com/JuliaPlay/GrayScott.jl/labels/good%20first%20issue) to get started.

## Where to go next

- [Catalyst.jl](https://github.com/SciML/Catalyst.jl) describes chemical reaction networks and turns them into differential equations.
- [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl) has the full set of solvers behind ROCK2, including implicit ones for stiff reactions.
- [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl) solves PDEs like this one on meshes beyond a regular grid.
