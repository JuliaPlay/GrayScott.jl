"""Named feed and kill rates for six patterns on Pearson's 2.5 × 2.5 domain."""
const PRESETS = (
    Spots   = (F=0.0260, k=0.0610),
    Stripes = (F=0.0380, k=0.0610),
    Mazes   = (F=0.0580, k=0.0630),
    Coral   = (F=0.0620, k=0.0630),
    Mitosis = (F=0.0367, k=0.0649),
    Worms   = (F=0.0460, k=0.0650),
)

mutable struct Rates
    F::Float64
    k::Float64
    const Du::Float64
    const Dv::Float64
end

@inline function laplacian(a, i, j, c, left, right, below, above)
    @inbounds a[left,j,c] + a[right,j,c] + a[i,below,c] + a[i,above,c] - 4a[i,j,c]
end

@inline function rhs_cell!(out, a, p, i, j, left, right, below, above)
    @inbounds begin
        u, v = a[i,j,1], a[i,j,2]
        uvv = u*v*v
        out[i,j,1] = p.Du*laplacian(a, i, j, 1, left, right, below, above) - uvv + p.F*(1-u)
        out[i,j,2] = p.Dv*laplacian(a, i, j, 2, left, right, below, above) + uvv - (p.F+p.k)*v
    end
    nothing
end

function gray_scott!(out, a, p, t)
    n = size(a, 1)
    for j in 1:n
        below, above = j == 1 ? n : j-1, j == n ? 1 : j+1
        rhs_cell!(out, a, p, 1, j, n, 2, below, above)
        @simd for i in 2:n-1
            rhs_cell!(out, a, p, i, j, i-1, i+1, below, above)
        end
        rhs_cell!(out, a, p, n, j, n-1, 1, below, above)
    end
    nothing
end

function seeded_field(n, seed)
    rng = Xoshiro(seed)
    a = zeros(n, n, 2)
    a[:,:,1] .= 1
    for (x, y) in ((0.24,0.28), (0.72,0.22), (0.45,0.55), (0.78,0.75), (0.23,0.83))
        cx, cy = round.(Int, n .* ((x,y) .+ 0.14 .* (rand(rng, 2) .- 0.5)))
        r = max(1, round(Int, n * (0.018 + 0.014rand(rng))))
        for j in cy-r:cy+r, i in cx-r:cx+r
            ix, iy = mod1(i,n), mod1(j,n)
            a[ix,iy,1] = 0.50 + 0.04(rand(rng)-0.5)
            a[ix,iy,2] = 0.25 + 0.04(rand(rng)-0.5)
        end
    end
    a
end

function spectral_radius!(integ)
    p = integ.p
    integ.eigen_est = 8p.Du + 3 + p.F + p.k
end

"""
    GrayScottSim(; n=256, F=PRESETS.Stripes.F, k=PRESETS.Stripes.k, seed=19)

Seed two chemicals on a periodic square of side 2.5. The integrator holds
the concentrations in `sim.integrator.u[:,:,1]` and `sim.integrator.u[:,:,2]`.
"""
mutable struct GrayScottSim{I}
    integrator::I
    seed::Int
end

function check_rates(F, k)
    all(x -> isfinite(x) && x >= 0, (F,k)) || throw(ArgumentError("rates must be finite and nonnegative"))
end

function GrayScottSim(; n::Integer=256, F=PRESETS.Stripes.F, k=PRESETS.Stripes.k, seed::Integer=19)
    n >= 3 || throw(ArgumentError("n must be at least 3"))
    check_rates(F, k)
    scale = (n/2.5)^2
    p = Rates(F, k, 2e-5*scale, 1e-5*scale)
    prob = ODEProblem(gray_scott!, seeded_field(n, seed), (0.0, Inf), p)
    integ = init(prob, ROCK2(eigen_est=spectral_radius!); dt=0.25, dtmax=12.0,
                 abstol=1e-6, reltol=1e-3, save_everystep=false, save_start=false,
                 dense=false, maxiters=typemax(Int))
    GrayScottSim(integ, Int(seed))
end

"""
    advance!(sim, dt)

Advance by exactly `dt` model time units and return the number of accepted steps.
"""
function advance!(sim::GrayScottSim, dt::Real)
    isfinite(dt) && dt >= 0 || throw(ArgumentError("dt must be finite and nonnegative"))
    iszero(dt) && return 0
    integ = sim.integrator
    steps = integ.stats.naccept
    step!(integ, dt, true)
    integ.stats.naccept - steps
end

"""
    set_params!(sim; F, k)

Change either or both rates in the running integrator. The pattern keeps growing.
"""
function set_params!(sim::GrayScottSim; F=sim.integrator.p.F, k=sim.integrator.p.k)
    check_rates(F, k)
    p = sim.integrator.p
    p.F, p.k = F, k
    u_modified!(sim.integrator, true)
    sim
end

"""
    drop!(sim, x, y, r)

Add chemical v in a disc of radius `r` in grid cells. Cell centres run from
1 to `n` on both axes. A drop crossing an edge wraps around the field.
"""
function drop!(sim::GrayScottSim, x, y, r)
    all(isfinite, (x,y,r)) && r >= 0 || throw(ArgumentError("use finite coordinates and a nonnegative radius"))
    a = sim.integrator.u
    n = size(a, 1)
    x, y = mod1(x,n), mod1(y,n)
    for j in 1:n, i in 1:n
        dx, dy = abs(i-x), abs(j-y)
        if min(dx,n-dx)^2 + min(dy,n-dy)^2 <= r^2
            v = a[i,j,2]
            a[i,j,2] = v + 0.5max(0, 0.65-v)
        end
    end
    u_modified!(sim.integrator, true)
    sim
end

"""
    reset!(sim; seed=sim.seed)

Return to time zero with fresh squares from `seed`, keeping the current rates.
"""
function reset!(sim::GrayScottSim; seed::Integer=sim.seed)
    integ = sim.integrator
    reinit!(integ, seeded_field(size(integ.u,1), seed); t0=0.0)
    sim.seed = seed
    sim
end
