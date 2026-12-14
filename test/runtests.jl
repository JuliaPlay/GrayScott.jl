using Test
using CairoMakie
using GrayScott

const GS = GrayScott

function mouse_at!(fig, ax, xy)
    scene = ax.scene
    pixel = Makie.project(scene, Point2f(xy)) + Makie.viewport(scene)[].origin
    events(fig).mouseposition[] = Tuple(pixel)
end

button!(fig, action) = (events(fig).mousebutton[] = Makie.MouseButtonEvent(Mouse.left, action))

@testset "GrayScott" begin
    @testset "Periodic diffusion and reaction" begin
        n = 32
        sim = GrayScottSim(; n)
        p = sim.integrator.p
        a = zeros(n, n, 2)
        a[:,:,1] .= 1
        out = similar(a)
        GS.gray_scott!(out, a, p, 0.0)
        @test iszero(out)
        @test (@allocated GS.gray_scott!(out, a, p, 0.0)) == 0
        for (mx, my) in ((0,0), (0,3), (2,0), (2,3))
            mode = [cospi(2*(mx*i+my*j)/n) for i in 1:n, j in 1:n]
            a[:,:,1] .= mode
            GS.set_params!(sim; F=0)
            GS.gray_scott!(out, a, p, 0.0)
            λ = -4*(sinpi(mx/n)^2 + sinpi(my/n)^2)
            @test out[:,:,1] ≈ p.Du * λ * mode atol=1e-12
            @test iszero(out[:,:,2])
        end
    end

    @testset "Live integrator" begin
        sim = GrayScottSim(; n=64, seed=43)
        integ = sim.integrator
        initial = copy(integ.u)
        @test advance!(sim, 9.5) > 0
        @test integ.t == 9.5
        @test advance!(sim, 0) == 0
        @test all(isfinite, integ.u)
        @test maximum(integ.u[:,:,2]) - minimum(integ.u[:,:,2]) > 0.1
        @test integ.u != initial
        before = copy(integ.u)
        out = similar(before)
        GS.gray_scott!(out, before, integ.p, integ.t)
        previous = copy(out)
        old = (; F=integ.p.F, k=integ.p.k)
        set_params!(sim; PRESETS.Worms...)
        @test integ.p.F == PRESETS.Worms.F
        @test integ.p.k == PRESETS.Worms.k
        @test integ.u == before
        GS.gray_scott!(out, before, integ.p, integ.t)
        @test out[:,:,1] - previous[:,:,1] ≈ (integ.p.F-old.F) .* (1 .- before[:,:,1])
        @test out[:,:,2] - previous[:,:,2] ≈ (old.F+old.k-integ.p.F-integ.p.k) .* before[:,:,2]
        drop!(sim, 1, 1, 2)
        @test integ.u[1,1,2] > before[1,1,2]
        @test integ.u[end,1,2] > before[end,1,2]
        @test integ.u[4,1,2] == before[4,1,2]
        @test integ.u[:,:,1] == before[:,:,1]
        target = copy(integ.u)
        GS.gray_scott!(out, target, integ.p, integ.t)
        advance!(sim, 1e-4)
        @test integ.u ≈ target + 1e-4*out atol=1e-7
        @test iszero(length(integ.sol.t))
        reset!(sim)
        @test integ.t == 0
        @test integ.u == initial
        @test integ.p.k == PRESETS.Worms.k
        reset!(sim; seed=44)
        @test integ.u != initial
        @test advance!(sim, 10) > 0
        @test_throws ArgumentError set_params!(sim; F=-1)
        @test_throws ArgumentError advance!(sim, -1)
    end

    @testset "Explorer" begin
        CairoMakie.activate!(; px_per_unit=1)
        fig, s = build_explorer(; n=64, size=(960,576))
        Makie.update_state_before_display!(fig)
        c = s.controls
        @test s.name[] == :Stripes
        initial = copy(s.field[])
        mouse_at!(fig, s.ax, (4,5))
        button!(fig, Mouse.press)
        mouse_at!(fig, s.ax, (11,6))
        button!(fig, Mouse.release)
        @test s.field[][4,5] > initial[4,5]
        @test s.field[][11,6] > initial[11,6]
        mouse_at!(fig, s.ax, (20,6))
        @test s.field[][20,6] == initial[20,6]
        for (name, p) in pairs(PRESETS)
            c.presets[name].clicks[] += 1
            @test s.name[] == name
            @test s.current[] == Point2f(p.k,p.F)
            @test (s.sim.integrator.p.F, s.sim.integrator.p.k) == (p.F,p.k)
        end
        mouse_at!(fig, c.mapax, (0.0600,0.0500))
        button!(fig, Mouse.press)
        button!(fig, Mouse.release)
        @test s.name[] == :Custom
        @test s.current[] ≈ Point2f(0.0600,0.0500) atol=0.0004
        @test c.feed.value[] == s.sim.integrator.p.F
        @test c.kill.value[] == s.sim.integrator.p.k
        set_close_to!(c.speed, 12)
        steps = advance!(s)
        @test steps > 0
        @test s.sim.integrator.t == 12
        @test occursin("$steps steps per frame", s.status[])
        @test s.field[] == s.sim.integrator.u[:,:,2]
        mktempdir() do dir
            path = joinpath(dir, "window.png")
            save(path, fig; px_per_unit=1)
            @test filesize(path) > 1000
        end
        c.reset.clicks[] += 1
        @test s.sim.integrator.t == 0
        @test s.name[] == :Custom
        @test s.field[] == initial
    end
end
