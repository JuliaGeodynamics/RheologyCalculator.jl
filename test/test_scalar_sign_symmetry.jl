@testset "plastic laws are odd in a scalar strain rate" begin
    RM = RheologyCalculator.RheologyModels
    laws = (
        DruckerPrager(1.0e6, 30.0, 5.0, 0.0),
        DruckerPrager(1.0e6, 30.0, 0.0, 1.0e20),
        RM.DruckerPragerCap(; C = 1.0e6, ϕ = 30.0, ψ = 5.0, Pt = -5.0e5, η_vp = 0.0),
        RM.Hyperbolic(; C = 1.0e6, ϕ = 30.0, ψ = 5.0, η_vp = 0.0, Pt = -5.0e5),
        ModCamClay(; M = 0.9, N = 0.5, r = 1.0e7, β = 0.1, Pt = -1.0e5, η_vp = 1.0e20),
        RM.Golchin(; β = 0.1, Pc = 3.0e7, η_vp = 1.0e20),
    )
    others = (; dt = 1.0e9, τ0 = (0.0,), P0 = (3.0e6,))
    for p in laws
        c = SeriesModel(LinearViscosity(1.0e23), Elasticity(1.0e10, 2.0e11), p)
        sols = map((1.0, -1.0)) do s
            vars = (; ε = s * 1.0e-12, θ = 0.0)
            solve(c, initial_guess_x(c, vars, (; τ = 0.0, P = 3.0e6, λ = 0), others), vars, others)
        end
        @test all(sol -> sol.converged, sols)
        xp, xn = collect(sols[1].x), collect(sols[2].x)
        @test xp[2] > 0 # yielding
        @test xn ≈ [-xp[1]; xp[2:end]] rtol = 1.0e-10
    end
    # Plastic elements inside parallel blocks: the solution keeps its
    # magnitudes when ε flips sign.
    for p in (DruckerPrager(1.0e6, 30.0, 0.0, 1.0e20), DruckerPrager(1.0e6, 30.0, 5.0, 1.0e20))
        c = SeriesModel(LinearViscosity(1.0e23), Elasticity(1.0e10, 2.0e11), ParallelModel(p, LinearViscosity(1.0e21)))
        xs = map((1.0, -1.0)) do s
            vars = (; ε = s * 1.0e-12, θ = 0.0)
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0, P = 3.0e6, λ = 0), others), vars, others)
            @test sol.converged
            collect(sol.x)
        end
        @test abs.(xs[2]) ≈ abs.(xs[1]) rtol = 1.0e-10
        @test xs[2][1] ≈ -xs[1][1] rtol = 1.0e-10
    end
end
