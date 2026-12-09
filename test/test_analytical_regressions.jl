using Test
using RheologyCalculator
using RheologyCalculator.RheologyModels

@testset "analytical regressions" begin
    ε = 1.0e-14

    @testset "linear viscosity" begin
        η = 3.0e21
        c = SeriesModel(LinearViscosity(η))
        vars = (; ε)
        others = (;)
        x0 = initial_guess_x(c, vars, (; τ = 0.0), others)
        sol = solve(c, x0, vars, others)
        @test sol.x[1] ≈ 2η * ε
        @test compute_residual(c, sol.x, vars, others)[1] ≈ 0.0 atol = 1.0e-28
    end

    @testset "elasticity" begin
        G = 2.0e10
        dt = 4.0e6
        c = SeriesModel(IncompressibleElasticity(G))
        vars = (; ε)
        others = (; dt, τ0 = (0.0,))
        x0 = initial_guess_x(c, vars, (; τ = 0.0), others)
        sol = solve(c, x0, vars, others)
        @test sol.x[1] ≈ 2G * dt * ε
    end
end

@testset "Drucker-Prager next to a parallel block" begin
    # The plastic strain rate is λ/2 whatever other unknowns the model has; the
    # strain-rate unknown of a parallel block must not enter it.
    C, ηvp = 1.0, 0.5
    others = (; P = 0.0)
    for ε in (1.0, 3.0)
        vars = (; ε, θ = 0.0)
        # Outer series: ε = τ/(2η0) + λ/2 + τ/(2(η1 + η2)), τ = C + λ ηvp.
        η0, η1, η2 = 1.0, 1.0, 3.0
        c = SeriesModel(LinearViscosity(η0), DruckerPrager(C, 0.0, 0.0, ηvp), ParallelModel(LinearViscosity(η1), LinearViscosity(η2)))
        sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0, λ = 0.0), others), vars, others)
        a = 1 / (2η0) + 1 / (2(η1 + η2))
        λ = (ε - a * C) / (a * ηvp + 1 / 2)
        @test sol.converged
        @test sol.x[1] ≈ C + λ * ηvp
        @test sol.x[2] ≈ λ
        # Sub-branch: ε = λ/2 + τ_j/(2η2), τ_j = C + λ ηvp, τ = 2η1 ε + τ_j.
        η1, η2 = 1.0, 2.0
        c = SeriesModel(ParallelModel(LinearViscosity(η1), SeriesModel(DruckerPrager(C, 0.0, 0.0, ηvp), LinearViscosity(η2))))
        sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0, λ = 0.0), others), vars, others)
        λ = (2ε - C / η2) / (ηvp / η2 + 1)
        @test sol.converged
        @test sol.x[1] ≈ 2η1 * ε + C + λ * ηvp
        @test sol.x[end] ≈ λ
    end
end

@testset "more than one plastic element is rejected" begin
    # The equations share one argument name `λ` for every plastic multiplier.
    η = LinearViscosity(1.0e20)
    d1, d2 = DruckerPrager(1.0e6, 0.0, 0.0, 1.0e19), DruckerPrager(3.0e6, 0.0, 0.0, 4.0e19)
    vars = (; ε = 1.0e-14, θ = 0.0)
    others = (; dt = 1.0e10, τ0 = (0.0,), P = 0.0)
    for c in (
            SeriesModel(η, d1, d2),
            SeriesModel(η, d1, ParallelModel(LinearViscosity(1.0e21), SeriesModel(d2, Elasticity(1.0e10, 1.0e11)))),
        )
        @test_throws "the composite holds 2 plastic elements; at most one is supported" initial_guess_x(c, vars, (; τ = 1.0e6, P = 0.0), others)
    end
end
