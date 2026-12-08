using Test
using RheologyCalculator
using RheologyCalculator.RheologyModels

@testset "others may not shadow an unknown" begin
    c = SeriesModel(LinearViscosity(1.0e22), Elasticity(1.0e10, 2.0e10), DruckerPrager(1.0e6, 30, 0))
    vars = (; ε = 1.0e-14, θ = 1.0e-20)
    others = (; dt = 1.0e8, τ0 = (0.0,), P0 = (0.0,))
    x = initial_guess_x(c, vars, (; τ = 0.0, P = 1.0e6, λ = 0.0), others)
    @test :P in x_keys(c)

    @test solve(c, x, vars, others) isa AbstractVector
    @test_throws "`others` has a field `P`, but `P` is an unknown of this model" solve(c, x, vars, merge(others, (; P = 1.0e6)))
    @test_throws "`others` has a field `P`" compute_residual(c, x, vars, merge(others, (; P = 1.0e6)))
end
