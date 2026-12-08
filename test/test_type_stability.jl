import RheologyCalculator: compute_pressure_elastic, compute_residual, compute_stress_elastic
include("type_stability_fixtures.jl")

@testset "Type stability" begin
    for (name, c, vars, args, others) in type_stability_fixtures()
        @testset "$name" begin
            x = initial_guess_x(c, vars, args, others)
            xnorm = normalisation_x(c, 1.0e6, 1.0e-15)

            eqs = @inferred generate_equations(c)
            @test length(eqs) == length(x)

            @inferred initial_guess_x(c, vars, args, others)
            @inferred normalisation_x(c, 1.0e6, 1.0e-15)
            @inferred compute_residual(c, x, vars, others)
            @inferred compute_stress_elastic(c, x, others)
            @inferred compute_pressure_elastic(c, x, others)
            @inferred solve(c, x, vars, others; xnorm0 = xnorm, itermax = 1, verbose = false)
            @inferred solve(c, x, vars, others; xnorm0 = xnorm, itermax = 1, throw_on_failure = false)
        end
    end
end

# Coverage instrumentation blocks the inlining that lets the closure-unknown
# residual infer; CI checks these on the uninstrumented jobs.
@testset "Type stability: closure unknowns" begin
    if Base.JLOptions().code_coverage != 0
        @test_skip "inference under coverage"
    else
        for (name, c, vars, args, others) in closure_fixtures()
            @testset "$name" begin
                x = initial_guess_x(c, vars, args, others)
                xnorm = normalisation_x(c, 1.0e7, 1.0e-14)

                eqs = @inferred generate_equations(c)
                @test length(eqs) == length(x)

                @inferred initial_guess_x(c, vars, args, others)
                @inferred normalisation_x(c, 1.0e7, 1.0e-14)
                @inferred compute_residual(c, x, vars, others)
                xs = (@inferred solve(c, x, vars, others; xnorm0 = xnorm, verbose = false)).x
                @inferred elastic_stress_history(c, xs, vars.ε, others.τ0, others)
                @inferred compute_stress_elastic(c, xs, vars.ε, others)
                @inferred RheologyCalculator.physical_solution(c, xs, vars.ε, others)
            end
        end
    end
end
