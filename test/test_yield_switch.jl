# A converged root a few ulps inside the yield surface must stay on the plastic
# branch, so that the Jacobian there gives the plastic tangent in any units.
using RheologyCalculator, Test, StaticArrays
using RheologyCalculator.RheologyModels
import RheologyCalculator.RheologyModels: compute_F, DruckerPragerCap
import RheologyCalculator: jacobian, backsolve
import ForwardDiff

# Full IFT derivative dx/dεII = -J⁻¹ ∂R/∂εII at a converged x (scalar ε, no τ0).
function ift_dxdε(c, x, vars, others)
    J = jacobian(c, x, vars, others)
    dRdε = ForwardDiff.derivative(e -> compute_residual(c, x, merge(vars, (; ε = e)), others), vars.ε)
    return backsolve(J, dRdε)
end

function dp_solve(c, ε, others)
    vars = (; ε, θ = 0.0)
    x0 = initial_guess_x(c, vars, (; τ = 0.0, P = 0.0), others)
    return solve(c, x0, vars, others; xnorm0 = normalisation_x(c, abs(x0[1]), ε)), vars
end

# Series viscous-elastic-Drucker-Prager with the parameters scaled by a stress
# scale S [Pa] and a time scale T [s]; S = T = 1 is SI.
function dp_case(S, T; η_vp = 1.0)
    η, G, C, P, dt, η_vp = 1.0e22 / (S * T), 3.0e10 / S, 1.0e6 / S, 5.0e6 / S, 3.0e10 / T, η_vp / (S * T)
    dp = DruckerPrager(C, 30.0, 0.0, η_vp)
    c = SeriesModel(LinearViscosity(η), IncompressibleElasticity(G), dp)
    others = (; P, dt, τ0 = (0.0,), P0 = (0.0,))
    # εII = τ/(2η_eff) + λ/2 with 1/η_eff = 1/η + 1/(G dt)
    η_eff = 1 / (1 / η + 1 / (G * dt))
    σ_y = C * dp.cosϕ + P * dp.sinϕ
    return (; c, dp, others, η_eff, η_vp, σ_y, P)
end

# Plastic branch, closed form: τ - σ_y = λ η_vp and εII = τ/(2η_eff) + λ/2 give
# τ = (2εII + σ_y/η_vp) / (1/η_eff + 1/η_vp) and dτ/dεII = 2 / (1/η_eff + 1/η_vp).
plastic_τ(m, ε) = (2ε + m.σ_y / m.η_vp) / (1 / m.η_eff + 1 / m.η_vp)
plastic_dτdε(m) = 2 / (1 / m.η_eff + 1 / m.η_vp)

@testset "yield switch" begin
    ε_SI = 4.272067545765916e-11

    @testset "SI root inside the yield surface keeps the plastic tangent" begin
        m = dp_case(1.0, 1.0)
        sol, vars = dp_solve(m.c, ε_SI, m.others)
        τ, λ = sol.x[1], sol.x[2]
        @test sol.converged
        # roundoff puts this root inside the yield surface: the case the switch must handle
        @test compute_F(m.dp, τ, m.P) < -1.0e-8
        @test λ > 0
        @test τ ≈ plastic_τ(m, ε_SI) rtol = 1.0e-10
        @test tangent(m.c, sol, vars, m.others) ≈ plastic_dτdε(m) rtol = 1.0e-6
    end

    @testset "O(1) units give the same scaled root and tangent" begin
        S, T = 1.0e6, 1 / ε_SI
        si, o1 = dp_case(1.0, 1.0), dp_case(S, T)
        sol_si, vars_si = dp_solve(si.c, ε_SI, si.others)
        sol_o1, vars_o1 = dp_solve(o1.c, ε_SI * T, o1.others)
        @test sol_si.x[1] / S ≈ sol_o1.x[1] rtol = 1.0e-10
        @test tangent(si.c, sol_si, vars_si, si.others) / (S * T) ≈
            tangent(o1.c, sol_o1, vars_o1, o1.others) rtol = 1.0e-6
    end

    @testset "IFT tangent against a central difference of the solve" begin
        δ = 1.0e-4
        # SI root at the kink: dτ/dε·εδ is far below one ulp of τ, so the
        # difference resolves only λ there, where the tangent is dλ/dεII.
        m = dp_case(1.0, 1.0)
        sol, vars = dp_solve(m.c, ε_SI, m.others)
        λ(e) = dp_solve(m.c, e, m.others)[1].x[2]
        fd_λ = (λ(ε_SI * (1 + δ)) - λ(ε_SI * (1 - δ))) / (2 * ε_SI * δ)
        @test ift_dxdε(m.c, sol.x, vars, m.others)[2] ≈ fd_λ rtol = 1.0e-6

        # with η_vp = 1e19 Pa·s the root sits well above the kink, so τ itself resolves the tangent
        m = dp_case(1.0, 1.0; η_vp = 1.0e19)
        sol, vars = dp_solve(m.c, ε_SI, m.others)
        τ(e) = dp_solve(m.c, e, m.others)[1].x[1]
        fd_τ = (τ(ε_SI * (1 + δ)) - τ(ε_SI * (1 - δ))) / (2 * ε_SI * δ)
        @test compute_F(m.dp, sol.x[1], m.P) > 1.0e-3 * m.σ_y
        @test tangent(m.c, sol, vars, m.others) ≈ fd_τ rtol = 1.0e-6
        @test tangent(m.c, sol, vars, m.others) ≈ plastic_dτdε(m) rtol = 1.0e-10
    end

    @testset "below yield the tangent is viscoelastic" begin
        m = dp_case(1.0, 1.0)
        # elastic trial stress 2η_eff ε is half the yield stress
        ε = m.σ_y / (4 * m.η_eff)
        sol, vars = dp_solve(m.c, ε, m.others)
        τ, λ = sol.x[1], sol.x[2]
        @test compute_F(m.dp, τ, m.P) < -0.4 * m.σ_y
        @test λ == 0
        @test τ ≈ 2 * m.η_eff * ε rtol = 1.0e-10
        @test tangent(m.c, sol, vars, m.others) ≈ 2 * m.η_eff rtol = 1.0e-10
    end

    @testset "cap roots at the kink converge" begin
        # SI rates whose root sits a few ulps inside the cap's yield surface
        pl = DruckerPragerCap(; C = 1.0e6, ϕ = 30.0, ψ = 0.0, η_vp = 1.0, Pt = -5.0e5)
        c = SeriesModel(LinearViscosity(1.0e22), Elasticity(3.0e10, 5.0e10), pl)
        others = (; dt = 3.0e10, τ0 = (0.0,), P0 = (5.0e6,))
        for ε in (9.771808272983909e-14, 3.379263481967431e-13)
            vars = (; ε, θ = 0.0)
            x0 = initial_guess_x(c, vars, (; τ = 0.0, P = 5.0e6, λ = 0.0), others)
            sol = solve(c, x0, vars, others; xnorm0 = normalisation_x(c, abs(x0[1]), ε), itermax = 100)
            τ, λ, P = sol.x[1], sol.x[2], sol.x[3]
            @test λ > 0
            # Duvaut-Lions consistency F = λ η_vp, on the scale of the cohesion
            @test abs(compute_F(pl, τ, P) - λ * pl.η_vp) / pl.C ≤ 1.0e-12
        end
    end
end
