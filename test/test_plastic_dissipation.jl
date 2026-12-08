@testset "plastic dissipation is nonnegative at yield" begin
    RM = RheologyCalculator.RheologyModels
    # Dissipation 2τ ε_pl - P θ_pl of a plastic law at (τ, P), per unit λ.
    dissipation(p, τ, P) = 2τ * compute_strain_rate(p; τ, λ = 1.0, P) -
        P * RheologyCalculator.compute_volumetric_strain_rate(p; τ, λ = 1.0, P)

    # DruckerPragerCap with ψ ≤ ϕ and the tensile cutoff between the
    # Drucker-Prager apex and zero, -C cot ϕ < Pt ≤ 0: on and outside the surface.
    for ϕ in (10.0, 30.0, 60.0), ψ in (0.0, 10.0, 30.0), f in (0.0, 0.5, 0.99)
        ψ ≤ ϕ || continue
        p = RM.DruckerPragerCap(; C = 1.0e6, ϕ, ψ, Pt = -f * 1.0e6 * cotd(ϕ), η_vp = 0.0)
        pts = [(τ, P) for τ in range(0.0, 8.0e6, length = 41), P in range(-8.0e6, 1.2e7, length = 81) if RM.compute_F(p, τ, P) ≥ 0]
        @test length(pts) > 100
        @test all(((τ, P),) -> dissipation(p, τ, P) ≥ 0, pts)
    end

    # Golchin at its default shape parameters, on the yield surface. The sign is
    # not guaranteed for all parameters: it is negative somewhere on the surface
    # for N > M, for α = 2, and for γ = 2 with N = 0.3, M ≥ 0.9.
    for Pt in (0.0, -1.0e7), β in (0.0, 0.1)
        p = RM.Golchin(; β, Pt)
        for P in range(p.Pt, p.Pc, length = 52)[2:(end - 1)]
            lo, hi = 0.0, 1.0e10
            @test RM.compute_F(p, lo, P) < 0 < RM.compute_F(p, hi, P)
            for _ in 1:200
                m = (lo + hi) / 2
                RM.compute_F(p, m, P) < 0 ? (lo = m) : (hi = m)
            end
            τ = hi
            @test dissipation(p, τ, P) ≥ 0
        end
    end
end
