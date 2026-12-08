using Test, StaticArrays, LinearAlgebra, ForwardDiff
using RheologyCalculator, RheologyCalculator.RheologyModels
import RheologyCalculator: _second_invariant_squared, second_invariant_value,
    compute_strain_rate, compute_stress, compute_residual

# Lean emits numerator/denominator pairs; keep them exact until testing Float64.
parse_lean_rational(value) = (
    (numerator, denominator) = split(value, '/');
    parse(BigInt, numerator) // parse(BigInt, denominator)
)

function lean_fixture_rows(name)
    lines = readlines(joinpath(@__DIR__, "..", "formal", "fixtures", name))
    return map(line -> map(parse_lean_rational, split(line, '\t')), lines[2:end])
end

# Julia counterparts of `networks` in formal/Export.lean (same parameters and
# history, springs in the order of `others.τ0`).
const lean_network_dt = 0.1
const lean_networks = let η₁ = LinearViscosity(2.0), η₂ = LinearViscosity(3.0),
        η₃ = LinearViscosity(2.5), η₄ = LinearViscosity(4.0), η₅ = LinearViscosity(1.5),
        G₁ = IncompressibleElasticity(5.0), G₂ = IncompressibleElasticity(3.5),
        Gb = IncompressibleElasticity(20.0), τ0 = (0.7, -0.3)
    Dict(
        "Maxwell" => (SeriesModel(η₁, G₁), τ0[1:1]),
        "KV" => (SeriesModel(η₁, ParallelModel(η₂, G₁)), τ0[1:1]),
        "mixed" => (SeriesModel(η₁, ParallelModel(η₂, SeriesModel(η₃, G₁))), τ0[1:1]),
        "Burgers" => (SeriesModel(η₁, G₁, ParallelModel(η₂, G₂)), τ0),
        "two_blocks" => (
            SeriesModel(η₁, ParallelModel(η₂, G₁), ParallelModel(η₃, SeriesModel(η₄, G₂))), τ0,
        ),
        "spring_and_subbranch" => (SeriesModel(η₁, ParallelModel(G₁, SeriesModel(η₃, G₂))), τ0),
        "two_springs_subbranch" => (
            SeriesModel(η₁, ParallelModel(η₂, SeriesModel(η₃, G₁, Gb))), τ0,
        ),
        "spring_free_nested" => (
            SeriesModel(η₁, ParallelModel(η₂, SeriesModel(η₃, ParallelModel(η₄, η₅)))), (),
        ),
    )
end

@testset "Lean specification correspondence" begin
    @testset "Voigt tensor invariants" begin
        rows = lean_fixture_rows("tensors.tsv")
        @test length(rows) == 7
        for row in rows
            tensor3 = Tuple(row[1:6])
            tensor2 = (row[1], row[2], row[6])
            for (tensor, squared) in ((tensor2, row[7]), (tensor3, row[8]))
                @test _second_invariant_squared(tensor...) == squared
                @test second_invariant_value(Float64.(tensor)) ≈ sqrt(Float64(squared))
                @test second_invariant_value(-3 .* Float64.(tensor)) ≈ 3 * sqrt(Float64(squared))
            end
        end
        @test second_invariant_value(-2.0) == -2.0
    end

    @testset "linear viscosity and scalar Maxwell" begin
        rows = lean_fixture_rows("maxwell.tsv")
        @test length(rows) == 8
        for row in rows
            η, G, dt, τ0, ε, τ, K, viscous_τ = row
            @test compute_stress(LinearViscosity(η); ε) == viscous_τ
            @test compute_strain_rate(LinearViscosity(η); τ = viscous_τ) == ε
            @test compute_strain_rate(LinearViscosity(η); τ) +
                compute_strain_rate(IncompressibleElasticity(G); τ = τ - τ0, dt) == ε

            c = SeriesModel(LinearViscosity(Float64(η)), IncompressibleElasticity(Float64(G)))
            vars = (; ε = Float64(ε))
            others = (; dt = Float64(dt), τ0 = (Float64(τ0),))
            x0 = initial_guess_x(c, vars, (; τ = 0.0), others)
            sol = solve(c, x0, vars, others)
            @test sol.converged
            @test sol[1] ≈ Float64(τ) atol = 1.0e-14 rtol = 1.0e-12
            @test all(abs.(compute_residual(c, sol.x, vars, others)) .≤ 1.0e-12)
            @test tangent(c, sol, vars, others) ≈ Float64(K) rtol = 1.0e-12
            @test only(elastic_stress_history(c, sol, vars.ε, others.τ0, others)) ≈
                Float64(τ) atol = 1.0e-14 rtol = 1.0e-12
        end
    end

    @testset "linear scalar networks" begin
        lines = readlines(joinpath(@__DIR__, "..", "formal", "fixtures", "networks.tsv"))
        @test length(lines) == 1 + 4 * length(lean_networks)
        for line in lines[2:end]
            name, values... = split(line, '\t')
            ε, τ, spring_stresses... = Float64.(parse_lean_rational.(values))
            c, τ0 = lean_networks[name]
            @test length(τ0) == length(spring_stresses)
            vars, others = (; ε), (; dt = lean_network_dt, τ0)
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0), others), vars, others)
            @test sol.converged
            @test sol[1] ≈ τ atol = 1.0e-12 rtol = 1.0e-10
            isempty(τ0) && continue
            history = elastic_stress_history(c, sol, ε, τ0, others)
            @test collect(history) ≈ collect(spring_stresses) atol = 1.0e-12 rtol = 1.0e-10
        end
    end

    @testset "bulk elements leave the deviatoric response unchanged" begin
        # Lean's `mixed` network with bulk elements added at every position:
        # they have no deviatoric response, so the stress and the spring
        # stress are those of `mixed`. The bulk springs take τ0 slots 1–3.
        bulk = SeriesModel(
            LinearViscosity(2.0), BulkElasticity(4.0),
            ParallelModel(
                LinearViscosity(3.0), BulkViscosity(1.0), BulkElasticity(6.0),
                SeriesModel(LinearViscosity(2.5), BulkViscosity(2.0), BulkElasticity(3.0), IncompressibleElasticity(5.0)),
            ),
        )
        τ0 = (0.0, 0.0, 0.0, 0.7)
        rows = filter(startswith("mixed\t"), readlines(joinpath(@__DIR__, "..", "formal", "fixtures", "networks.tsv")))
        @test length(rows) == 4
        for line in rows
            ε, τ, spring = Float64.(parse_lean_rational.(split(line, '\t')[2:end]))
            vars, others = (; ε, θ = 0.0), (; dt = lean_network_dt, τ0, P0 = (0.0, 0.0, 0.0, 0.0))
            sol = solve(bulk, initial_guess_x(bulk, vars, (; τ = 0.0, P = 0.0), others), vars, others)
            @test sol.converged
            @test sol[1] ≈ τ atol = 1.0e-12 rtol = 1.0e-10
            @test elastic_stress_history(bulk, sol, ε, τ0, others)[4] ≈ spring atol = 1.0e-12 rtol = 1.0e-10
        end
    end

    @testset "power-law viscosity" begin
        for (η, n, τ, ε, ηs) in lean_fixture_rows("power_law.tsv")
            r = PowerLawViscosity(Float64(η), Int(n))
            @test compute_strain_rate(r; τ = Float64(τ)) ≈ ε rtol = 1.0e-14
            @test compute_stress(r; ε = Float64(ε)) ≈ τ rtol = 1.0e-14
            # Both secant forms equal τ/(2ε) (`pl_secants_agree`).
            @test RheologyCalculator.compute_viscosity(r; ε = Float64(ε)) ≈ ηs rtol = 1.0e-14
            @test RheologyCalculator.compute_viscosity_parallel(r; τ = Float64(τ)) ≈ ηs rtol = 1.0e-14
        end
    end

    @testset "Drucker-Prager in series with a dashpot" begin
        # ϕ = ψ = 0, so the yield stress is C; rows below and above yield. The
        # law is homogeneous in stress and strain rate, so scaling C and ε by s
        # scales τ and λ by s: the yield band must not depend on the scale.
        for (η, ηvp, C, ε, τ, λ) in lean_fixture_rows("drucker_prager.tsv"), s in (1.0e-9, 1.0, 1.0e9)
            c = SeriesModel(LinearViscosity(Float64(η)), DruckerPrager(s * C, 0.0, 0.0, Float64(ηvp)))
            vars, others = (; ε = s * ε, θ = 0.0), (; P = 0.0)
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0, P = 0.0), others), vars, others)
            @test sol.converged
            @test collect(sol.x) ≈ s .* [τ, λ] atol = 1.0e-12 * s rtol = 1.0e-10
            # Yielding is symmetric in the sign of a scalar strain rate.
            vneg = (; ε = -s * ε, θ = 0.0)
            sneg = solve(c, initial_guess_x(c, vneg, (; τ = 0.0, P = 0.0), others), vneg, others)
            @test sneg.converged
            @test collect(sneg.x) ≈ s .* [-τ, λ] atol = 1.0e-12 * s rtol = 1.0e-10
        end
    end

    @testset "Drucker-Prager cap: yield function C¹ across the mode switch" begin
        # On the switch line (P, τ) = (py, 0) + s (pd - py, τd) both modes give
        # the same value (`modes_agree`) and the gradient (1, -k) in (τ, P)
        # (`gradients_agree`); probe just inside each mode.
        F = RheologyCalculator.RheologyModels.compute_F
        for (C, ϕ, ψ, Pt) in ((10.0e6, 30.0, 0.0, -1.0e5), (10.0e6, 30.0, 10.0, -2.0e6), (1.0, 20.0, 5.0, -0.3))
            r = RheologyCalculator.RheologyModels.DruckerPragerCap(; C, ϕ, ψ, Pt)
            for s in (0.3, 1.0, 2.0)
                τ, P = s * r.τd, r.py + s * (r.pd - r.py)
                h = 1.0e-7 * (abs(τ) + abs(P))
                # Outward normal of the switch line, pointing into mode 2.
                n = (r.py - r.pd, r.τd) ./ hypot(r.py - r.pd, r.τd)
                for side in (-1, 1)
                    τs, Ps = τ + side * h * n[1], P - side * h * n[2]
                    g = ForwardDiff.gradient(v -> F(r, v[1], v[2]), [τs, Ps])
                    @test g ≈ [1.0, -r.k] rtol = 1.0e-5
                end
                @test F(r, τ, P) ≈ τ - r.k * P - r.c atol = 1.0e-12 * (r.c + abs(P))
            end
        end
        # Dissipation 2τ ε_pl - P θ_pl per unit λ is τ - kq P above the line
        # through (pq, 0) and (pd, τd), b (τ² + P (P - pq)) / √(τ² + (P - pq)²)
        # below it (`DPCap.dissipation`), and nonnegative on and outside the
        # surface for ψ ≤ ϕ, -c/k < Pt ≤ 0 (`DPCap.dissipation_nonneg`).
        for (ϕ, ψ, f) in ((30.0, 0.0, 0.5), (30.0, 10.0, 0.0), (45.0, 45.0, 0.9))
            r = RheologyCalculator.RheologyModels.DruckerPragerCap(; C = 1.0e6, ϕ, ψ, Pt = -f * 1.0e6 * cotd(ϕ), η_vp = 0.0)
            modes = Set{Bool}()
            for τ in range(0.0, 6.0e6, length = 13), P in range(-4.0e6, 8.0e6, length = 25)
                F(r, τ, P) ≥ 0 || continue
                D = 2τ * compute_strain_rate(r; τ, λ = 1.0, P) -
                    P * RheologyCalculator.compute_volumetric_strain_rate(r; τ, λ = 1.0, P)
                line = τ * (r.pq - r.pd) ≥ r.τd * (r.pq - P)
                push!(modes, line)
                Dlean = line ? τ - r.kq * P : r.b * (τ^2 + P * (P - r.pq)) / hypot(τ, P - r.pq)
                @test D ≈ Dlean rtol = 1.0e-12 atol = 1.0e-12 * r.c
                @test D ≥ 0
            end
            @test length(modes) == 2
        end
    end

    @testset "yield surfaces and rate-and-state friction" begin
        RM = RheologyCalculator.RheologyModels
        # Hyperbolic: tensile vertex on the surface (`tensile_vertex`), within
        # |A| of Drucker-Prager (`near_drucker_prager`).
        h = RM.Hyperbolic(; C = 1.0e6, ϕ = 30.0, ψ = 5.0, Pt = -5.0e5)
        A = h.C * h.cosϕ + h.Pt * h.sinϕ
        @test abs(RM.compute_F(h, 0.0, h.Pt)) ≤ 1.0e-9 * h.C
        for τ in (0.0, 3.0e5, 2.0e6), P in (-4.0e5, 0.0, 5.0e6)
            dp = abs(τ) - (P * h.sinϕ + h.C * h.cosϕ)
            @test dp - 1.0e-9 * h.C ≤ RM.compute_F(h, τ, P) ≤ dp + abs(A) + 1.0e-9 * h.C
        end
        # Modified Cam-Clay: vertices and crest on the surface.
        m = RM.ModCamClay(; M = 0.9, N = 0.5, r = 1.0e8, β = 0.1, Pt = -1.0e5)
        for (τ, P) in ((0.0, m.Pt), (m.M * m.r, m.Pt + m.r), (0.0, m.Pt + m.r + m.r * sqrt(m.β)))
            @test abs(RM.compute_F(m, τ, P)) ≤ 1.0e-12 * m.r^2
        end
        # Flow rule of the cap models: ε_pl = λ ∂Q/∂τ / 2, θ_pl = -λ ∂Q/∂P. The
        # total plastic dissipation 2τ ε_pl - P θ_pl is λ (τ Q_τ + P Q_P)
        # (`ModCamClay.dissipation`) and nonnegative at or outside the yield
        # surface for N ≤ M (`ModCamClay.dissipation_nonneg`).
        for N in (0.5, 0.9)
            mc = RM.ModCamClay(; M = 0.9, N, r = 1.0e8, β = 0.1, Pt = -1.0e5)
            λ = 2.0e-22
            nF = 0
            for τ in range(0.0, 2.0e8, length = 9), P in range(-2.0e8, 3.0e8, length = 11)
                RM.compute_F(mc, τ, P) ≥ 0 || continue
                nF += 1
                ε = compute_strain_rate(mc; τ, λ, P)
                θ = RheologyCalculator.compute_volumetric_strain_rate(mc; τ, λ, P)
                b = P < mc.Pt + mc.r ? 1.0 : mc.β
                D = λ * (τ * 2τ / mc.N^2 + P * 2 * (P - mc.Pt - mc.r) / b)
                @test 2τ * ε - P * θ ≈ D rtol = 1.0e-12 atol = 1.0e-12 * abs(λ) * mc.r^2
                @test D ≥ 0
            end
            @test nF > 20
        end
        # Dilatant Drucker-Prager and Hyperbolic: dissipation 2τ ε_pl - P θ_pl
        # matches the flow rule and is nonnegative at or outside the yield
        # surface for ψ ≤ ϕ ≤ 60°, Pt ≤ 0 (`dp_dilatant_dissipation_nonneg`,
        # `Hyperbolic.dissipation_nonneg`).
        λ = 2.0e-13
        for (ϕ, ψ) in ((30.0, 0.0), (30.0, 10.0), (45.0, 45.0)), Pt in (-5.0e5, 0.0)
            dp = DruckerPrager(1.0e6, ϕ, ψ, 0.0)
            hy = RM.Hyperbolic(; C = 1.0e6, ϕ, ψ, η_vp = 0.0, Pt)
            nF = 0
            for τ in range(-5.0e6, 5.0e6, length = 11), P in range(-2.0e6, 6.0e6, length = 9)
                if RM.compute_F(dp, τ, P) > 0
                    D = 2τ * compute_strain_rate(dp; τ, λ, P) - P * RheologyCalculator.compute_volumetric_strain_rate(dp; τ, λ, P)
                    @test D ≈ λ * (abs(τ) - P * dp.sinψ) rtol = 1.0e-12
                    @test D ≥ 0
                end
                RM.compute_F(hy, τ, P) ≥ 0 || continue
                nF += 1
                D = 2τ * compute_strain_rate(hy; τ, λ, P) - P * RheologyCalculator.compute_volumetric_strain_rate(hy; τ, λ, P)
                Aψ = hy.C * hy.cosΨ + Pt * hy.sinΨ
                @test D ≈ λ * (τ^2 / sqrt(τ^2 + Aψ^2) - P * hy.sinΨ) rtol = 1.0e-12 atol = 1.0e-12 * λ * hy.C
                @test D ≥ -1.0e-12 * λ * hy.C
            end
            @test nF > 10
        end
        # Golchin: `Af` divides by 2 (Pc - Pt), so the vertices (β Pt, Pt) and
        # (β Pc, Pc) lie on the surface (`Golchin.vertices`). Dividing by 2 Pc
        # instead misses the tensile vertex whenever Pt ≠ 0
        # (`Golchin.pc_denominator_tensile_vertex_iff`). Julia evaluates the
        # surface at |τ|, so a vertex with β P < 0 is not on it.
        for Pt in (0.0, -1.0e7, -1.0e8), γ in (0.0, 0.5, 2.0), β in (0.0, 0.1)
            g = RM.Golchin(; γ, β, Pt)
            scale = abs(RM.compute_F(g, 0.0, (g.Pt + g.Pc) / 2))
            for P in (g.Pt, g.Pc)
                g.β * P ≥ 0 || continue
                @test abs(RM.compute_F(g, g.β * P, P)) ≤ 1.0e-12 * scale
            end
        end
        # Rate-and-state (explicit state): stress and strain rate are inverse
        # above the cohesion (`stress_rate`, `rate_stress`).
        rs = RM.RateStateFriction(0.0, 0.6, 1.0e-9, 0.01, 0.015, 0.01, 1.0e6, 100.0)
        args = (; Ω_old = 0.5, P = 1.0e8, dt = 1.0)
        for τ in (1.0e6, 5.0e7, 6.5e7)
            ε = compute_strain_rate(rs; τ, args...)
            @test compute_stress(rs; ε, args...) ≈ τ rtol = 1.0e-10
        end
        for ε in (0.0, 1.0e-15, 1.0e-9)
            τ = compute_stress(rs; ε, args...)
            @test compute_strain_rate(rs; τ, args...) ≈ ε rtol = 1.0e-8 atol = 1.0e-30
        end
        # State update: exp(update_Ω) is the exact solution of the aging law
        # dΘ/dt = V₀/L - V Θ/L at constant V (`theta_aging`); the small-step
        # branch is its first-order expansion (`theta_small_step`).
        θ(V, Θ₀, t) = rs.V₀ / V + (Θ₀ - rs.V₀ / V) * exp(-V * t / rs.L)
        for ε in (1.0e-14, 1.0e-12, 1.0e-10), Ω_old in (-2.0, 0.5, log(1.0e8)), dt in (1.0e-3, 1.0, 1.0e5)
            V = 2 * rs.D * ε
            Θ = exp(RM.update_Ω(rs; ε, Ω_old, dt))
            x = V * dt / rs.L
            @test Θ ≈ θ(V, exp(Ω_old), dt) rtol = x ≤ 1.0e-6 ? 10 * x^2 + 1.0e-12 : 1.0e-12
        end
    end

    @testset "volumetric equations" begin
        # Deviatoric and volumetric passes of one composite, with spring
        # histories present (all zero) and nonzero pressure histories.
        c = SeriesModel(
            LinearViscosity(2.0), Elasticity(5.0, 3.0),
            ParallelModel(BulkViscosity(4.0), BulkElasticity(2.0), SeriesModel(LinearViscosity(1.0), BulkElasticity(6.0))),
            ParallelModel(LinearViscosity(3.0), IncompressibleElasticity(7.0)),
        )
        law, eq_rows... = map(l -> split(l, '\t'), readlines(joinpath(@__DIR__, "..", "formal", "fixtures", "volumetric.tsv"))[2:end])
        ε, θ, τ, P, A_dev, A_vol = Float64.(parse_lean_rational.(law[2:7]))
        vars = (; ε, θ)
        others = (; dt = lean_network_dt, τ0 = (0.0, 0.0, 0.0, 0.0), P0 = (0.3, -0.2, 0.5, 0.0))
        eqs = RheologyCalculator.generate_equations(c)
        @test length(eqs) == length(eq_rows)
        for (eq, (self, parent, children, _, _)) in zip(eqs, eq_rows)
            @test eq.self == parse(Int, self)
            @test eq.parent == parse(Int, parent)
            @test collect(eq.child) == (isempty(children) ? Int[] : parse.(Int, split(children, ',')))
        end
        x = SVector(ntuple(i -> i / 7 - 1 / 3, length(eqs)))
        expected = [Float64(parse_lean_rational(r[4])) for r in eq_rows]
        @test collect(compute_residual(c, x, vars, others)) ≈ expected atol = 1.0e-12 rtol = 1.0e-10
        sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0, P = 0.0), others), vars, others)
        @test sol.converged
        @test collect(sol.x) ≈ [Float64(parse_lean_rational(r[5])) for r in eq_rows] rtol = 1.0e-10
        @test sol[1] ≈ τ rtol = 1.0e-10
        @test sol[5] ≈ P rtol = 1.0e-10
        @test sol.iterations == 1
        # The passes are decoupled: dτ/dθ = dP/dε = 0.
        @test tangent_block(c, sol, vars, others) ≈ [1 / A_dev 0; 0 1 / A_vol] atol = 1.0e-12
    end

    @testset "tensor history reduction" begin
        # Spring histories of `tensorNetworks` in formal/Export.lean.
        τa, τb = (0.7, -0.2, 0.5), (-0.3, 0.4, -0.25)
        lines = readlines(joinpath(@__DIR__, "..", "formal", "fixtures", "tensor_networks.tsv"))
        @test length(lines) == 1 + 4 * length(lean_networks)
        for line in lines[2:end]
            name, values... = split(line, '\t')
            v = Float64.(parse_lean_rational.(values))
            ε, H, τ = Tuple(v[1:3]), Tuple(v[4:6]), Tuple(v[7:9])
            springs = [Tuple(v[i:(i + 2)]) for i in 10:3:length(v)]
            c, τ0_scalar = lean_networks[name]
            τ0 = (τa, τb)[1:length(τ0_scalar)]
            vars, others = (; ε), (; dt = lean_network_dt, τ0)
            # Without springs the correction is a scalar zero that broadcasts against ε.
            H_julia = map(zero, ε) .+ effective_strain_rate_correction(c, ε, τ0, others)
            @test collect(H_julia) ≈ collect(H) atol = 1.0e-14
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0), others), vars, others)
            @test sol.converged
            @test sol[1] ≈ second_invariant_value(τ) atol = 1.0e-12 rtol = 1.0e-10
            E = ε .+ H
            EII = second_invariant_value(E)
            if !iszero(EII)
                # τ = τ_II n with n = (ε + H) / E_II
                @test collect(sol[1] .* E ./ EII) ≈ collect(τ) atol = 1.0e-12 rtol = 1.0e-10
            end
            isempty(τ0) && continue
            history = elastic_stress_history(c, sol, ε, τ0, others)
            for (σ_julia, σ_lean) in zip(history, springs)
                @test collect(σ_julia) ≈ collect(σ_lean) atol = 1.0e-12 rtol = 1.0e-10
            end
        end
    end

    @testset "generated equations and residuals" begin
        # Julia counterparts of `trees` in formal/Export.lean (no elastic history).
        η(v) = LinearViscosity(v)
        G(v) = IncompressibleElasticity(v)
        models = Dict(
            "Burgers" => (SeriesModel(η(2.0), G(5.0), ParallelModel(η(3.0), G(3.5))), (0.0, 0.0)),
            "two_blocks" => (
                SeriesModel(η(2.0), ParallelModel(η(3.0), G(5.0)), ParallelModel(η(2.5), SeriesModel(η(4.0), G(3.5)))),
                (0.0, 0.0),
            ),
            "deep" => (SeriesModel(η(2.0), ParallelModel(η(3.0), SeriesModel(η(2.5), ParallelModel(η(4.0), η(1.5))))), ()),
            "siblings" => (
                SeriesModel(
                    η(2.0), G(5.0),
                    ParallelModel(η(3.0), SeriesModel(η(2.5), G(3.5)), SeriesModel(η(4.0))),
                    ParallelModel(η(1.5), SeriesModel(η(3.0), ParallelModel(η(2.5), η(4.0)))),
                ),
                (0.0, 0.0),
            ),
        )
        rows = Dict(name => [] for name in keys(models))
        for line in readlines(joinpath(@__DIR__, "..", "formal", "fixtures", "equations.tsv"))[2:end]
            name, fields... = split(line, '\t')
            push!(rows[name], fields)
        end
        for (name, (c, τ0)) in models
            law, eq_rows... = rows[name]
            ε, A, _, τ = Float64.(parse_lean_rational.(law[2:end]))
            vars, others = (; ε), (; dt = lean_network_dt, τ0)
            eqs = RheologyCalculator.generate_equations(c)
            @test length(eqs) == length(eq_rows)
            for (eq, (self, parent, children, _)) in zip(eqs, eq_rows)
                @test eq.self == parse(Int, self)
                @test eq.parent == parse(Int, parent)
                @test collect(eq.child) == (isempty(children) ? Int[] : parse.(Int, split(children, ',')))
            end
            # Lean's trial point: x[i] = i/7 - 1/3.
            x = SVector(ntuple(i -> i / 7 - 1 / 3, length(eqs)))
            residual = compute_residual(c, x, vars, others)
            expected = [Float64(parse_lean_rational(r[4])) for r in eq_rows]
            @test collect(residual) ≈ expected atol = 1.0e-12 rtol = 1.0e-10
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0), others), vars, others)
            @test sol.converged
            @test sol[1] ≈ τ rtol = 1.0e-10
            # Lean's constructed root of the generated system (`exists_root`).
            root = [Float64(parse_lean_rational(r[5])) for r in eq_rows]
            @test collect(sol.x) ≈ root rtol = 1.0e-10
            # Affine residual: one Newton step (`newton_affine`); tangent 1/A
            # (`hasDerivAt_root`), the same along every tensor direction
            # (`hasFDerivAt_stress`).
            @test sol.iterations == 1
            @test tangent(c, sol, vars, others) ≈ 1 / A rtol = 1.0e-10
            vars_t = (; ε = (0.1, -0.1, 0.05))
            sol_t = solve(c, initial_guess_x(c, vars_t, (; τ = 0.0), others), vars_t, others)
            @test tangent_tensor(c, sol_t, vars_t, others) ≈ I / A atol = 1.0e-12
        end
    end

    @testset "Maxwell tensor update and tangent" begin
        # Apply the proved scalar constitutive identity to each tensor component.
        η, G, dt = 2.0, 5.0, 0.1
        c = SeriesModel(LinearViscosity(η), IncompressibleElasticity(G))
        K = 2 * η * G * dt / (η + G * dt)
        for (ε, τ0) in (
                ((0.2, -0.1, 0.3), (-0.7, 0.4, 0.2)),
                ((0.2, -0.1, -0.1, 0.3, -0.2, 0.4), (-0.7, 0.4, 0.3, 0.1, 0.5, -0.2)),
            )
            vars, others = (; ε), (; dt, τ0 = (τ0,))
            sol = solve(c, initial_guess_x(c, vars, (; τ = 0.0), others), vars, others)
            expected = η / (η + G * dt) .* (τ0 .+ 2 * G * dt .* ε)
            τ = only(elastic_stress_history(c, sol, ε, others.τ0, others))
            @test collect(τ) ≈ collect(expected) rtol = 1.0e-12
            @test sol[1] ≈ second_invariant_value(expected) rtol = 1.0e-12
            J = tangent_tensor(c, sol, vars, others)
            for i in axes(J, 1), j in axes(J, 2)
                @test J[i, j] ≈ (i == j ? K : 0.0) atol = 1.0e-12
            end
        end
    end
end
