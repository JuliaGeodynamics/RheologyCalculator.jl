module

public import Rheology

@[expose] public section

open Rheology

def ratText (q : ℚ) : String := s!"{q.num}/{q.den}"
def dt : ℚ := 1 / 10
/-- Networks mirroring Julia composites (n-ary composites as right-nested binary
ones, direct leafs before branches), with spring histories `τa`, `τb`, and the
depth-first indices of their springs. -/
def networksOf {V : Type} [AddCommGroup V] [Module ℚ V] (τa τb : V) :
    List (String × Net ℚ V × List Nat) :=
  let d (η : ℚ) : Net ℚ V := .dashpot η
  let s (G : ℚ) (τ₀ : V) : Net ℚ V := .spring G dt τ₀
  [("Maxwell", .series (d 2) (s 5 τa), [1]),
  ("KV", .series (d 2) (.parallel (d 3) (s 5 τa)), [2]),
  ("mixed", .series (d 2) (.parallel (d 3) (.series (d (5/2)) (s 5 τa))), [3]),
  ("Burgers", .series (d 2) (.series (s 5 τa) (.parallel (d 3) (s (7/2) τb))), [1, 3]),
  ("two_blocks", .series (d 2) (.series (.parallel (d 3) (s 5 τa))
    (.parallel (d (5/2)) (.series (d 4) (s (7/2) τb)))), [2, 5]),
  ("spring_and_subbranch",
    .series (d 2) (.parallel (s 5 τa) (.series (d (5/2)) (s (7/2) τb))), [1, 3]),
  ("two_springs_subbranch", .series (d 2) (.parallel (d 3)
    (.series (d (5/2)) (.series (s 5 τa) (s 20 τb)))), [3, 4]),
  ("spring_free_nested",
    .series (d 2) (.parallel (d 3) (.series (d (5/2)) (.parallel (d 4) (d (3/2))))), [])]

def networks : List (String × Net ℚ ℚ × List Nat) := networksOf (7/10 : ℚ) (-3/10)

/-- 2D tensors in Voigt components `(xx, yy, xy)`; the histories are not
coaxial with each other or with the applied strain rates. -/
abbrev T2 := Fin 3 → ℚ

def tensorNetworks : List (String × Net ℚ T2 × List Nat) :=
  networksOf (![7/10, -1/5, 1/2] : T2) ![-3/10, 2/5, -1/4]

def dl (η : ℚ) : ℚ × ℚ := (1 / (2 * η), 0)
def sl (G : ℚ) : ℚ × ℚ := (1 / (2 * G * dt), 0)

/-- Composites mirroring Julia models, without elastic history. -/
def trees : List (String × Composite ℚ) := [
  ("Burgers", .node [dl 2, sl 5] [.node [dl 3, sl (7/2)] []]),
  ("two_blocks", .node [dl 2] [.node [dl 3, sl 5] [], .node [dl (5/2)] [.node [dl 4, sl (7/2)] []]]),
  ("deep", .node [dl 2] [.node [dl 3] [.node [dl (5/2)] [.node [dl 4, dl (3/2)] []]]]),
  ("siblings", .node [dl 2, sl 5]
    [.node [dl 3] [.node [dl (5/2), sl (7/2)] [], .node [dl 4] []],
     .node [dl (3/2)] [.node [dl 3] [.node [dl (5/2), dl 4] []]]])]

def trialX (ε : ℚ) (i : ℕ) : ℚ := if i = 0 then ε else (i : ℚ) / 7 - 1 / 3

/-- Bulk element with modulus `K` and pressure history `P₀`:
`θ = -(P - P₀)/(KΔt)`. -/
def bl (K P₀ : ℚ) : ℚ × ℚ := (-1 / (K * dt), P₀ / (K * dt))

/-- Julia's `SeriesModel(LinearViscosity(2), Elasticity(5, 3),
ParallelModel(BulkViscosity(4), BulkElasticity(2), SeriesModel(LinearViscosity(1),
BulkElasticity(6))), ParallelModel(LinearViscosity(3), IncompressibleElasticity(7)))`
with `τ0 = 0` and `P0 = (3/10, -1/5, 1/2, 0)`. Deviatoric pass: bulk elements
add no deviatoric stress or strain rate. Volumetric pass: incompressible elements
add no volumetric strain rate, and the incompressible block is pruned. -/
def volDeviatoric : Composite ℚ :=
  .node [dl 2, sl 5] [.node [] [.node [dl 1] []], .node [dl 3, sl 7] []]
def volVolumetric : Composite ℚ :=
  .node [bl 3 (3/10)] [.node [(-1 / 4, 0), bl 2 (-1/5)] [.node [bl 6 (1/2)] []]]

def row (xs : List ℚ) : String := String.intercalate "\t" (xs.map ratText) ++ "\n"

def components (a : T2) : List ℚ := [a 0, a 1, a 2]

/-- Exact rational specializations of the same definitions used in the proofs. -/
def main : IO Unit := do
  let tensors : List (Voigt3 ℚ) := [
    ![0, 0, 0, 0, 0, 0],
    ![1, -1, 0, 0, 0, 0],
    ![1, 2, -3, 4, 5, 6],
    ![-1/2, 3/4, -1/4, -2/3, 5/7, -4/5],
    ![0, 0, 0, 1, 0, 0],
    ![0, 0, 0, 0, 1, 0],
    ![0, 0, 0, 0, 0, 1]]
  let tensorRows := tensors.map fun a =>
    row ((List.finRange 6).map a ++ [invariantSquared2D ![a 0, a 1, a 5],
      invariantSquared3D a])
  IO.FS.writeFile "fixtures/tensors.tsv"
    ("xx\tyy\tzz\tyz\txz\txy\tsquared2D\tsquared3D\n" ++ String.join tensorRows)
  let cases : List (ℚ × ℚ × ℚ × ℚ × ℚ) := [
    (2, 5, 1/10, 7/10, 1/100),
    (2, 5, 1/10, 7/10, -1/100),
    (2, 5, 1/10, 7/10, 0),
    (2, 5, 1/10, -7/10, 1/100),
    (2, 5, 1/10, -7/10, 0),
    (2, 5, 1/10, 0, 0),
    (2, 5, 1/10, 7/10, -7/10),
    (3/7, 11/3, 2/5, -13/7, -1/9)]
  let maxwellRows := cases.map fun (η, G, dt, τ₀, ε) =>
    row [η, G, dt, τ₀, ε, maxwellStress η G dt τ₀ ε, maxwellTangent η G dt,
      viscousStress η ε]
  IO.FS.writeFile "fixtures/maxwell.tsv"
    ("eta\tG\tdt\tprevious_stress\trate\tstress\ttangent\tviscous_stress\n" ++
      String.join maxwellRows)
  let networkRows := networks.flatMap fun (name, n, springs) =>
    [7/10, -7/10, 0, 1/100].map fun (ε : ℚ) =>
      let τ := n.stress ε
      let σ := n.leafStresses τ ε
      name ++ "\t" ++ row ([ε, τ] ++ springs.map fun i => σ.getD i 0)
  let treeRows := trees.flatMap fun (name, t) =>
    let ε : ℚ := 7 / 10
    let law := t.law true
    (name ++ "\tlaw\t" ++ row [ε, law.1, law.2, (ε - law.2) / law.1]) ::
      (t.equations 0 1 true).map fun e =>
        name ++ "\t" ++ toString e.self ++ "\t" ++ toString e.parent ++ "\t" ++
          String.intercalate "," (e.children.map toString) ++ "\t" ++
          row [Composite.residual (trialX ε) e, t.vals true 1 ε e.self]
  IO.FS.writeFile "fixtures/equations.tsv"
    ("case\tself|law\tparent|rate\tchildren|A\tresidual|B\troot|stress\n" ++ String.join treeRows)
  let volRows :=
    let ε : ℚ := 7 / 10
    let θ : ℚ := -3 / 10
    let t := volDeviatoric
    let u := volVolumetric
    let eqRow (input : ℚ) (root : ℕ → ℚ) (e : Equation ℚ) :=
      toString e.self ++ "\t" ++ toString e.parent ++ "\t" ++
        String.intercalate "," (e.children.map toString) ++ "\t" ++
        row [Composite.residual (trialX input) e, root e.self]
    ("law\t" ++ row [ε, θ, (ε - (t.law true).2) / (t.law true).1,
        (θ - (u.law true).2) / (u.law true).1, (t.law true).1, (u.law true).1]) ::
      ((t.equations 0 1 true).map (eqRow ε (t.vals true 1 ε)) ++
        (u.equations 0 (t.size + 1) true).map (eqRow θ (u.vals true (t.size + 1) θ)))
  IO.FS.writeFile "fixtures/volumetric.tsv"
    ("self|law\tparent|rate\tchildren|dilation\tresidual|stress\troot|pressure\tA_deviatoric\tA_volumetric\n" ++
      String.join volRows)
  let plRows := [(1/4 : ℚ), 3/2, 2].flatMap fun η => [(1/2 : ℚ), 3/2, 2].map fun τ =>
    let ε := plRateNat η τ 3
    row [η, 3, τ, ε, τ / (2 * ε)]
  IO.FS.writeFile "fixtures/power_law.tsv" ("eta\tn\tstress\trate\tsecant_viscosity\n" ++ String.join plRows)
  -- ϕ = ψ = 0: yield stress `Y = C`.
  let dpRows := [(1/5 : ℚ), 1, 3].map fun ε =>
    let (η, ηvp, C) : ℚ × ℚ × ℚ := (3/2, 1/2, 2)
    let τ := dpSeriesStress η ηvp C ε
    row [η, ηvp, C, ε, τ, dpLambda ηvp (τ - C)]
  IO.FS.writeFile "fixtures/drucker_prager.tsv"
    ("eta\teta_vp\tC\trate\tstress\tlambda\n" ++ String.join dpRows)
  let rates : List T2 := [![1/10, -1/10, 0], ![0, 0, 1/10], ![-1/10, 1/10, 0], ![0, 0, 0]]
  let tensorRows := tensorNetworks.flatMap fun (name, n, springs) =>
    rates.map fun ε =>
      let τ := n.stress ε
      let σ := n.leafStresses τ ε
      name ++ "\t" ++ row (components ε ++ components n.history ++ components τ ++
        springs.flatMap fun i => components (σ.getD i 0))
  IO.FS.writeFile "fixtures/tensor_networks.tsv"
    ("case\trate(xx,yy,xy)\thistory(3)\tstress(3)\tspring_stresses(3 each)...\n" ++
      String.join tensorRows)
  IO.FS.writeFile "fixtures/networks.tsv"
    ("case\trate\tstress\tspring_stresses...\n" ++ String.join networkRows)
