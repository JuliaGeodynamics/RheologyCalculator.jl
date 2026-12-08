module

-- `import all` exposes theorem bodies; a plain import hides them from the audit.
import all Rheology.Tensor
import all Rheology.Materials
import all Rheology.Maxwell
import all Rheology.Network
import all Rheology.Equations
import all Rheology.History
import all Rheology.Closure
import all Rheology.Encoding
import all Rheology.Tangent
import all Rheology.PowerLaw
import all Rheology.DruckerPrager
import all Rheology.DruckerPragerCap
import all Rheology.YieldSurfaces
public import Rheology
import Lean.Util.CollectAxioms

open Lean Elab Command in
run_cmd do
  let env ← getEnv
  let audited := [`Rheology.Tensor, `Rheology.Materials, `Rheology.Maxwell, `Rheology.Network,
    `Rheology.Equations, `Rheology.History, `Rheology.Closure, `Rheology.Encoding, `Rheology.Tangent, `Rheology.PowerLaw, `Rheology.DruckerPrager, `Rheology.DruckerPragerCap, `Rheology.YieldSurfaces]
  for mod in env.header.moduleNames do
    if (`Rheology).isPrefixOf mod && mod != `Rheology && !audited.contains mod then
      throwError "Module {mod} is not audited; add `import all {mod}` to Audit.lean"
  let allowed := [`propext, `Classical.choice, `Quot.sound]
  let mut count : Nat := 0
  for (name, info) in env.constants.toList do
    if (`Rheology).isPrefixOf name then
      for axiomName in ← collectAxioms name do
        unless allowed.contains axiomName do
          throwError "{name} depends on forbidden axiom {axiomName}"
      if info.isTheorem then
        count := count + 1
  if count < 250 then
    throwError "Only {count} Rheology theorems were audited"
  logInfo m!"Audited {count} Rheology theorems; only standard logical axioms allowed."
