# Type-stability regression tests for ACE basis / model evaluation.
#
# Background. Evaluating a `LinearACEModel` via the `ProductEvaluator`
# (`evaluate(model, cfg)`) accumulates a "site value" in a local `val`
# variable, see `evaluate(V::ProductEvaluator, cfg)` in `evaluator.jl`. Because
# `symreal` (e.g. `Base.real`) can map a complex-valued property to a
# real-valued one, and the 0-order constant term was previously added without
# `symreal`, `val` widened to a small real/complex `Union` -- a genuine type
# instability that `@inferred` flags (JET `@report_opt` stays silent because it
# is union-split with no runtime dispatch / no allocations). It showed up for
# `EuclideanVector` with `isreal=true`; matrices happened to be stable only
# because `real(::AbstractEuclideanMatrix)` is type-preserving.
#
# The fix (function barrier + consistent constant term in `evaluator.jl`) makes
# the model path concretely inferred for every feature kind. These tests pin
# that, and also check the `SymmetricBasis` evaluation path (which was already
# stable). NB: this file is intentionally NOT wired into runtests.jl yet.

using ACEfrictionCore, StaticArrays, Test, LinearAlgebra, BenchmarkTools
using ACEfrictionCore: evaluate, evaluate!, SymmetricBasis, PIBasis, LinearACEModel
using ACEfrictionCore.Random: rand_vec3
using JET

# ---- shared setup ---------------------------------------------------------
maxdeg = 5
ord    = 2
Bsel   = SimpleSparseBasis(ord, maxdeg)
B1p    = ACEfrictionCore.Utils.RnYlm_1pbasis(; maxdeg=maxdeg)
cfg    = ACEConfig([ State(rr = rand_vec3(B1p["Rn"])) for _ = 1:10 ])

_props = ( Invariant       = ACEfrictionCore.Invariant(Float64),
           EuclideanVector = ACEfrictionCore.EuclideanVector(Float64),
           EuclideanMatrix = ACEfrictionCore.EuclideanMatrix(Float64),
           SymEuclMatrix   = ACEfrictionCore.SymmetricEuclideanMatrix(Float64) )

_basis(φ) = SymmetricBasis(φ, PIBasis(B1p, Bsel; property=φ); isreal=true)

# ---- diagnostic helper (ENV["ACE_TS_DIAG"]="1") ---------------------------
# Prints JET reports + allocation benchmarks for both the basis and model
# evaluation paths (used to capture before/after baselines manually).
function _diagnose()
   for (name, φ) in pairs(_props)
      basis = _basis(φ)
      model = LinearACEModel(basis, randn(length(basis)))
      println("\n=== ", name, " : evaluate(basis, cfg) ===")
      display(@report_opt evaluate(basis, cfg))
      show(stdout, MIME"text/plain"(), @benchmark evaluate($basis, $cfg)); println()
      println("\n=== ", name, " : evaluate(model, cfg) ===")
      display(@report_opt evaluate(model, cfg))
      show(stdout, MIME"text/plain"(), @benchmark evaluate($model, $cfg)); println()
   end
end

if get(ENV, "ACE_TS_DIAG", "0") == "1"
   _diagnose()
else
   @testset "type stability" begin
      for (name, φ) in pairs(_props)
         @testset "$name" begin
            basis = _basis(φ)
            model = LinearACEModel(basis, randn(length(basis)))

            # SymmetricBasis evaluation (already stable, guard against regressions)
            @test (@inferred evaluate(basis, cfg)) isa AbstractVector
            B = evaluate(basis, cfg)
            @test (@inferred evaluate!(B, basis, cfg)) isa AbstractVector

            # LinearACEModel / ProductEvaluator site value (the fixed path)
            @inferred evaluate(model, cfg)
            @test_opt target_modules=(ACEfrictionCore,) evaluate(model, cfg)
         end
      end
   end
end
