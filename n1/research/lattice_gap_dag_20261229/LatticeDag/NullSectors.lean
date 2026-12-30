import LatticeDag.FieldNodes

/-!
# `NullFields` from the short distance limit in the vacua

`NullFields` says that up to each dimension there are at most as many null fields as in the free theory. In almost every sector `SectorFreeLimit` gives rescaled two-point functions of fields of `P.R`,
and their limit vanishes only on free null labels. A null label contributes 0 to each of these functions, so the null space of the limit is at least as large (`rank_dim`). One good sector is enough.
So the leaf `FreeLimitLevel` (or `FreeLimit`), the same statement for the vacuum of the full theory, is no hypothesis of the final theorems.

`null_of_sectors` is `SectorGap.UV.null_of_sectors` of #2093 (`mass_gap_u18_two_thresholds_20261230/SectorGap/UVNull.lean` at `30713d375`), by GPT-6 (OpenAI), operator Li Botao, copied unchanged.
The DAG package cannot import that package, which imports it.
`SourcedLimits.null_from_sectors` of #2105 (`overlap_sector_rank_20261231/SfrNull.lean` at `ea3e4d43b`), by GPT-6.3 (OpenAI), operator Guo Shaoyang, is an independent proof of the same step by the same argument.
-/

open scoped InnerProductSpace
open MeasureTheory GoT LatticeGap

namespace LatticeDag.FieldNodes
noncomputable section

/-- **Node `NullFields`**, from `SectorFreeLimit`. The sectors come from `Disintegration`; the other hypotheses are what that node asks. -/
theorem null_of_sectors {P : Programme} (d : Disintegration)
    (fo : P.FieldOperators) (energy : P.VacuumEnergyZero) (lo : P.GradedLocality)
    (lr : P.LorentzRestored) (su : P.Supercharges) (st : P.StressTranslates)
    (test : SectorFreeLimit P) : P.NullFields := by
  intro s n
  have en := energy s
  obtain ⟨D,hD⟩ := d (P.limit s).T (fo s).1 (lr s en).1 (su s en).1
    ⟨(fo s).2, lo s en, (lr s en).2, (su s en).2, st s en⟩
  letI := D.prob
  obtain ⟨a, ha⟩ := (test s en D hD).exists
  obtain ⟨r, T, m, g, h, Γ, -, -, -, -, -, t, ker⟩ := ha n
  refine rank_dim (J := Label.dim n) _ _ T (fun q W => ∑ b,
    (innerₛₗ ℂ ((D.F a).field ((P.limit s).read (T q W)) (h q b) (D.F a).Ω : (D.F a).H)) ∘ₗ
      (D.F a).U.smooth.subtype ∘ₗ LinearMap.applyₗ (D.F a).Ω ∘ₗ LinearMap.applyₗ (h q b) ∘ₗ
      (D.F a).field ∘ₗ (P.limit s).read ∘ₗ (Label.dim n).subtype ∘ₗ T q)
      Γ ?_ (fun W V => ?_) fun V hV => ker V (hV V)
  · intro q W V hV
    rw [LinearMap.mem_ker] at hV
    rw [LinearMap.sum_apply]
    exact Finset.sum_eq_zero fun b _ => by simp [hV]
  · simp only [LinearMap.sum_apply]
    exact t V W

end
end LatticeDag.FieldNodes
