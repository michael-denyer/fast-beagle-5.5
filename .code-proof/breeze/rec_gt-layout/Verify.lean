/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one phased
record, built by `phased_build` through `window_writer_rec_gt`, print each
sample's GT with exactly its ploidy, and pass `encode`'s consistency check?
-/
import LHL.Notation
import LHL.WfCheck
import LHL.WP.WPHelpers
import LHL.WP.WPSoundAndComplete
import LHL.Interp.Entry

namespace Breeze.FastBeagle.RecGtLayout

open LHL LHL.Interp LHL.WP

/-! ## Encoding

Inputs are the global scalar `ns` (`samples->n`) and the global array
`dip` of length `ns` (`samples->is_diploid`, a C `bool` per sample).

`main` runs, in order: the `n_haps` loop of `window_writer_open`
(`window_writer.c:260-261`), into local `nh`; the `OUT_PHASED` branch of
`window_writer_rec_begin` (`n_samples = hap_cnt = 0`, FORMAT `GT`), as
locals `nSamp` and `hc`; `phased_build`'s sample loop for one marker
(`window_writer.c:487-492`), whose call `window_writer_rec_gt` is inlined
as `recGt`; and the check at the top of `encode` (`window_writer.c:379-380`),
whose `util_exit` is `FAIL`.

The sample text is observed through ghost locals: `nTab` counts the
tabs `rec_gt` prints (one per sample field); `real2` records whether the
caller passed a real second allele (`a2 = phased_allele(..., h1 | 1)`
only when `is_diploid[s]`, else the placeholder 0); `used2` records whether
`rec_gt` printed `|` and `a2`; `bad` is set when the two differ.  `main`
copies the results to globals for the specification. -/

/-- `window_writer_rec_gt(r, a1, a2)`: `\t<a1>`, `hap_cnt += 2 or 1` by
`is_diploid[n_samples]`, `|<a2>` when diploid, `++n_samples`. -/
def recGt : Cmd :=
  "nTab" ::= V "nTab" + 1 ;;
  "used2" ::= 0 ;;
  IF (A "dip" (V "nSamp") !=? 0) ("hc" ::= V "hc" + 2) ("hc" ::= V "hc" + 1) ;;
  WHEN (A "dip" (V "nSamp") !=? 0) ("used2" ::= 1) ;;
  "nSamp" ::= V "nSamp" + 1

def main : Proc where
  params := []
  locals := ["nh", "j", "hc", "nSamp", "nTab", "s", "real2", "used2", "bad"]
  body :=
    "nh" ::= 0 ;;
    "j" ::= 0 ;;
    WHILE (V "j" <? G "ns") (
      IF (A "dip" (V "j") !=? 0) ("nh" ::= V "nh" + 2) ("nh" ::= V "nh" + 1) ;;
      "j" ::= V "j" + 1) ;;
    "nSamp" ::= 0 ;;
    "hc" ::= 0 ;;
    "s" ::= 0 ;;
    WHILE (V "s" <? G "ns") (
      "real2" ::= 0 ;;
      WHEN (A "dip" (V "s") !=? 0) ("real2" ::= 1) ;;
      recGt ;;
      WHEN (V "used2" !=? V "real2") ("bad" ::= 1) ;;
      "s" ::= V "s" + 1) ;;
    WHEN (V "nSamp" !=? G "ns" ||? V "hc" !=? V "nh") FAIL ;;
    G "bad" ::= V "bad" ;;
    G "nTab" ::= V "nTab" ;;
    G "nSamp" ::= V "nSamp" ;;
    G "hc" ::= V "hc" ;;
    G "nh" ::= V "nh"

def prog : Program where
  ints := ["ns", "bad", "nTab", "nSamp", "hc", "nh"]
  arrays := [("dip", G "ns")]
  procs := [("main", main)]
  main := "main"

example : checkProgram prog = true := by decide

/-! ## Specification

The record completes without `encode`'s "inconsistent data" exit (no
fault), with `hap_cnt = n_haps` and `n_samples = samples->n`; it has one
sample field per sample (`nTab = ns`); and every sample prints `|<a2>`
exactly when the caller passed it a real second allele, i.e. when the
sample is diploid (`bad = 0`), so diploid samples print a phased
`a1|a2` and haploid samples a bare `a1`.  `ns ≥ 0`; `dip` holds C
`bool`s. -/

def spec : Spec where
  pre := fun σ => 0 ≤ σ.gv "ns" ∧ ∀ x ∈ σ.arr "dip", x = 0 ∨ x = 1
  post := fun σ e =>
    e.state.gv "bad" = 0 ∧ e.state.gv "nTab" = σ.gv "ns" ∧
    e.state.gv "nSamp" = σ.gv "ns" ∧ e.state.gv "hc" = e.state.gv "nh"

def input (ns : Int) (dip : List Int) : State :=
  mkEntry prog (vals [("ns", ns)]) (arrs [("dip", dip)])

example : runMain prog 1000 (input 3 [1, 0, 1]) [] matches .done (.ok _, _) := by decide

/-! ## Proof -/

/-- `hp l k`: the haplotypes of samples `0..k-1`, 2 per diploid sample and
1 per haploid one, read as the encoding reads `dip`. -/
def hp (l : List Int) : Nat → Int
  | 0 => 0
  | k + 1 => hp l k + if l[k]?.getD 0 = 0 then 1 else 2

theorem hp_step (l : List Int) (j : Int) (hj : 0 ≤ j) :
    hp l (j + 1).toNat = hp l j.toNat + if l[j.toNat]?.getD 0 = 0 then 1 else 2 := by
  have h : (j + 1).toNat = j.toNat + 1 := by omega
  rw [h]; rfl

theorem rec_gt_ok : Holds spec prog := by
  refine (programProvable_iff_holds _ _).mp
    (programProvable_of_noSpecs ⟨_, rfl, fun σ₀ hentry hpre => ?_⟩)
  obtain ⟨gv, contents, rfl, hlen⟩ := hentry
  have hxs := hlen "dip"
  simp [prog, findSize, evalExpr] at hxs
  clear hlen
  obtain ⟨hns, -⟩ := hpre
  wp_eval at hns
  have hL : ((contents "dip").length : Int) = gv "ns" := by
    rw [hxs]; exact Int.toNat_of_nonneg hns
  simp only [main]
  wp_steps
  wp_while (fun τ : State => τ.glob = { vars := gv, arrs := contents } ∧
      0 ≤ τ.lv "j" ∧ τ.lv "j" ≤ gv "ns" ∧
      τ.lv "nh" = hp (contents "dip") (τ.lv "j").toNat ∧ τ.lv "nTab" = 0 ∧ τ.lv "bad" = 0)
  case init => refine ⟨rfl, ?_⟩; wp_eval; simp [hp]; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = { vars := gv, arrs := contents } := hgl
    wp_eval at hinv hg
    have hs := hp_step (contents "dip") (l "j") (by omega)
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = { vars := gv, arrs := contents } := hgl
    wp_eval at hinv hg
    have hj : l "j" = gv "ns" := by omega
    rw [hj] at hinv
    wp_steps
    wp_while (fun τ : State => τ.glob = { vars := gv, arrs := contents } ∧
        0 ≤ τ.lv "s" ∧ τ.lv "s" ≤ gv "ns" ∧ τ.lv "nSamp" = τ.lv "s" ∧
        τ.lv "nTab" = τ.lv "s" ∧ τ.lv "hc" = hp (contents "dip") (τ.lv "s").toNat ∧
        τ.lv "bad" = 0 ∧ τ.lv "nh" = hp (contents "dip") (gv "ns").toNat)
    case init => refine ⟨rfl, ?_⟩; wp_eval; simp [hp]; omega
    case guard => intro τ _; wp_eval
    case body =>
      rintro ⟨γ, l2⟩ ⟨hgl, hinv2⟩ hg
      obtain rfl : γ = { vars := gv, arrs := contents } := hgl
      wp_eval at hinv2 hg
      have hs := hp_step (contents "dip") (l2 "s") (by omega)
      have heq : l2 "nSamp" = l2 "s" := by omega
      simp only [recGt]
      wp_vc
      grind
    case exit =>
      rintro ⟨γ, l2⟩ ⟨hgl, hinv2⟩ hg
      obtain rfl : γ = { vars := gv, arrs := contents } := hgl
      wp_eval at hinv2 hg
      have hs : l2 "s" = gv "ns" := by omega
      rw [hs] at hinv2
      wp_vc
      simp only [spec]
      wp_eval at *
      grind

end Breeze.FastBeagle.RecGtLayout
