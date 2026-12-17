/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one diploid
sample printed by `add_diploid` line up with the record's FORMAT column,
for every marker (n ≥ 1), after the ALT `.` fix (`put_missing_allele_fields`)?
-/
import LHL.Notation
import LHL.WfCheck
import LHL.WP.WPHelpers
import LHL.WP.WPSoundAndComplete
import LHL.Interp.Entry

namespace Breeze.FastBeagle.AddDiploidLayoutFixed

open LHL LHL.Interp LHL.WP

/-! ## Encoding

Inputs are the global scalars `n` (`rb->n_alleles`), `ap`, `gp` (the
writer's flags) and `cert`, which stands for the float test
`a1[0] == 1.0f && a2[0] == 1.0f` and may take any value (LEDGER.md).

The sample's text is observed through ghost locals: `col` counts the `:`
printed so far, so it is the index of the subfield being written; each
printed value bumps the counter of the FORMAT key it belongs to and sets
`bad` when `col` is not that key's position in the FORMAT column
`GT:DS[:AP1:AP2][:GP]`.  `,` `|` and the leading tab do not move `col`.
`main` copies the ghosts to globals for the specification. -/

/-- GP's position in `GT:DS[:AP1:AP2]:GP`. -/
def gpSlot : Expr := 2 + 2 * G "ap"

/-- `kputs` of one value of the FORMAT key at position `slot`. -/
def emitVal (slot : Expr) (cnt : String) : Cmd :=
  WHEN (V "col" !=? slot) ("bad" ::= 1) ;;
  cnt ::= V cnt + 1

/-- `put_missing_allele_fields(s, ap)`: `:.` for DS, then `:.:.` for AP1 and
AP2 when `ap`; each `.` is the one entry of its subfield. -/
def missing : Cmd :=
  "col" ::= V "col" + 1 ;; emitVal 1 "cDS" ;;
  WHEN (G "ap" !=? 0) (
    "col" ::= V "col" + 1 ;; emitVal 2 "cAP1" ;;
    "col" ::= V "col" + 1 ;; emitVal 3 "cAP2")

/-- `put_sep(s, first)`: `:` when `first`, else `,`. -/
def sep (first : BExpr) : Cmd :=
  IF first ("col" ::= V "col" + 1) SKIP

/-- `kputs(hom_ref[n].s, s)`, with `hom_ref[n]` as `hom_ref_fields`
builds it for `n < 5`: `\t0|0`, then `:0` and `,0` copies up to `n - 1`
DS values, then the AP block (`rep` 0 is AP1, `rep` 1 is AP2), then the
GP block: the missing DS/AP fields when `n = 1`, then `:1` followed by `,0`
for every other genotype. -/
def homRef : Cmd :=
  emitVal 0 "cGT" ;;
  "a" ::= 1 ;;
  WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1) ;;
  WHEN (G "ap" !=? 0) (
    "rep" ::= 0 ;;
    WHILE (V "rep" <? 2) (
      "a" ::= 1 ;;
      WHILE (V "a" <? G "n") (
        sep (V "a" ==? 1) ;;
        IF (V "rep" ==? 0) (emitVal 2 "cAP1") (emitVal 3 "cAP2") ;;
        "a" ::= V "a" + 1) ;;
      "rep" ::= V "rep" + 1)) ;;
  WHEN (G "gp" !=? 0) (
    WHEN (G "n" ==? 1) missing ;;
    "col" ::= V "col" + 1 ;;
    emitVal gpSlot "cGP" ;;
    "i2" ::= 1 ;;
    WHILE (V "i2" <? G "n") (
      "i1" ::= 0 ;;
      WHILE (V "i1" <=? V "i2") (emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
      "i2" ::= V "i2" + 1))

/-- The general path of `add_diploid` after `scale` and `max_index`:
`\t<allele1>|<allele2>`, the DS loop, the AP1 and AP2 loops when `ap`,
the missing DS/AP fields when `gp` and `n = 1`, the GP double loop when
`gp`. -/
def general : Cmd :=
  emitVal 0 "cGT" ;;
  "a" ::= 1 ;;
  WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1) ;;
  WHEN (G "ap" !=? 0) (
    "a" ::= 1 ;;
    WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1) ;;
    "a" ::= 1 ;;
    WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 3 "cAP2" ;; "a" ::= V "a" + 1)) ;;
  WHEN (G "gp" !=? 0 &&? G "n" ==? 1) missing ;;
  WHEN (G "gp" !=? 0) (
    "i2" ::= 0 ;;
    WHILE (V "i2" <? G "n") (
      "i1" ::= 0 ;;
      WHILE (V "i1" <=? V "i2") (
        sep (V "i2" ==? 0) ;; emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
      "i2" ::= V "i2" + 1))

def main : Proc where
  params := []
  locals := ["col", "bad", "cGT", "cDS", "cAP1", "cAP2", "cGP", "a", "rep", "i1", "i2"]
  body :=
    IF (G "cert" !=? 0 &&? G "n" <? 5) homRef general ;;
    G "col" ::= V "col" ;;
    G "bad" ::= V "bad" ;;
    G "cGT" ::= V "cGT" ;;
    G "cDS" ::= V "cDS" ;;
    G "cAP1" ::= V "cAP1" ;;
    G "cAP2" ::= V "cAP2" ;;
    G "cGP" ::= V "cGP"

def prog : Program where
  ints := ["n", "ap", "gp", "cert", "col", "bad", "cGT", "cDS", "cAP1", "cAP2", "cGP"]
  arrays := []
  procs := [("main", main)]
  main := "main"

example : checkProgram prog = true := by decide

/-! ## Specification

Each printed entry sits in its FORMAT key's subfield (`bad = 0`), and the
keys get their `Number=` counts: GT 1, DS `n - 1` (`Number=A`), AP1 and
AP2 `n - 1` each when `ap`, GP `n(n + 1)/2` when `gp` (`Number=G`,
diploid), written `2 * cGP = gp * n * (n + 1)` to stay in `Int`.  A key
with no values (DS, AP1, AP2 when n = 1) is either dropped, when nothing
follows it, or holds the one entry `.`, when GP follows (VCF 4.2 §1.4.2:
only trailing subfields may be dropped, a missing one is `.`): `miss` is
that one entry, counted in `cDS`, `cAP1`, `cAP2`.  The domain is every
marker (n ≥ 1).  `ap` and `gp` are C `bool`s. -/

/-- 1 when a key with no values must print `.` (n = 1 and GP follows). -/
def miss (σ : State) : Int := if σ.gv "n" = 1 then σ.gv "gp" else 0

def spec : Spec where
  pre := fun σ => 1 ≤ σ.gv "n" ∧ (σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) ∧
    (σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
  post := fun σ e =>
    e.state.gv "bad" = 0 ∧ e.state.gv "cGT" = 1 ∧
    e.state.gv "cDS" = σ.gv "n" - 1 + miss σ ∧
    e.state.gv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧
    e.state.gv "cAP2" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧
    2 * e.state.gv "cGP" = σ.gv "gp" * (σ.gv "n" * (σ.gv "n" + 1))

def input (n ap gp cert : Int) : State :=
  mkEntry prog (vals [("n", n), ("ap", ap), ("gp", gp), ("cert", cert)]) (arrs [])

/-- `post` on concrete ghost values. -/
def postOk (n ap gp : Int) (g : List Int) : Prop :=
  spec.post (input n ap gp 0)
    (.ok ((((((input n ap gp 0).updGVar "bad" (g.getD 0 0)).updGVar "cGT" (g.getD 1 0)).updGVar
      "cDS" (g.getD 2 0)).updGVar "cAP1" (g.getD 3 0)).updGVar "cAP2" (g.getD 4 0) |>.updGVar
      "cGP" (g.getD 5 0)))

example : postOk 2 1 1 [0, 1, 1, 1, 1, 3] := by simp only [postOk, spec]; decide
example : ¬ postOk 2 1 1 [1, 1, 1, 1, 1, 3] := by simp only [postOk, spec]; decide
example : ¬ postOk 2 1 1 [0, 1, 1, 1, 1, 2] := by simp only [postOk, spec]; decide
example : ¬ postOk 3 0 0 [0, 1, 1, 0, 0, 0] := by simp only [postOk, spec]; decide


example : postOk 1 1 1 [0, 1, 1, 1, 1, 1] := by simp only [postOk, spec, miss]; decide
example : postOk 1 1 0 [0, 1, 0, 0, 0, 0] := by simp only [postOk, spec, miss]; decide
example : ¬ postOk 1 0 1 [0, 1, 0, 0, 0, 1] := by simp only [postOk, spec, miss]; decide

/-! ## Proof -/

def Gh (τ : State) (col bad gt ds ap1 ap2 gp : Int) : Prop :=
  τ.lv "col" = col ∧ τ.lv "bad" = bad ∧ τ.lv "cGT" = gt ∧ τ.lv "cDS" = ds ∧
    τ.lv "cAP1" = ap1 ∧ τ.lv "cAP2" = ap2 ∧ τ.lv "cGP" = gp

theorem emitGT_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hG : Gh σ 0 0 0 0 0 0 0) :
    WpD F Γ (emitVal 0 "cGT") (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0) σ := by
  simp only [Gh] at hG ⊢
  simp only [emitVal]
  wp_vc
  grind

theorem dsLoop_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (ha : σ.lv "a" = 1) (hG : Gh σ 0 0 1 0 0 0 0) :
    WpD F Γ (WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ 1 0 1 (σ.gv "n" - 1) 0 0 0) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 1 ≤ τ.lv "a" ∧ τ.lv "a" ≤ σ.gv "n" ∧
      ((τ.lv "a" = 1 ∧ τ.lv "col" = 0) ∨ (2 ≤ τ.lv "a" ∧ τ.lv "col" = 1)) ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = τ.lv "a" - 1 ∧ τ.lv "cAP1" = 0 ∧
      τ.lv "cAP2" = 0 ∧ τ.lv "cGP" = 0)
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [sep, emitVal]
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    simp only [Gh]
    wp_eval at *
    omega

theorem ap1Loop_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (ha : σ.lv "a" = 1) (hG : Gh σ 1 0 1 (σ.gv "n" - 1) 0 0 0) :
    WpD F Γ (WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧
        Gh τ 2 0 1 (σ.gv "n" - 1) (σ.gv "n" - 1) 0 0) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 1 ≤ τ.lv "a" ∧ τ.lv "a" ≤ σ.gv "n" ∧
      ((τ.lv "a" = 1 ∧ τ.lv "col" = 1) ∨ (2 ≤ τ.lv "a" ∧ τ.lv "col" = 2)) ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 ∧
      τ.lv "cAP1" = τ.lv "a" - 1 ∧ τ.lv "cAP2" = 0 ∧ τ.lv "cGP" = 0)
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [sep, emitVal]
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    simp only [Gh]
    wp_eval at *
    omega

theorem ap2Loop_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (ha : σ.lv "a" = 1) (hG : Gh σ 2 0 1 (σ.gv "n" - 1) (σ.gv "n" - 1) 0 0) :
    WpD F Γ (WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 3 "cAP2" ;; "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧
        Gh τ 3 0 1 (σ.gv "n" - 1) (σ.gv "n" - 1) (σ.gv "n" - 1) 0) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 1 ≤ τ.lv "a" ∧ τ.lv "a" ≤ σ.gv "n" ∧
      ((τ.lv "a" = 1 ∧ τ.lv "col" = 2) ∨ (2 ≤ τ.lv "a" ∧ τ.lv "col" = 3)) ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 ∧
      τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = τ.lv "a" - 1 ∧ τ.lv "cGP" = 0)
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [sep, emitVal]
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    simp only [Gh]
    wp_eval at *
    omega

/-- The AP block of the general path. -/
theorem apWhen_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hG : Gh σ 1 0 1 (σ.gv "n" - 1) 0 0 0) :
    WpD F Γ (WHEN (G "ap" !=? 0) (
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1) ;;
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 3 "cAP2" ;; "a" ::= V "a" + 1)))
      (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ (1 + 2 * σ.gv "ap") 0 1 (σ.gv "n" - 1)
        (σ.gv "ap" * (σ.gv "n" - 1)) (σ.gv "ap" * (σ.gv "n" - 1)) 0) σ := by
  wp_if h
  · wp_steps
    refine WpD.seq_ok (ap1Loop_wp _ (by wp_eval at *; omega) (by wp_eval)
      (by simp only [Gh] at hG ⊢; wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_steps
    refine WpD.ok_conseq (ap2Loop_wp _ (by wp_eval at *; omega) (by wp_eval)
      (by simp only [Gh] at h1 ⊢; wp_eval at *; omega)) fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
    wp_eval at hg2
    obtain rfl : γ2 = σ.glob := hg2
    simp only [Gh] at h2 ⊢
    wp_eval at *
    grind
  · wp_vc
    simp only [Gh] at hG ⊢
    wp_eval at *
    grind

theorem gpInner_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hi2 : 0 ≤ σ.lv "i2")
    (hi1 : σ.lv "i1" = 0)
    (hcol : (σ.lv "i2" = 0 ∧ σ.lv "col" = 1 + 2 * σ.gv "ap") ∨
      (1 ≤ σ.lv "i2" ∧ σ.lv "col" = 2 + 2 * σ.gv "ap"))
    (hbad : σ.lv "bad" = 0) :
    WpD F Γ (WHILE (V "i1" <=? V "i2")
        (sep (V "i2" ==? 0) ;; emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "i2" = σ.lv "i2" ∧
        τ.lv "col" = 2 + 2 * σ.gv "ap" ∧ τ.lv "bad" = 0 ∧
        τ.lv "cGP" = σ.lv "cGP" + σ.lv "i2" + 1 ∧ τ.lv "cGT" = σ.lv "cGT" ∧
        τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cAP1" = σ.lv "cAP1" ∧ τ.lv "cAP2" = σ.lv "cAP2") σ := by
  wp_while (fun τ : State => τ.glob = σ.glob ∧ τ.lv "i2" = σ.lv "i2" ∧ 0 ≤ τ.lv "i1" ∧
      τ.lv "i1" ≤ σ.lv "i2" + 1 ∧
      ((σ.lv "i2" = 0 ∧ τ.lv "i1" = 0 ∧ τ.lv "col" = 1 + 2 * σ.gv "ap") ∨
        ((1 ≤ σ.lv "i2" ∨ 1 ≤ τ.lv "i1") ∧ τ.lv "col" = 2 + 2 * σ.gv "ap")) ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGP" = σ.lv "cGP" + τ.lv "i1" ∧ τ.lv "cGT" = σ.lv "cGT" ∧
      τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cAP1" = σ.lv "cAP1" ∧ τ.lv "cAP2" = σ.lv "cAP2")
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [sep, emitVal, gpSlot]
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at *
    omega

/-- `hom_ref`'s AP block, inner loop: one `rep` (0 for AP1, 1 for AP2). -/
theorem homApInner_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (ha : σ.lv "a" = 1) (hcol : σ.lv "col" = 1 + σ.lv "rep") (hbad : σ.lv "bad" = 0)
    (hc : (σ.lv "rep" = 0 ∧ σ.lv "cAP1" = 0 ∧ σ.lv "cAP2" = 0) ∨
      (σ.lv "rep" = 1 ∧ σ.lv "cAP1" = σ.gv "n" - 1 ∧ σ.lv "cAP2" = 0)) :
    WpD F Γ (WHILE (V "a" <? G "n") (
        sep (V "a" ==? 1) ;;
        IF (V "rep" ==? 0) (emitVal 2 "cAP1") (emitVal 3 "cAP2") ;;
        "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "rep" = σ.lv "rep" ∧
        τ.lv "col" = 2 + σ.lv "rep" ∧ τ.lv "bad" = 0 ∧
        ((σ.lv "rep" = 0 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = 0) ∨
          (σ.lv "rep" = 1 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = σ.gv "n" - 1)) ∧
        τ.lv "cGT" = σ.lv "cGT" ∧ τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cGP" = σ.lv "cGP") σ := by
  wp_while (fun τ : State => τ.glob = σ.glob ∧ τ.lv "rep" = σ.lv "rep" ∧ 1 ≤ τ.lv "a" ∧
      τ.lv "a" ≤ σ.gv "n" ∧
      ((τ.lv "a" = 1 ∧ τ.lv "col" = 1 + σ.lv "rep") ∨
        (2 ≤ τ.lv "a" ∧ τ.lv "col" = 2 + σ.lv "rep")) ∧
      τ.lv "bad" = 0 ∧
      ((σ.lv "rep" = 0 ∧ τ.lv "cAP1" = τ.lv "a" - 1 ∧ τ.lv "cAP2" = 0) ∨
        (σ.lv "rep" = 1 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = τ.lv "a" - 1)) ∧
      τ.lv "cGT" = σ.lv "cGT" ∧ τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cGP" = σ.lv "cGP")
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [sep, emitVal]
    wp_vc
    grind (splits := 40)
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at *
    omega

/-- `hom_ref`'s AP block, the `rep` loop. -/
theorem homApOuter_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (hrep : σ.lv "rep" = 0) (hG : Gh σ 1 0 1 (σ.gv "n" - 1) 0 0 0) :
    WpD F Γ (WHILE (V "rep" <? 2) (
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (
          sep (V "a" ==? 1) ;;
          IF (V "rep" ==? 0) (emitVal 2 "cAP1") (emitVal 3 "cAP2") ;;
          "a" ::= V "a" + 1) ;;
        "rep" ::= V "rep" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧
        Gh τ 3 0 1 (σ.gv "n" - 1) (σ.gv "n" - 1) (σ.gv "n" - 1) 0) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 0 ≤ τ.lv "rep" ∧ τ.lv "rep" ≤ 2 ∧
      τ.lv "col" = 1 + τ.lv "rep" ∧ τ.lv "bad" = 0 ∧
      ((τ.lv "rep" = 0 ∧ τ.lv "cAP1" = 0 ∧ τ.lv "cAP2" = 0) ∨
        (τ.lv "rep" = 1 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = 0) ∨
        (τ.lv "rep" = 2 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = σ.gv "n" - 1)) ∧
      τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 ∧ τ.lv "cGP" = 0)
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    wp_steps
    refine WpD.seq_ok (homApInner_wp _ (by wp_eval at *; omega) (by wp_eval)
      (by wp_eval; omega) (by wp_eval; omega) (by wp_eval; omega))
      fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_eval at h1
    wp_vc
    omega
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    simp only [Gh]
    wp_eval at *
    omega

theorem homApWhen_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hG : Gh σ 1 0 1 (σ.gv "n" - 1) 0 0 0) :
    WpD F Γ (WHEN (G "ap" !=? 0) (
        "rep" ::= 0 ;;
        WHILE (V "rep" <? 2) (
          "a" ::= 1 ;;
          WHILE (V "a" <? G "n") (
            sep (V "a" ==? 1) ;;
            IF (V "rep" ==? 0) (emitVal 2 "cAP1") (emitVal 3 "cAP2") ;;
            "a" ::= V "a" + 1) ;;
          "rep" ::= V "rep" + 1)))
      (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ (1 + 2 * σ.gv "ap") 0 1 (σ.gv "n" - 1)
        (σ.gv "ap" * (σ.gv "n" - 1)) (σ.gv "ap" * (σ.gv "n" - 1)) 0) σ := by
  wp_if h
  · wp_steps
    refine WpD.ok_conseq (homApOuter_wp _ (by wp_eval at *; omega) (by wp_eval)
      (by simp only [Gh] at hG ⊢; wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    simp only [Gh] at h1 ⊢
    wp_eval at *
    grind
  · wp_vc
    simp only [Gh] at hG ⊢
    wp_eval at *
    grind

theorem homGpInner_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hi2 : 1 ≤ σ.lv "i2")
    (hi1 : σ.lv "i1" = 0) (hcol : σ.lv "col" = 2 + 2 * σ.gv "ap") (hbad : σ.lv "bad" = 0) :
    WpD F Γ (WHILE (V "i1" <=? V "i2") (emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "i2" = σ.lv "i2" ∧
        τ.lv "col" = 2 + 2 * σ.gv "ap" ∧ τ.lv "bad" = 0 ∧
        τ.lv "cGP" = σ.lv "cGP" + σ.lv "i2" + 1 ∧ τ.lv "cGT" = σ.lv "cGT" ∧
        τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cAP1" = σ.lv "cAP1" ∧ τ.lv "cAP2" = σ.lv "cAP2") σ := by
  wp_while (fun τ : State => τ.glob = σ.glob ∧ τ.lv "i2" = σ.lv "i2" ∧ 0 ≤ τ.lv "i1" ∧
      τ.lv "i1" ≤ σ.lv "i2" + 1 ∧ τ.lv "col" = 2 + 2 * σ.gv "ap" ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGP" = σ.lv "cGP" + τ.lv "i1" ∧ τ.lv "cGT" = σ.lv "cGT" ∧
      τ.lv "cDS" = σ.lv "cDS" ∧ τ.lv "cAP1" = σ.lv "cAP1" ∧ τ.lv "cAP2" = σ.lv "cAP2")
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; omega
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    simp only [emitVal, gpSlot]
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at *
    omega

/-- The state both paths reach before GP: after the DS and AP blocks, for
the entry state `σ`.  With n = 1 nothing was printed after GT. -/
def Pre (σ τ : State) : Prop :=
  τ.glob = σ.glob ∧
    ((σ.gv "n" = 1 ∧ τ.lv "col" = 0) ∨ (2 ≤ σ.gv "n" ∧ τ.lv "col" = 1 + 2 * σ.gv "ap")) ∧
    τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 ∧
    τ.lv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1) ∧ τ.lv "cAP2" = σ.gv "ap" * (σ.gv "n" - 1) ∧
    τ.lv "cGP" = 0

/-- After the general path's missing-field block. -/
def Mid (σ τ : State) : Prop :=
  τ.glob = σ.glob ∧ (σ.gv "gp" = 0 ∨ τ.lv "col" = 1 + 2 * σ.gv "ap") ∧
    τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 + miss σ ∧
    τ.lv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧
    τ.lv "cAP2" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧ τ.lv "cGP" = 0

/-- `post` on locals, for the entry state `σ`. -/
def DoneF (σ τ : State) : Prop :=
  τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧
    τ.lv "cDS" = σ.gv "n" - 1 + miss σ ∧
    τ.lv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧
    τ.lv "cAP2" = σ.gv "ap" * (σ.gv "n" - 1 + miss σ) ∧
    2 * τ.lv "cGP" = σ.gv "gp" * (σ.gv "n" * (σ.gv "n" + 1))

/-- A `WHILE (V "a" <? G "n")` loop whose guard is false on entry. -/
theorem skipA_wp {F : ProcTable} {Γ : Contracts} (σ : State) (c : Cmd) (P : State → Prop)
    (h : σ.gv "n" ≤ σ.lv "a") (hP : P σ) :
    WpD F Γ (WHILE (V "a" <? G "n") c) (okOnly P) σ := by
  wp_while (fun τ : State => τ = σ)
  case init => rfl
  case guard => intro τ hτ; subst hτ; wp_eval
  case body => intro τ hτ hg; subst hτ; wp_eval at *; omega
  case exit => intro τ hτ _; subst hτ; wp_eval; exact hP

theorem missing_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hcol : σ.lv "col" = 0)
    (hbad : σ.lv "bad" = 0) (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) :
    WpD F Γ missing
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "col" = 1 + 2 * σ.gv "ap" ∧ τ.lv "bad" = 0 ∧
        τ.lv "cGT" = σ.lv "cGT" ∧ τ.lv "cDS" = σ.lv "cDS" + 1 ∧
        τ.lv "cAP1" = σ.lv "cAP1" + σ.gv "ap" ∧ τ.lv "cAP2" = σ.lv "cAP2" + σ.gv "ap" ∧
        τ.lv "cGP" = σ.lv "cGP") σ := by
  simp only [missing, emitVal]
  wp_vc
  grind

theorem gpOuterG_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 1 ≤ σ.gv "n")
    (d a1 a2 : Int) (hi2 : σ.lv "i2" = 0)
    (hG : Gh σ (1 + 2 * σ.gv "ap") 0 1 d a1 a2 0) :
    WpD F Γ (WHILE (V "i2" <? G "n") (
        "i1" ::= 0 ;;
        WHILE (V "i1" <=? V "i2")
          (sep (V "i2" ==? 0) ;; emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
        "i2" ::= V "i2" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧
        τ.lv "cDS" = d ∧ τ.lv "cAP1" = a1 ∧ τ.lv "cAP2" = a2 ∧
        2 * τ.lv "cGP" = σ.gv "n" * (σ.gv "n" + 1)) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 0 ≤ τ.lv "i2" ∧ τ.lv "i2" ≤ σ.gv "n" ∧
      ((τ.lv "i2" = 0 ∧ τ.lv "col" = 1 + 2 * σ.gv "ap") ∨
        (1 ≤ τ.lv "i2" ∧ τ.lv "col" = 2 + 2 * σ.gv "ap")) ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = d ∧
      τ.lv "cAP1" = a1 ∧ τ.lv "cAP2" = a2 ∧
      2 * τ.lv "cGP" = τ.lv "i2" * (τ.lv "i2" + 1))
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; grind
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    wp_steps
    refine WpD.seq_ok (gpInner_wp _ (by wp_eval; omega) (by wp_eval) (by wp_eval; omega)
      (by wp_eval; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_eval at h1
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at *
    grind

theorem gpWhenG_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 1 ≤ σ.gv "n")
    (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1) (d a1 a2 : Int)
    (hc : σ.gv "gp" = 0 ∨ σ.lv "col" = 1 + 2 * σ.gv "ap")
    (hG : σ.lv "bad" = 0 ∧ σ.lv "cGT" = 1 ∧ σ.lv "cDS" = d ∧ σ.lv "cAP1" = a1 ∧
      σ.lv "cAP2" = a2 ∧ σ.lv "cGP" = 0) :
    WpD F Γ (WHEN (G "gp" !=? 0) (
        "i2" ::= 0 ;;
        WHILE (V "i2" <? G "n") (
          "i1" ::= 0 ;;
          WHILE (V "i1" <=? V "i2")
            (sep (V "i2" ==? 0) ;; emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
          "i2" ::= V "i2" + 1)))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧
        τ.lv "cDS" = d ∧ τ.lv "cAP1" = a1 ∧ τ.lv "cAP2" = a2 ∧
        2 * τ.lv "cGP" = σ.gv "gp" * (σ.gv "n" * (σ.gv "n" + 1))) σ := by
  wp_if h
  · wp_steps
    refine WpD.ok_conseq (gpOuterG_wp _ (by wp_eval at *; omega) d a1 a2 (by wp_eval)
      (by simp only [Gh]; wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_eval at *
    grind
  · wp_vc
    wp_eval at *
    grind

theorem homGpOuterG_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 1 ≤ σ.gv "n")
    (d a1 a2 : Int) (hi2 : σ.lv "i2" = 1)
    (hG : Gh σ (2 + 2 * σ.gv "ap") 0 1 d a1 a2 1) :
    WpD F Γ (WHILE (V "i2" <? G "n") (
        "i1" ::= 0 ;;
        WHILE (V "i1" <=? V "i2") (emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
        "i2" ::= V "i2" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧
        τ.lv "cDS" = d ∧ τ.lv "cAP1" = a1 ∧ τ.lv "cAP2" = a2 ∧
        2 * τ.lv "cGP" = σ.gv "n" * (σ.gv "n" + 1)) σ := by
  simp only [Gh] at hG
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 1 ≤ τ.lv "i2" ∧ τ.lv "i2" ≤ σ.gv "n" ∧
      τ.lv "col" = 2 + 2 * σ.gv "ap" ∧
      τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = d ∧
      τ.lv "cAP1" = a1 ∧ τ.lv "cAP2" = a2 ∧
      2 * τ.lv "cGP" = τ.lv "i2" * (τ.lv "i2" + 1))
  case init => refine ⟨rfl, ?_⟩; wp_eval at *; grind
  case guard => intro τ _; wp_eval
  case body =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at hinv hg
    wp_steps
    refine WpD.seq_ok (homGpInner_wp _ (by wp_eval; omega) (by wp_eval) (by wp_eval; omega)
      (by wp_eval; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_eval at h1
    wp_vc
    grind
  case exit =>
    rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
    obtain rfl : γ = σ.glob := hgl
    wp_eval at *
    grind

theorem missWhen_wp {F : ProcTable} {Γ : Contracts} (σ τ0 : State) (hP : Pre σ τ0)
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1) :
    WpD F Γ (WHEN (G "gp" !=? 0 &&? G "n" ==? 1) missing) (okOnly (Mid σ)) τ0 := by
  obtain ⟨γ, l⟩ := τ0
  simp only [Pre] at hP
  obtain ⟨hgl, hP⟩ := hP
  obtain rfl : γ = σ.glob := hgl
  wp_eval at hP
  wp_if h
  · refine WpD.ok_conseq (missing_wp _ (by wp_eval at *; omega) (by wp_eval at *; omega)
      (by wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    simp only [okOnly, Mid, miss]
    wp_eval at *
    grind
  · wp_vc
    simp only [Mid, miss]
    wp_eval at *
    grind

theorem genTail_wp {F : ProcTable} {Γ : Contracts} (σ τ0 : State) (hP : Pre σ τ0)
    (hn : 1 ≤ σ.gv "n") (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1)
    (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1) :
    WpD F Γ (WHEN (G "gp" !=? 0 &&? G "n" ==? 1) missing ;;
      WHEN (G "gp" !=? 0) (
        "i2" ::= 0 ;;
        WHILE (V "i2" <? G "n") (
          "i1" ::= 0 ;;
          WHILE (V "i1" <=? V "i2")
            (sep (V "i2" ==? 0) ;; emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
          "i2" ::= V "i2" + 1)))
      (okOnly (DoneF σ)) τ0 := by
  refine WpD.seq_ok (missWhen_wp σ τ0 hP hap hgp) fun ⟨γ, l⟩ hM => ?_
  simp only [Mid] at hM
  obtain ⟨hgl, hc, hb, ht, hd, ha1, ha2, hg0⟩ := hM
  obtain rfl : γ = σ.glob := hgl
  exact WpD.ok_conseq (gpWhenG_wp ⟨σ.glob, l⟩ hn hgp _ _ _ hc ⟨hb, ht, hd, ha1, ha2, hg0⟩)
    fun τ hτ => hτ

theorem homGpWhenF_wp {F : ProcTable} {Γ : Contracts} (σ τ0 : State) (hP : Pre σ τ0)
    (hn : 1 ≤ σ.gv "n") (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1)
    (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1) :
    WpD F Γ (WHEN (G "gp" !=? 0) (
        WHEN (G "n" ==? 1) missing ;;
        "col" ::= V "col" + 1 ;;
        emitVal gpSlot "cGP" ;;
        "i2" ::= 1 ;;
        WHILE (V "i2" <? G "n") (
          "i1" ::= 0 ;;
          WHILE (V "i1" <=? V "i2") (emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
          "i2" ::= V "i2" + 1)))
      (okOnly (DoneF σ)) τ0 := by
  obtain ⟨γ, l⟩ := τ0
  simp only [Pre] at hP
  obtain ⟨hgl, hP⟩ := hP
  obtain rfl : γ = σ.glob := hgl
  wp_eval at hP
  wp_if h
  · wp_if h1
    · refine WpD.seq_ok (missing_wp _ (by wp_eval at *; omega) (by wp_eval at *; omega)
        (by wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1'⟩ => ?_
      wp_eval at hg1
      obtain rfl : γ1 = σ.glob := hg1
      wp_eval at h1'
      simp only [emitVal, gpSlot]
      wp_steps
      wp_if h2
      · exfalso; omega
      · wp_steps
        refine WpD.ok_conseq (homGpOuterG_wp _ (by wp_eval; omega) (σ.gv "n" - 1 + 1)
          (σ.gv "ap" * (σ.gv "n" - 1 + 1)) (σ.gv "ap" * (σ.gv "n" - 1 + 1)) (by wp_eval)
          (by simp only [Gh]; wp_eval; grind)) fun ⟨γ2, l2⟩ ⟨hg2, h2'⟩ => ?_
        wp_eval at hg2
        obtain rfl : γ2 = σ.glob := hg2
        simp only [okOnly, DoneF, miss]
        wp_eval at *
        grind
    · simp only [emitVal, gpSlot]
      wp_steps
      wp_if h2
      · exfalso; omega
      · wp_steps
        refine WpD.ok_conseq (homGpOuterG_wp _ (by wp_eval; omega) (σ.gv "n" - 1)
          (σ.gv "ap" * (σ.gv "n" - 1)) (σ.gv "ap" * (σ.gv "n" - 1)) (by wp_eval)
          (by simp only [Gh]; wp_eval; grind)) fun ⟨γ2, l2⟩ ⟨hg2, h2'⟩ => ?_
        wp_eval at hg2
        obtain rfl : γ2 = σ.glob := hg2
        simp only [okOnly, DoneF, miss]
        wp_eval at *
        grind
  · wp_vc
    simp only [DoneF, miss]
    wp_eval at *
    grind

/-- The general path's AP block at n = 1: both loops are skipped. -/
theorem apWhen1_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : σ.gv "n" = 1)
    (hG : Gh σ 0 0 1 0 0 0 0) :
    WpD F Γ (WHEN (G "ap" !=? 0) (
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1) ;;
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 3 "cAP2" ;; "a" ::= V "a" + 1)))
      (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0) σ := by
  simp only [Gh] at hG
  wp_if h
  · wp_steps
    refine WpD.seq_ok (skipA_wp _ _ (fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0)
      (by wp_eval at *; omega) (by simp only [Gh]; wp_eval at *; grind))
      fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    simp only [Gh] at h1
    wp_steps
    exact skipA_wp _ _ _ (by wp_eval at *; omega) (by simp only [Gh]; wp_eval at *; grind)
  · wp_vc
    simp only [Gh]
    wp_eval at *
    grind

/-- `hom_ref`'s AP block at n = 1: the `rep` loop runs twice and prints nothing. -/
theorem homApWhen1_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : σ.gv "n" = 1)
    (hG : Gh σ 0 0 1 0 0 0 0) :
    WpD F Γ (WHEN (G "ap" !=? 0) (
        "rep" ::= 0 ;;
        WHILE (V "rep" <? 2) (
          "a" ::= 1 ;;
          WHILE (V "a" <? G "n") (
            sep (V "a" ==? 1) ;;
            IF (V "rep" ==? 0) (emitVal 2 "cAP1") (emitVal 3 "cAP2") ;;
            "a" ::= V "a" + 1) ;;
          "rep" ::= V "rep" + 1)))
      (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0) σ := by
  simp only [Gh] at hG
  wp_if h
  · wp_steps
    wp_while (fun τ : State => τ.glob = σ.glob ∧ 0 ≤ τ.lv "rep" ∧ τ.lv "rep" ≤ 2 ∧
        Gh τ 0 0 1 0 0 0 0)
    case init => refine ⟨rfl, ?_⟩; simp only [Gh]; wp_eval at *; omega
    case guard => intro τ _; wp_eval
    case body =>
      rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
      obtain rfl : γ = σ.glob := hgl
      simp only [Gh] at hinv
      wp_eval at hinv hg
      wp_steps
      refine WpD.seq_ok (skipA_wp _ _ (fun τ => τ.glob = σ.glob ∧ 0 ≤ τ.lv "rep" ∧
          τ.lv "rep" < 2 ∧ Gh τ 0 0 1 0 0 0 0)
        (by wp_eval at *; omega) (by simp only [Gh]; wp_eval at *; grind))
        fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
      wp_eval at hg1
      obtain rfl : γ1 = σ.glob := hg1
      simp only [Gh] at h1
      wp_vc
      simp only [Gh]
      wp_eval at *
      grind
    case exit =>
      rintro ⟨γ, l⟩ ⟨hgl, hinv⟩ hg
      obtain rfl : γ = σ.glob := hgl
      simp only [Gh] at hinv ⊢
      wp_eval at *
      grind
  · wp_vc
    simp only [Gh]
    wp_eval at *
    grind

theorem general2_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
    (h0 : ∀ x, σ.loc x = 0) :
    WpD F Γ general (okOnly (DoneF σ)) σ := by
  simp only [general]
  refine WpD.seq_ok (emitGT_wp σ (by simp only [Gh]; wp_eval; simp [h0]))
    fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
  wp_eval at hg1
  obtain rfl : γ1 = σ.glob := hg1
  wp_steps
  refine WpD.seq_ok (dsLoop_wp _ (by wp_eval at *; omega) (by wp_eval)
    (by simp only [Gh] at h1 ⊢; wp_eval at *; omega)) fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
  wp_eval at hg2
  obtain rfl : γ2 = σ.glob := hg2
  refine WpD.seq_ok (apWhen_wp _ hn hap h2) fun ⟨γ3, l3⟩ ⟨hg3, h3⟩ => ?_
  wp_eval at hg3
  obtain rfl : γ3 = σ.glob := hg3
  exact genTail_wp σ ⟨σ.glob, l3⟩
    (by simp only [Pre]; simp only [Gh] at h3; wp_eval at *; grind) (by omega) hap hgp

theorem homRef2_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 2 ≤ σ.gv "n")
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
    (h0 : ∀ x, σ.loc x = 0) :
    WpD F Γ homRef (okOnly (DoneF σ)) σ := by
  simp only [homRef]
  refine WpD.seq_ok (emitGT_wp σ (by simp only [Gh]; wp_eval; simp [h0]))
    fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
  wp_eval at hg1
  obtain rfl : γ1 = σ.glob := hg1
  wp_steps
  refine WpD.seq_ok (dsLoop_wp _ (by wp_eval at *; omega) (by wp_eval)
    (by simp only [Gh] at h1 ⊢; wp_eval at *; omega)) fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
  wp_eval at hg2
  obtain rfl : γ2 = σ.glob := hg2
  refine WpD.seq_ok (homApWhen_wp _ hn hap h2) fun ⟨γ3, l3⟩ ⟨hg3, h3⟩ => ?_
  wp_eval at hg3
  obtain rfl : γ3 = σ.glob := hg3
  exact homGpWhenF_wp σ ⟨σ.glob, l3⟩
    (by simp only [Pre]; simp only [Gh] at h3; wp_eval at *; grind) (by omega) hap hgp

theorem general1_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : σ.gv "n" = 1)
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
    (h0 : ∀ x, σ.loc x = 0) :
    WpD F Γ general (okOnly (DoneF σ)) σ := by
  simp only [general]
  refine WpD.seq_ok (emitGT_wp σ (by simp only [Gh]; wp_eval; simp [h0]))
    fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
  wp_eval at hg1
  obtain rfl : γ1 = σ.glob := hg1
  wp_steps
  refine WpD.seq_ok (skipA_wp _ _ (fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0)
    (by wp_eval at *; omega) (by simp only [Gh] at h1 ⊢; wp_eval at *; grind))
    fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
  wp_eval at hg2
  obtain rfl : γ2 = σ.glob := hg2
  refine WpD.seq_ok (apWhen1_wp _ hn h2) fun ⟨γ3, l3⟩ ⟨hg3, h3⟩ => ?_
  wp_eval at hg3
  obtain rfl : γ3 = σ.glob := hg3
  exact genTail_wp σ ⟨σ.glob, l3⟩
    (by simp only [Pre]; simp only [Gh] at h3; wp_eval at *; grind) (by omega) hap hgp

theorem homRef1_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : σ.gv "n" = 1)
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hgp : σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
    (h0 : ∀ x, σ.loc x = 0) :
    WpD F Γ homRef (okOnly (DoneF σ)) σ := by
  simp only [homRef]
  refine WpD.seq_ok (emitGT_wp σ (by simp only [Gh]; wp_eval; simp [h0]))
    fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
  wp_eval at hg1
  obtain rfl : γ1 = σ.glob := hg1
  wp_steps
  refine WpD.seq_ok (skipA_wp _ _ (fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0)
    (by wp_eval at *; omega) (by simp only [Gh] at h1 ⊢; wp_eval at *; grind))
    fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
  wp_eval at hg2
  obtain rfl : γ2 = σ.glob := hg2
  refine WpD.seq_ok (homApWhen1_wp _ hn h2) fun ⟨γ3, l3⟩ ⟨hg3, h3⟩ => ?_
  wp_eval at hg3
  obtain rfl : γ3 = σ.glob := hg3
  exact homGpWhenF_wp σ ⟨σ.glob, l3⟩
    (by simp only [Pre]; simp only [Gh] at h3; wp_eval at *; grind) (by omega) hap hgp

theorem add_diploid_ok : Holds spec prog := by
  refine (programProvable_iff_holds _ _).mp
    (programProvable_of_noSpecs ⟨_, rfl, fun σ₀ hentry hpre => ?_⟩)
  have h0 : ∀ x, σ₀.loc x = 0 := by
    obtain ⟨gv, contents, rfl, _⟩ := hentry
    intro x; rfl
  obtain ⟨hn, hap, hgp⟩ := hpre
  simp only [main]
  refine WpD.seq_ok (P := DoneF σ₀) ?_ fun ⟨γ, l⟩ hd => ?_
  · by_cases h1 : σ₀.gv "n" = 1
    · apply WpD.ite_cases
      · intro _; exact homRef1_wp σ₀ h1 hap hgp h0
      · intro _; exact general1_wp σ₀ h1 hap hgp h0
      · wp_eval
    · have h2 : 2 ≤ σ₀.gv "n" := by omega
      apply WpD.ite_cases
      · intro _; exact homRef2_wp σ₀ h2 hap hgp h0
      · intro _; exact general2_wp σ₀ h2 hap hgp h0
      · wp_eval
  · simp only [DoneF, miss] at hd
    wp_eval at hd
    obtain ⟨rfl, hd⟩ := hd
    wp_steps
    simp only [spec, miss]
    wp_eval at *
    grind

end Breeze.FastBeagle.AddDiploidLayoutFixed
