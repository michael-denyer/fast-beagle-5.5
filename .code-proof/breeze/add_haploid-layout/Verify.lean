/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one haploid
sample printed by `add_haploid` line up with the record's FORMAT column,
for every marker (n ≥ 1)?
-/
import LHL.Notation
import LHL.WfCheck
import LHL.WP.WPHelpers
import LHL.WP.WPSoundAndComplete
import LHL.Interp.Entry

namespace Breeze.FastBeagle.AddHaploidLayout

open LHL LHL.Interp LHL.WP

/-! ## Encoding

Inputs are the global scalars `n` (`rb->n_alleles`), `ap` and `gp` (the
writer's flags; `gp` only shapes the FORMAT column, `add_haploid` never
reads it).

The sample's text is observed through ghost locals: `col` counts the `:`
printed so far, so it is the index of the subfield being written; each
printed value bumps the counter of the FORMAT key it belongs to and sets
`bad` when `col` is not that key's position in the FORMAT column
`GT:DS[:AP1:AP2][:GP]`.  `,` and the leading tab do not move `col`.
`main` copies the ghosts to globals for the specification. -/

/-- `kputs` of one value of the FORMAT key at position `slot`. -/
def emitVal (slot : Expr) (cnt : String) : Cmd :=
  WHEN (V "col" !=? slot) ("bad" ::= 1) ;;
  cnt ::= V cnt + 1

/-- `put_sep(s, first)`: `:` when `first`, else `,`. -/
def sep (first : BExpr) : Cmd :=
  IF first ("col" ::= V "col" + 1) SKIP

/-- `add_haploid` after `scale` and `max_index`: `\t<allele1>`, the DS
loop, the AP loop when `ap`. -/
def haploid : Cmd :=
  emitVal 0 "cGT" ;;
  "a" ::= 1 ;;
  WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1) ;;
  WHEN (G "ap" !=? 0) (
    "a" ::= 1 ;;
    WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1))

def main : Proc where
  params := []
  locals := ["col", "bad", "cGT", "cDS", "cAP1", "cAP2", "cGP", "a"]
  body :=
    haploid ;;
    G "col" ::= V "col" ;;
    G "bad" ::= V "bad" ;;
    G "cGT" ::= V "cGT" ;;
    G "cDS" ::= V "cDS" ;;
    G "cAP1" ::= V "cAP1" ;;
    G "cAP2" ::= V "cAP2" ;;
    G "cGP" ::= V "cGP"

def prog : Program where
  ints := ["n", "ap", "gp", "col", "bad", "cGT", "cDS", "cAP1", "cAP2", "cGP"]
  arrays := []
  procs := [("main", main)]
  main := "main"

example : checkProgram prog = true := by decide

/-! ## Specification

Each printed value sits in its FORMAT key's subfield (`bad = 0`), and the
keys get their counts: GT 1, DS `n - 1` (`Number=A`), AP1 `n - 1` when
`ap`; AP2 and GP are dropped as trailing subfields (VCF 4.2: "Trailing
fields can be dropped"), 0 values each.  The domain is every marker,
ALT `.` (n = 1) included.  `ap` and `gp` are C `bool`s. -/

def spec : Spec where
  pre := fun σ => 1 ≤ σ.gv "n" ∧ (σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) ∧
    (σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
  post := fun σ e =>
    e.state.gv "bad" = 0 ∧ e.state.gv "cGT" = 1 ∧ e.state.gv "cDS" = σ.gv "n" - 1 ∧
    e.state.gv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1) ∧
    e.state.gv "cAP2" = 0 ∧ e.state.gv "cGP" = 0

def input (n ap gp : Int) : State :=
  mkEntry prog (vals [("n", n), ("ap", ap), ("gp", gp)]) (arrs [])

/-- `post` on concrete ghost values. -/
def postOk (n ap gp : Int) (g : List Int) : Prop :=
  spec.post (input n ap gp)
    (.ok ((((((input n ap gp).updGVar "bad" (g.getD 0 0)).updGVar "cGT" (g.getD 1 0)).updGVar
      "cDS" (g.getD 2 0)).updGVar "cAP1" (g.getD 3 0)).updGVar "cAP2" (g.getD 4 0) |>.updGVar
      "cGP" (g.getD 5 0)))

example : postOk 2 1 1 [0, 1, 1, 1, 0, 0] := by simp only [postOk, spec]; decide
example : postOk 1 1 1 [0, 1, 0, 0, 0, 0] := by simp only [postOk, spec]; decide
example : ¬ postOk 2 1 1 [0, 1, 1, 1, 1, 0] := by simp only [postOk, spec]; decide
example : ¬ postOk 3 0 0 [0, 1, 2, 2, 0, 0] := by simp only [postOk, spec]; decide
example : ¬ postOk 3 1 0 [1, 1, 2, 2, 0, 0] := by simp only [postOk, spec]; decide



/-! ## Proof

One lemma per loop or block, each a fall-through derivation (`okOnly`)
from the states the code before it leaves, chained with `WpD.seq_ok`.
`Gh τ col bad gt ds ap1 ap2 gp` names the ghost locals; `DS τ` is the
state the DS loop leaves, whose `col` is 0 when it printed nothing
(n = 1) and 1 otherwise; `Done σ τ` is `post` on locals, for the entry
state `σ`. -/

def Gh (τ : State) (col bad gt ds ap1 ap2 gp : Int) : Prop :=
  τ.lv "col" = col ∧ τ.lv "bad" = bad ∧ τ.lv "cGT" = gt ∧ τ.lv "cDS" = ds ∧
    τ.lv "cAP1" = ap1 ∧ τ.lv "cAP2" = ap2 ∧ τ.lv "cGP" = gp

def DS (τ : State) : Prop :=
  ((τ.gv "n" = 1 ∧ τ.lv "col" = 0) ∨ (2 ≤ τ.gv "n" ∧ τ.lv "col" = 1)) ∧
    τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = τ.gv "n" - 1 ∧ τ.lv "cAP1" = 0 ∧
    τ.lv "cAP2" = 0 ∧ τ.lv "cGP" = 0

def Done (σ τ : State) : Prop :=
  τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧ τ.lv "cDS" = σ.gv "n" - 1 ∧
    τ.lv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1) ∧ τ.lv "cAP2" = 0 ∧ τ.lv "cGP" = 0

theorem emitGT_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hG : Gh σ 0 0 0 0 0 0 0) :
    WpD F Γ (emitVal 0 "cGT") (okOnly fun τ => τ.glob = σ.glob ∧ Gh τ 0 0 1 0 0 0 0) σ := by
  simp only [Gh] at hG ⊢
  simp only [emitVal]
  wp_vc
  grind

theorem dsLoop_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 1 ≤ σ.gv "n")
    (ha : σ.lv "a" = 1) (hG : Gh σ 0 0 1 0 0 0 0) :
    WpD F Γ (WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ DS τ) σ := by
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
    simp only [DS]
    wp_eval at *
    omega

theorem ap1Loop_wp {F : ProcTable} {Γ : Contracts} (σ : State)
    (ha : σ.lv "a" = 1) (hD : DS σ) :
    WpD F Γ (WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1))
      (okOnly fun τ => τ.glob = σ.glob ∧ τ.lv "bad" = 0 ∧ τ.lv "cGT" = 1 ∧
        τ.lv "cDS" = σ.gv "n" - 1 ∧ τ.lv "cAP1" = σ.gv "n" - 1 ∧ τ.lv "cAP2" = 0 ∧
        τ.lv "cGP" = 0) σ := by
  simp only [DS] at hD
  wp_while (fun τ : State => τ.glob = σ.glob ∧ 1 ≤ τ.lv "a" ∧ τ.lv "a" ≤ σ.gv "n" ∧
      ((τ.lv "a" = 1 ∧ ((σ.gv "n" = 1 ∧ τ.lv "col" = 0) ∨ (2 ≤ σ.gv "n" ∧ τ.lv "col" = 1))) ∨
        (2 ≤ τ.lv "a" ∧ τ.lv "col" = 2)) ∧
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
    wp_eval at *
    omega

theorem apWhen_wp {F : ProcTable} {Γ : Contracts} (σ : State)
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (hD : DS σ) :
    WpD F Γ (WHEN (G "ap" !=? 0) (
        "a" ::= 1 ;;
        WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1)))
      (okOnly (Done σ)) σ := by
  wp_if h
  · wp_steps
    refine WpD.ok_conseq (ap1Loop_wp _ (by wp_eval)
      (by simp only [DS] at hD ⊢; wp_eval at *; omega)) fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
    wp_eval at hg1
    obtain rfl : γ1 = σ.glob := hg1
    wp_eval
    simp only [Done]
    wp_eval at *
    grind
  · wp_vc
    simp only [DS] at hD
    simp only [Done]
    wp_eval at *
    grind

theorem haploid_wp {F : ProcTable} {Γ : Contracts} (σ : State) (hn : 1 ≤ σ.gv "n")
    (hap : σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) (h0 : ∀ x, σ.loc x = 0) :
    WpD F Γ haploid (okOnly (Done σ)) σ := by
  simp only [haploid]
  refine WpD.seq_ok (emitGT_wp σ (by simp only [Gh]; wp_eval; simp [h0]))
    fun ⟨γ1, l1⟩ ⟨hg1, h1⟩ => ?_
  wp_eval at hg1
  obtain rfl : γ1 = σ.glob := hg1
  wp_steps
  refine WpD.seq_ok (dsLoop_wp _ (by wp_eval at *; omega) (by wp_eval)
    (by simp only [Gh] at h1 ⊢; wp_eval at *; omega)) fun ⟨γ2, l2⟩ ⟨hg2, h2⟩ => ?_
  wp_eval at hg2
  obtain rfl : γ2 = σ.glob := hg2
  exact WpD.ok_conseq (apWhen_wp ⟨σ.glob, l2⟩ hap h2) fun τ hτ => hτ

theorem add_haploid_ok : Holds spec prog := by
  refine (programProvable_iff_holds _ _).mp
    (programProvable_of_noSpecs ⟨_, rfl, fun σ₀ hentry hpre => ?_⟩)
  have h0 : ∀ x, σ₀.loc x = 0 := by
    obtain ⟨gv, contents, rfl, _⟩ := hentry
    intro x; rfl
  obtain ⟨hn, hap, _⟩ := hpre
  simp only [main]
  refine WpD.seq_ok (P := Done σ₀) (haploid_wp σ₀ hn hap h0) fun ⟨γ, l⟩ hd => ?_
  simp only [Done] at hd
  wp_eval at hd
  obtain ⟨rfl, hd⟩ := hd
  wp_steps
  simp only [spec]
  wp_eval at *
  grind

end Breeze.FastBeagle.AddHaploidLayout
