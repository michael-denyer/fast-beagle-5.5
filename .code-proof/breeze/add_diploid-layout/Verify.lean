/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one diploid
sample printed by `add_diploid` line up with the record's FORMAT column?
-/
import LHL.Notation
import LHL.WfCheck
import LHL.Interp.Sound
import LHL.Interp.Entry

namespace Breeze.FastBeagle.AddDiploidLayout

open LHL LHL.Interp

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

/-- `put_sep(s, first)`: `:` when `first`, else `,`. -/
def sep (first : BExpr) : Cmd :=
  IF first ("col" ::= V "col" + 1) SKIP

/-- `kputs(hom_ref[n].s, s)`, with `hom_ref[n]` as `hom_ref_fields`
builds it for `n < 5`: `\t0|0`, then `:0` and `,0` copies up to `n - 1`
DS values, then the AP block (`rep` 0 is AP1, `rep` 1 is AP2), then the
GP block, `:1` followed by `,0` for every other genotype. -/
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
    "col" ::= V "col" + 1 ;;
    emitVal gpSlot "cGP" ;;
    "i2" ::= 1 ;;
    WHILE (V "i2" <? G "n") (
      "i1" ::= 0 ;;
      WHILE (V "i1" <=? V "i2") (emitVal gpSlot "cGP" ;; "i1" ::= V "i1" + 1) ;;
      "i2" ::= V "i2" + 1))

/-- The general path of `add_diploid` after `scale` and `max_index`:
`\t<allele1>|<allele2>`, the DS loop, the AP1 and AP2 loops when `ap`,
the GP double loop when `gp`. -/
def general : Cmd :=
  emitVal 0 "cGT" ;;
  "a" ::= 1 ;;
  WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 1 "cDS" ;; "a" ::= V "a" + 1) ;;
  WHEN (G "ap" !=? 0) (
    "a" ::= 1 ;;
    WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 2 "cAP1" ;; "a" ::= V "a" + 1) ;;
    "a" ::= 1 ;;
    WHILE (V "a" <? G "n") (sep (V "a" ==? 1) ;; emitVal 3 "cAP2" ;; "a" ::= V "a" + 1)) ;;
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

Each printed value sits in its FORMAT key's subfield (`bad = 0`), and the
keys get their `Number=` counts: GT 1, DS `n - 1` (`Number=A`), AP1 and
AP2 `n - 1` each when `ap`, GP `n(n + 1)/2` when `gp` (`Number=G`,
diploid), written `2 * cGP = gp * n * (n + 1)` to stay in `Int`.  Every
marker has at least one allele; `ap` and `gp` are C `bool`s. -/

def spec : Spec where
  pre := fun σ => 1 ≤ σ.gv "n" ∧ (σ.gv "ap" = 0 ∨ σ.gv "ap" = 1) ∧
    (σ.gv "gp" = 0 ∨ σ.gv "gp" = 1)
  post := fun σ e =>
    e.state.gv "bad" = 0 ∧ e.state.gv "cGT" = 1 ∧ e.state.gv "cDS" = σ.gv "n" - 1 ∧
    e.state.gv "cAP1" = σ.gv "ap" * (σ.gv "n" - 1) ∧
    e.state.gv "cAP2" = σ.gv "ap" * (σ.gv "n" - 1) ∧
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

/-! ## Refutation

`check_records.py`'s `mono` record: n = 1 (ALT `.`), `gp` on.  There is no
DS value, so the general path's GP loop prints `:` then the single GP
value while `col = 1`, the DS position of `GT:DS:GP`: the sample reads
`0|0:1`, and a VCF reader takes `1` as DS.  `ap` does not matter (n − 1 =
0 AP values); with `ap` on, FORMAT is `GT:DS:AP1:AP2:GP` and `1` still
lands in DS. -/

/-- The ghosts after running `main`, or `none` on a fault or no fuel. -/
def result (n ap gp cert : Int) : Option (List Int) :=
  match runMain prog 2000 (input n ap gp cert) [] with
  | .done (.ok e, _) =>
      some (([("bad" : GVar), "cGT", "cDS", "cAP1", "cAP2", "cGP"]).map e.state.gv)
  | _ => none

-- `check_records.py`'s `imputed` record: n = 2, ap, gp; both paths.
example : result 2 1 1 0 = some [0, 1, 1, 1, 1, 3] := by decide
example : result 2 1 1 1 = some [0, 1, 1, 1, 1, 3] := by decide
-- `five`: n = 5, ap, gp; the shortcut is off at n = 5.
example : result 5 1 1 1 = some [0, 1, 4, 4, 4, 15] := by decide

example : result 1 0 1 0 = some [1, 1, 0, 0, 0, 1] := by decide
example : result 1 1 1 1 = some [1, 1, 0, 0, 0, 1] := by decide

theorem add_diploid_not_ok : ¬ Holds spec prog :=
  not_holds_of_runMain (n := 2000) (hs := [])
    (gv := vals [("n", 1), ("ap", 0), ("gp", 1), ("cert", 0)]) (contents := arrs [])
    (bad := fun e => e.state.gv "bad" != 0) rfl (by simp only [spec]; decide)
    (fun e hb hp => by simp at hb; exact hb hp.1) (by decide)

end Breeze.FastBeagle.AddDiploidLayout
