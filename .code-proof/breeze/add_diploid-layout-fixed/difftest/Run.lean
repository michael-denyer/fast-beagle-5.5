/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one diploid
sample printed by `add_diploid` line up with the record's FORMAT column,
for every marker (n ≥ 1), after the ALT `.` fix (`put_missing_allele_fields`)?
-/
import LHL.Notation
import LHL.Interp.Program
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


/-! ## Native-run check (not the checked file): `#eval` over cases.txt -/

instance (σ : State) (e : Exit) : Decidable (spec.post σ e) := by
  unfold spec; exact inferInstance

def runCase (n ap gp cert : Int) : String :=
  let gvals : List (GVar × Int) := [("n", n), ("ap", ap), ("gp", gp), ("cert", cert)]
  let σ := (entryState prog gvals []).toState
  let key := s!"[{n} {ap} {gp} {cert}] => "
  match prog.exec 100000 gvals [] with
  | .done (.ok e, _) =>
      let e := e.toExit
      let g := e.state.gv
      let ok := if decide (spec.post σ e) then 1 else 0
      key ++ s!"col={g "col"} vals={g "cGT" + g "cDS" + g "cAP1" + g "cAP2" + g "cGP"} ok={ok}"
  | .done (.error _, _) => key ++ "FAULT"
  | _ => key ++ "NOFUEL"

def runAll : IO Unit := do
  let path ← IO.getEnv "DIFFTEST_CASES"
  let s ← IO.FS.readFile (path.getD "cases.txt")
  for l in (s.splitOn "\n") do
    unless l.startsWith "#" || l.isEmpty do
      match (l.splitOn " ").filterMap String.toInt? with
      | [n, ap, gp, cert] => IO.println (runCase n ap gp cert)
      | _ => IO.println s!"bad case line: {l}"

#eval runAll

end Breeze.FastBeagle.AddDiploidLayoutFixed
