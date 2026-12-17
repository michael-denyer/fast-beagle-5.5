/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one haploid
sample printed by `add_haploid` line up with the record's FORMAT column,
for every marker (n ≥ 1)?
-/
import LHL.Notation
import LHL.Interp.Program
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


/-! ## Native-run check (not the checked file): `#eval` over cases.txt -/

instance (σ : State) (e : Exit) : Decidable (spec.post σ e) := by
  unfold spec; exact inferInstance

def runCase (n ap gp : Int) : String :=
  let gvals : List (GVar × Int) := [("n", n), ("ap", ap), ("gp", gp)]
  let σ := (entryState prog gvals []).toState
  let key := s!"[{n} {ap} {gp}] => "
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
      | [n, ap, gp] => IO.println (runCase n ap gp)
      | _ => IO.println s!"bad case line: {l}"

#eval runAll

end Breeze.FastBeagle.AddHaploidLayout
