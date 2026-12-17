/-
fast-beagle 5.5, `src/main/window_writer.c` at 3b89226: does one phased
record, built by `phased_build` through `window_writer_rec_gt`, print each
sample's GT with exactly its ploidy, and pass `encode`'s consistency check?
-/
import LHL.Notation
import LHL.Interp.Program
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


/-! ## Native-run check (not the checked file): `#eval` over cases.txt -/

instance (σ : State) (e : Exit) : Decidable (spec.post σ e) := by
  unfold spec; exact inferInstance

def runCase (ns mask : Int) : String :=
  let dip : List Int := (List.range ns.toNat).map fun s => (mask / 2 ^ s) % 2
  let gvals : List (GVar × Int) := [("ns", ns)]
  let avals : List (GAVar × Array Int) := [("dip", dip.toArray)]
  let σ := (entryState prog gvals avals).toState
  let key := s!"[{ns} {mask}] => "
  match prog.exec 100000 gvals avals with
  | .done (.ok e, _) =>
      let e := e.toExit
      let g := e.state.gv
      let ok := if decide (spec.post σ e) then 1 else 0
      let hapeq := if g "hc" = g "nh" then 1 else 0
      key ++ s!"tabs={g "nTab"} nsamp={g "nSamp"} hapeq={hapeq} ok={ok}"
  | .done (.error _, _) => key ++ "FAULT"
  | _ => key ++ "NOFUEL"

def runAll : IO Unit := do
  let path ← IO.getEnv "DIFFTEST_CASES"
  let s ← IO.FS.readFile (path.getD "cases.txt")
  for l in (s.splitOn "\n") do
    unless l.startsWith "#" || l.isEmpty do
      match (l.splitOn " ").filterMap String.toInt? with
      | [ns, mask] => IO.println (runCase ns mask)
      | _ => IO.println s!"bad case line: {l}"

#eval runAll

end Breeze.FastBeagle.RecGtLayout
