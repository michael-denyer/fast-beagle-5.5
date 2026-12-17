// Drives the C comp_hap_tracker (src/beagleutil/comp_hap_queue.c) through
// observations and clears, and checks on the real code the invariants that
// tla/CompHapTracker.tla checks on its model: SizeBound, EvictsLeast and
// TrackedNoChange. The library comes from `make check-tear`.
import { dlopen, FFIType, suffix, type Pointer } from "bun:ffi";
import { fileURLToPath } from "node:url";
import { assert, choice, expect, host, test, type Choice } from "@anomaly/tear/mbt";

const MAX_STATES = 3;
const N_HAPS = 6;
const MIN_STEPS = 3;

const lib = dlopen(
  fileURLToPath(new URL(`../../build/tear/libcomp_hap_ffi.${suffix}`, import.meta.url)),
  {
    chq_new: { args: [FFIType.i32, FFIType.i32], returns: FFIType.ptr },
    chq_free: { args: [FFIType.ptr], returns: FFIType.void },
    chq_observe: {
      args: [FFIType.ptr, FFIType.i32, FFIType.i32, FFIType.i32, FFIType.ptr],
      returns: FFIType.void,
    },
    chq_clear: { args: [FFIType.ptr], returns: FFIType.void },
    chq_size: { args: [FFIType.ptr], returns: FFIType.i32 },
    chq_hap: { args: [FFIType.ptr, FFIType.i32], returns: FFIType.i32 },
  },
).symbols;

type Act = { op: "observe"; hap: number; advance: number } | { op: "clear" };
type Call = { op: "observe"; hap: number; step: number } | { op: "clear" };
type Change = { index: number; oldHap: number; start: number; end: number };
type Snap = { size: number; haps: number[] };
// step: the caller's step. lastSeen: the step each tracked haplotype was last
// observed at, which the C keeps as t->last_ibs_step.
type State = { step: number; lastSeen: Record<string, number> };

const tracker = host<Pointer, Call, Change | null, Snap>({
  open: () => {
    const t = lib.chq_new(MAX_STATES, N_HAPS);
    if (t === null) throw new Error("chq_new returned NULL");
    return t;
  },
  act: (t, a) => {
    if (a.op === "clear") {
      lib.chq_clear(t);
      return null;
    }
    const out = new Int32Array(4);
    lib.chq_observe(t, a.hap, a.step, MIN_STEPS, out);
    return { index: out[0], oldHap: out[1], start: out[2], end: out[3] };
  },
  observe: (t) => {
    const size = lib.chq_size(t);
    return { size, haps: Array.from({ length: size }, (_, i) => lib.chq_hap(t, i)) };
  },
  close: (t) => lib.chq_free(t),
});

export default test<Act, State, { tracker: typeof tracker }>({
  id: "comp-hap-tracker",
  maxSteps: 12,
  hosts: { tracker },
  state: () => ({ step: 0, lastSeen: {} }),
  choices(): Choice<Act>[] {
    const cs: Choice<Act>[] = [choice<Act>({ op: "clear" })];
    for (let hap = 0; hap < N_HAPS; hap++) {
      for (const advance of [0, 1, 2]) cs.push(choice<Act>({ op: "observe", hap, advance }, 2));
    }
    return cs;
  },
  act(w, a) {
    if (a.op === "clear") {
      // Callers clear before each new target, whose steps start again at 0.
      w.state.step = 0;
      w.state.lastSeen = {};
      w.hosts.tracker.send({ op: "clear" });
      return;
    }
    w.state.step += a.advance;
    w.hosts.tracker.send({ op: "observe", hap: a.hap, step: w.state.step });
  },
  reply(w, sent, reply) {
    const call = sent.action as Call;
    if (call.op !== "observe") return;
    const change = reply as Change;
    const seen = w.state.lastSeen;
    if (String(call.hap) in seen) {
      assert(change.index === -1, "tracked-no-change", `hap ${call.hap} is tracked but moved slot ${change.index}`);
    }
    if (change.oldHap >= 0) {
      const least = Math.min(...Object.values(seen));
      assert(
        seen[String(change.oldHap)] === least,
        "evicts-least",
        `retired hap ${change.oldHap} last seen at step ${seen[String(change.oldHap)]}, least tracked step is ${least}`,
      );
      delete seen[String(change.oldHap)];
    }
    seen[String(call.hap)] = call.step;
  },
  check(w) {
    const snap = w.snapshots.tracker;
    assert(snap.size <= MAX_STATES, "size-bound", `size ${snap.size} > max_states ${MAX_STATES}`);
    const tracked = Object.keys(w.state.lastSeen).map(Number).sort((a, b) => a - b);
    expect([...snap.haps].sort((a, b) => a - b), "tracked-set").toEqual(tracked);
  },
});
