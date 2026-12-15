---------------------------- MODULE OutputCleanup ----------------------------
(* The cleanup of staged outputs across threads, signal handlers and exit().
   Source read at f87f6af and as changed by the commit that adds this file.

   Sources, functions and shared state:
   - src/main/run_outputs.c:146-233: cleanup.state (NONE, ARMED, DISCARDING,
     CLAIMING, PUBLISHING); remove_work (:169-176), which repeats its unlinks
     while rmdir (:174) finds the directory not empty; await_end;
     discard_work (:187-203), exit()'s cleanup: it blocks the interrupts on
     its own thread (:190), takes the work files only from ARMED, polling
     while main holds CLAIMING (:192-195), removes them and stores NONE
     (:197-198), then unblocks the interrupts (:202); discard_on_signal (:208-218), whose compare-and-swap takes
     them from ARMED and which polls while the state is DISCARDING or
     CLAIMING, then raises; discard_on_interrupt.
   - run_outputs_stage (:267-330): the interrupts blocked on main (:285),
     mkdtemp (:286), arm (:307), atexit(discard_work) (:309), the handlers
     (:328), the mask restored (:329).
   - run_outputs_publish (:334-409): checks, the interrupts blocked on main
     (:360), the claim from ARMED to CLAIMING (:362), the util_exiting read
     (:363), PUBLISHING or ARMED stored (:364), the mask restored (:365),
     renames (:370-384), backup unlinks (:385-388), NONE stored and
     remove_work (:389-390), rollback (:393-404), which re-arms only when
     every old file is back (:407), util_exit (:408).
   - src/blbutil/utilities.c:54-95: util_exit's exiting flag (:70) lets the
     first caller reach exit(1); a later caller pauses forever.
     util_exiting (:89) reads the flag. util_oom drops every util_try frame
     first.
   - src/bgen/bgen_files.c: remove_partial, registered at main.c:152 after
     discard_work, so exit() runs it first. It removes the BGEN work files
     unless bgen_files_complete (bgen_writer.c:722) ran, and afterwards
     bgen_files_open refuses.
   - src/main/main.c:141-184: stage :151, the reader threads start in
     sliding_window_open :153, window_writer_open :154 creates the BGEN and
     VCF work files (window_writer.c:265-268), window_writer_close :177
     writes the index (:507) then completes BGEN (:508), publish :178,
     sliding_window_close :180 joins the reader threads, return 0 :183.
   - Which threads can exit during publication: src/vcf/sliding_window.c
     (the reader is parked in hand_over, :391-400, once it handed over the
     last window), src/vcf/block_reader.c, src/blbutil/parallel.c:40-58,
     src/blbutil/line_reader.c:108,128, src/beagleutil/chrom_ids.c:23-30.

   Threads. Main, and Others: the threads that live from main.c:153 to the
   join at :180, and htslib's BGZF threads (window_writer.c:270,
   line_reader.c:73), which only host handlers. The sliding-window reader
   cannot exit once parked. The
   block-reader threads of a reference VCF keep reading ahead when the
   target ended first: util_oom in line_reader_next_raw or chrom_ids_index
   on the reader thread, and util_oom or parallel.c:52's util_exit, outside
   any util_try, on the parser thread, reach exit(1). With OthersExit each
   Other may call util_exit at any step before the join; without it the
   Others only host signal handlers.

   Signals. Signals counts the SIGHUP, SIGINT or SIGTERM arrivals that are
   not ignored; one inherited as ignored never arrives. Until :329 main, the
   only thread, holds them back, so none arrives before the handlers are in
   place. Then the kernel runs discard_on_signal on any live thread that
   neither runs it already, nor is inside exit()'s discard_work, nor is main
   between :360 and :365. The model also lets one run on a thread at
   "dclaim", which the code has blocked: this only adds behaviours. signal(sig,
   SIG_DFL) and raise(sig) end the process in one step when the handler
   returns.

   Steps. Each atomic compare-and-swap and store is one step, except that
   the util_exiting read at :363 and the store at :364 are one: publication
   starts at that read. remove_work is one step per unlink, then rmdir; a failed rmdir on
   a non-empty directory starts another pass, N+1 passes at most, where
   the code allows RUN_OUTPUT_COUNT+1. Each rename and unlink of publish and
   rollback is one step. A rename fails when its source or the directory is
   gone; RenameFails and RestoreFails also let it fail for another reason.
   rmdir succeeds only on an empty directory.

   Outputs. 1 is the index, 2 the VCF and 3 stands for the BGEN members.
   Every output is staged, and those in Existed had an old file. The old
   file is absent, at its destination, in old.* (backup) or gone. The new
   file is unwritten (none), in new.* (work), at its destination or gone.

   Waits: "paused" (util_exit's later caller), "pubwait" and "dwait"
   (await_end from :366 and :200) end only with the process, so a wait
   that nothing ends shows as a Terminates violation, and as a deadlock in
   the invariant runs. A handler's "hwait" ends when the state leaves
   DISCARDING and CLAIMING, or with the process; exit() at "dclaim" polls
   until the state leaves CLAIMING.

   Fairness: weak fairness on main's steps and on every step a thread or
   handler takes once started. Signal arrival, an Other's exit and main's
   injected errors have none.

   Assumptions and omissions: exclusive use of the prefix; util_strndup's
   out-of-memory exit before :307, an atexit or stat failure at :309-312,
   a failed backup unlink at :386, and a util_exit after :390 (run_stats_close
   or trace_close, main.c:179-181) are not injected; outputs written
   directly, without staging, are not described; a later util_exit caller
   pauses, and the model has no state in which two exit() calls would
   differ; run_outputs_free no longer discards; :328 installs the three
   handlers in one step; the BGEN members are one output, created before
   the VCF. A handler that waited
   forever for exit() could hold a stdio lock that exit() needs; the model
   has no locks, so it cannot show why the handler polls instead. *)
EXTENDS Naturals, Sequences

CONSTANTS N, Existed, WriteIndex, Others, OthersExit, Signals, ErrorBeforePub,
          RenameFails, RestoreFails, Start

Main == "main"
Threads == {Main} \cup Others
Files == 1..N
NONE == "NONE"
ARMED == "ARMED"
DISCARDING == "DISCARDING"
CLAIMING == "CLAIMING"
PUBLISHING == "PUBLISHING"
States == {NONE, ARMED, DISCARDING, CLAIMING, PUBLISHING}

ASSUME /\ N \in {2, 3}
       /\ Existed \subseteq Files /\ (Existed \ {1}) # {}
       /\ {WriteIndex, OthersExit, ErrorBeforePub, RenameFails, RestoreFails} \subseteq BOOLEAN
       /\ Signals \in Nat
       /\ Start \in {"stage", "write", "publish"}
       /\ Main \notin Others

HasNew(f) == f > 1 \/ WriteIndex
Bgen == {f \in Files : f = 3}
\* Work files in the order main creates them: window_writer.c:265, :268, :507.
Creates == (IF N = 3 THEN <<3>> ELSE <<>>) \o <<2>> \o (IF WriteIndex THEN <<1>> ELSE <<>>)
\* remove_work's order, the suffixes order of run_outputs.c:26-28.
Unlinks == <<2>> \o (IF N = 3 THEN <<3>> ELSE <<>>) \o <<1>>
StartPc == CASE Start = "stage" -> "mkdtemp"
             [] Start = "write" -> "write"
             [] OTHER -> "check"

VARIABLES
    state,          \* cleanup.state
    exiting,        \* util_exit's exiting flag
    proc,           \* "running", or how the process ended: "exit0", "exit1" or "signal"
    handlers,       \* :328 installed discard_on_signal
    pending,        \* signals yet to arrive
    finished,       \* bgen_files.c's finished flag
    dir,            \* the staging directory exists
    oldLoc,         \* per output: "absent", "dest", "backup" or "gone"
    newLoc,         \* per output: "none", "work", "dest" or "gone"
    pc,             \* per thread: its own program point
    ctx,            \* per thread: whose remove_work it runs: "exit0", "exit1" (exit()) or "pub" (:390)
    seen,           \* per thread: the state that :362 last found, or CLAIMING once main gave the files back
    hpc,            \* per thread: "none", or the step of the handler running on it
    ri,             \* per thread: the next position in Unlinks that remove_work unlinks
    rp,             \* per thread: remove_work's completed passes
    i,              \* main's loop index
    saved,          \* publish's saved[]
    installed,      \* publish's installed[]
    restoreFailed,  \* outputs whose rollback rename failed (:397)
    mdest,          \* per output: what main's own renames left at the destination: "old", "new" or "none"
    mphase,         \* "stage", "pre", "pub" (once :364 stores PUBLISHING), "post" (renames done) or "failed" (rolled back)
    errEarly        \* some thread called util_exit before main's :363 read

process == <<state, exiting, proc, handlers, pending, finished>>
disk == <<dir, oldLoc, newLoc>>
threads == <<pc, ctx, seen, hpc, ri, rp>>
records == <<i, saved, installed, restoreFailed, mdest>>
vars == <<process, disk, threads, records, mphase, errEarly>>

Init ==
    /\ state = IF Start = "stage" THEN NONE ELSE ARMED
    /\ exiting = FALSE
    /\ proc = "running"
    /\ handlers = (Start # "stage")
    /\ pending = Signals
    /\ finished = (Start = "publish")
    /\ dir = (Start # "stage")
    /\ oldLoc = [f \in Files |-> IF f \in Existed THEN "dest" ELSE "absent"]
    /\ newLoc = [f \in Files |-> IF Start = "publish" /\ HasNew(f) THEN "work" ELSE "none"]
    /\ pc = [t \in Threads |-> IF t = Main THEN StartPc ELSE "run"]
    /\ ctx = [t \in Threads |-> "exit1"]
    /\ seen = [t \in Threads |-> NONE]
    /\ hpc = [t \in Threads |-> "none"]
    /\ ri = [t \in Threads |-> 1]
    /\ rp = [t \in Threads |-> 0]
    /\ i = 1
    /\ saved = {} /\ installed = {} /\ restoreFailed = {}
    /\ mdest = [f \in Files |-> IF f \in Existed THEN "old" ELSE "none"]
    /\ mphase = IF Start = "stage" THEN "stage" ELSE "pre"
    /\ errEarly = FALSE

\* The thread runs its own code: the process lives and no handler runs on it.
Live(t) == proc = "running" /\ hpc[t] = "none"
\* exit()'s discard_work blocks the interrupts on its thread (:190) until it
\* has stored NONE (:202), and for good once it waits; main blocks them while
\* it holds CLAIMING (:360-365).
Masked(t) == \/ ctx[t] # "pub" /\ pc[t] \in {"drm", "drmdir", "dwait"}
             \/ t = Main /\ pc[t] = "excheck"
InDir(f) == oldLoc[f] = "backup" \/ newLoc[f] = "work"
Empty == \A f \in Files : ~InDir(f)
\* unlink of a work path: a missing file stays missing.
Unlink(f) == newLoc' = [newLoc EXCEPT ![f] = IF @ = "work" THEN "gone" ELSE @]
\* rmdir fails on a non-empty directory: remove_work makes another pass.
Retry(t) == dir /\ ~Empty /\ rp[t] < N

\* util_exit outside util_try (utilities.c:70-86). The first caller runs
\* exit(1), whose atexit handlers are remove_partial, once main.c:152 has
\* registered it, then discard_work. A later caller pauses forever.
UtilExit(t) ==
    /\ exiting' = TRUE
    /\ errEarly' = (errEarly \/ mphase \in {"stage", "pre"})
    /\ IF exiting
       THEN /\ pc' = [pc EXCEPT ![t] = "paused"]
            /\ UNCHANGED ctx
       ELSE /\ pc' = [pc EXCEPT ![t] = IF mphase = "stage" THEN "dclaim" ELSE "partial"]
            /\ ctx' = [ctx EXCEPT ![t] = "exit1"]

-----------------------------------------------------------------------------
(* exit() and remove_work on any thread. *)

\* remove_partial (bgen_files.c:16-23) removes the BGEN work files unless bgen_files_complete ran.
ExitPartial(t) ==
    /\ Live(t) /\ pc[t] = "partial"
    /\ finished' = TRUE
    /\ newLoc' = IF finished THEN newLoc
                 ELSE [f \in Files |-> IF f \in Bgen /\ newLoc[f] = "work" THEN "gone" ELSE newLoc[f]]
    /\ pc' = [pc EXCEPT ![t] = "dclaim"]
    /\ UNCHANGED <<state, exiting, proc, handlers, pending, dir, oldLoc, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* :190-201 block the interrupts, then the compare-and-swap from ARMED,
\* polled while main holds CLAIMING. DISCARDING: a handler ends the process. NONE or
\* PUBLISHING: leave the files, and exit() ends the process.
DiscardClaim(t) ==
    /\ Live(t) /\ pc[t] = "dclaim" /\ state # CLAIMING
    /\ CASE state = ARMED ->
              /\ state' = DISCARDING
              /\ pc' = [pc EXCEPT ![t] = "drm"] /\ ri' = [ri EXCEPT ![t] = 1] /\ rp' = [rp EXCEPT ![t] = 0]
              /\ UNCHANGED proc
         [] state = DISCARDING ->
              /\ pc' = [pc EXCEPT ![t] = "dwait"] /\ UNCHANGED <<state, proc, ri, rp>>
         [] OTHER ->
              /\ proc' = ctx[t] /\ UNCHANGED <<state, pc, ri, rp>>
    /\ UNCHANGED <<exiting, handlers, pending, finished, disk, ctx, seen, hpc, records, mphase, errEarly>>

\* remove_work :170-173, one unlink per step.
DiscardUnlink(t) ==
    /\ Live(t) /\ pc[t] = "drm"
    /\ Unlink(Unlinks[ri[t]])
    /\ IF ri[t] = N
       THEN pc' = [pc EXCEPT ![t] = "drmdir"] /\ UNCHANGED ri
       ELSE ri' = [ri EXCEPT ![t] = @ + 1] /\ UNCHANGED pc
    /\ UNCHANGED <<process, dir, oldLoc, ctx, seen, hpc, rp, records, mphase, errEarly>>

\* :174 rmdir. Publication goes on to the join; exit() stores NONE (:198).
DiscardRmdir(t) ==
    /\ Live(t) /\ pc[t] = "drmdir"
    /\ IF Retry(t)
       THEN /\ pc' = [pc EXCEPT ![t] = "drm"] /\ ri' = [ri EXCEPT ![t] = 1] /\ rp' = [rp EXCEPT ![t] = @ + 1]
            /\ UNCHANGED <<dir, state>>
       ELSE /\ dir' = (dir /\ ~Empty)
            /\ UNCHANGED <<ri, rp>>
            /\ IF ctx[t] = "pub"
               THEN pc' = [pc EXCEPT ![t] = "join"] /\ UNCHANGED state
               ELSE state' = NONE /\ pc' = [pc EXCEPT ![t] = "dend"]
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, oldLoc, newLoc, ctx, seen, hpc, records, mphase, errEarly>>

\* exit() runs the remaining atexit handlers and ends the process.
DiscardEnd(t) ==
    /\ Live(t) /\ pc[t] = "dend"
    /\ proc' = ctx[t]
    /\ UNCHANGED <<state, exiting, handlers, pending, finished, disk, threads, records, mphase, errEarly>>

-----------------------------------------------------------------------------
(* Signals and discard_on_signal. *)

\* The kernel runs discard_on_signal on a live thread that is not running it
\* already and is not inside exit()'s discard_work.
SignalArrive(t) ==
    /\ proc = "running" /\ pending > 0 /\ handlers
    /\ hpc[t] = "none" /\ pc[t] # "joined" /\ ~Masked(t)
    /\ hpc' = [hpc EXCEPT ![t] = "cas"]
    /\ pending' = pending - 1
    /\ UNCHANGED <<state, exiting, proc, handlers, finished, disk, pc, ctx, seen, ri, rp, records, mphase, errEarly>>

\* :210 the compare-and-swap from ARMED takes the work files.
HandlerTake(t) ==
    /\ proc = "running" /\ hpc[t] = "cas" /\ state = ARMED
    /\ state' = DISCARDING
    /\ hpc' = [hpc EXCEPT ![t] = "rm"]
    /\ ri' = [ri EXCEPT ![t] = 1] /\ rp' = [rp EXCEPT ![t] = 0]
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, disk, pc, ctx, seen, records, mphase, errEarly>>

\* :210-214 another handler or exit() is discarding, or main holds CLAIMING: poll.
HandlerAwait(t) ==
    /\ proc = "running" /\ hpc[t] = "cas" /\ state \in {DISCARDING, CLAIMING}
    /\ hpc' = [hpc EXCEPT ![t] = "hwait"]
    /\ UNCHANGED <<process, disk, pc, ctx, seen, ri, rp, records, mphase, errEarly>>

\* exit() stored NONE, or main decided: the compare-and-swap again.
HandlerResume(t) ==
    /\ proc = "running" /\ hpc[t] = "hwait" /\ state \notin {DISCARDING, CLAIMING}
    /\ hpc' = [hpc EXCEPT ![t] = "cas"]
    /\ UNCHANGED <<process, disk, pc, ctx, seen, ri, rp, records, mphase, errEarly>>

\* NONE or PUBLISHING: nothing to discard.
HandlerPass(t) ==
    /\ proc = "running" /\ hpc[t] = "cas" /\ state \in {NONE, PUBLISHING}
    /\ hpc' = [hpc EXCEPT ![t] = "raise"]
    /\ UNCHANGED <<process, disk, pc, ctx, seen, ri, rp, records, mphase, errEarly>>

HandlerUnlink(t) ==
    /\ proc = "running" /\ hpc[t] = "rm"
    /\ Unlink(Unlinks[ri[t]])
    /\ IF ri[t] = N
       THEN hpc' = [hpc EXCEPT ![t] = "rmdir"] /\ UNCHANGED ri
       ELSE ri' = [ri EXCEPT ![t] = @ + 1] /\ UNCHANGED hpc
    /\ UNCHANGED <<process, dir, oldLoc, pc, ctx, seen, rp, records, mphase, errEarly>>

HandlerRmdir(t) ==
    /\ proc = "running" /\ hpc[t] = "rmdir"
    /\ IF Retry(t)
       THEN /\ hpc' = [hpc EXCEPT ![t] = "rm"] /\ ri' = [ri EXCEPT ![t] = 1] /\ rp' = [rp EXCEPT ![t] = @ + 1]
            /\ UNCHANGED dir
       ELSE /\ dir' = (dir /\ ~Empty) /\ hpc' = [hpc EXCEPT ![t] = "raise"]
            /\ UNCHANGED <<ri, rp>>
    /\ UNCHANGED <<process, oldLoc, newLoc, pc, ctx, seen, records, mphase, errEarly>>

\* :216-217 the default action ends the process once the handler returns.
HandlerRaise(t) ==
    /\ proc = "running" /\ hpc[t] = "raise"
    /\ proc' = "signal"
    /\ UNCHANGED <<state, exiting, handlers, pending, finished, disk, threads, records, mphase, errEarly>>

-----------------------------------------------------------------------------
(* The other threads. *)

\* util_oom, or util_exit outside util_try, before the join at main.c:180.
OtherExit(o) ==
    /\ OthersExit /\ Live(o) /\ pc[o] = "run" /\ mphase # "stage"
    /\ UtilExit(o)
    /\ UNCHANGED <<state, proc, handlers, pending, finished, disk, seen, hpc, ri, rp, records, mphase>>

-----------------------------------------------------------------------------
(* The main thread. *)

\* :286 mkdtemp, :307 arm, :309 atexit(discard_work), with the interrupts held back since :285.
MainStage ==
    /\ Live(Main) /\ pc[Main] = "mkdtemp"
    /\ dir' = TRUE /\ state' = ARMED
    /\ pc' = [pc EXCEPT ![Main] = "plan"]
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, oldLoc, newLoc, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* :313-327 record the work paths, :328 installs the handlers and :329 restores the mask.
MainHandlers ==
    /\ Live(Main) /\ pc[Main] = "plan"
    /\ handlers' = TRUE /\ mphase' = "pre"
    /\ pc' = [pc EXCEPT ![Main] = "write"]
    /\ UNCHANGED <<state, exiting, proc, pending, finished, disk, ctx, seen, hpc, ri, rp, records, errEarly>>

\* open(O_CREAT) needs the directory, and bgen_files_open refuses once remove_partial ran.
CanCreate == dir /\ ~(Creates[i] \in Bgen /\ finished)

MainCreate ==
    /\ Live(Main) /\ pc[Main] = "write" /\ CanCreate
    /\ newLoc' = [newLoc EXCEPT ![Creates[i]] = "work"]
    /\ IF i = Len(Creates)
       THEN pc' = [pc EXCEPT ![Main] = "close"] /\ i' = 1
       ELSE i' = i + 1 /\ UNCHANGED pc
    /\ UNCHANGED <<process, dir, oldLoc, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>

\* The open fails: "Error opening".
MainCreateFails ==
    /\ Live(Main) /\ pc[Main] = "write" /\ ~CanCreate
    /\ UtilExit(Main)
    /\ UNCHANGED <<state, proc, handlers, pending, finished, disk, seen, hpc, ri, rp, records, mphase>>

\* bgen_files_complete (bgen_writer.c:722) in window_writer_close.
MainComplete ==
    /\ Live(Main) /\ pc[Main] = "close"
    /\ finished' = TRUE
    /\ pc' = [pc EXCEPT ![Main] = "check"]
    /\ UNCHANGED <<state, exiting, proc, handlers, pending, disk, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* An error that main raises before publication.
MainError ==
    /\ ErrorBeforePub /\ Live(Main) /\ pc[Main] \in {"plan", "write", "close", "check"}
    /\ UtilExit(Main)
    /\ UNCHANGED <<state, proc, handlers, pending, finished, disk, seen, hpc, ri, rp, records, mphase>>

\* :347 stats the work file of each destination it replaces.
CheckOk == \A f \in Existed : HasNew(f) => newLoc[f] = "work"

MainCheck ==
    /\ Live(Main) /\ pc[Main] = "check" /\ CheckOk
    /\ pc' = [pc EXCEPT ![Main] = "cas"]
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* :347 "Error writing".
MainCheckFails ==
    /\ Live(Main) /\ pc[Main] = "check" /\ ~CheckOk
    /\ UtilExit(Main)
    /\ UNCHANGED <<state, proc, handlers, pending, finished, disk, seen, hpc, ri, rp, records, mphase>>

\* :360 block the interrupts on main, :362 claim ARMED as CLAIMING; when the claim fails, :366 await_end.
MainPublish ==
    /\ Live(Main) /\ pc[Main] = "cas" /\ state = ARMED
    /\ state' = CLAIMING
    /\ pc' = [pc EXCEPT ![Main] = "excheck"] /\ i' = 1
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, disk, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>
MainPublishAwaits ==
    /\ Live(Main) /\ pc[Main] = "cas" /\ state # ARMED
    /\ seen' = [seen EXCEPT ![Main] = state]
    /\ pc' = [pc EXCEPT ![Main] = "pubwait"]
    /\ UNCHANGED <<process, disk, ctx, hpc, ri, rp, records, mphase, errEarly>>

\* :363-365 util_exiting decides: store PUBLISHING, or give the work files
\* back to exit() on another thread as ARMED and await_end; then restore
\* the mask.
MainExitCheck ==
    /\ Live(Main) /\ pc[Main] = "excheck"
    /\ IF exiting
       THEN /\ state' = ARMED /\ seen' = [seen EXCEPT ![Main] = CLAIMING]
            /\ pc' = [pc EXCEPT ![Main] = "pubwait"] /\ UNCHANGED mphase
       ELSE /\ state' = PUBLISHING /\ mphase' = "pub"
            /\ pc' = [pc EXCEPT ![Main] = "save"] /\ UNCHANGED seen
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, disk, ctx, hpc, ri, rp, records, errEarly>>

Rollback == pc' = [pc EXCEPT ![Main] = "rollback"] /\ i' = N
AfterSave == IF i = 1 THEN i' = 2 /\ UNCHANGED pc
                      ELSE pc' = [pc EXCEPT ![Main] = "install"] /\ UNCHANGED i

\* :374-377 move an old file to old.*.
MainSave ==
    /\ Live(Main) /\ pc[Main] = "save"
    /\ i \in Existed => dir
    /\ IF i \in Existed
       THEN /\ oldLoc' = [oldLoc EXCEPT ![i] = "backup"]
            /\ saved' = saved \cup {i}
            /\ mdest' = [mdest EXCEPT ![i] = "none"]
       ELSE UNCHANGED <<oldLoc, saved, mdest>>
    /\ AfterSave
    /\ UNCHANGED <<process, dir, newLoc, ctx, seen, hpc, ri, rp, installed, restoreFailed, mphase, errEarly>>

MainSaveFails ==
    /\ Live(Main) /\ pc[Main] = "save" /\ i \in Existed /\ (~dir \/ RenameFails)
    /\ Rollback
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>

AfterInstall == IF i = N THEN pc' = [pc EXCEPT ![Main] = "index"] /\ UNCHANGED i
                         ELSE pc' = [pc EXCEPT ![Main] = "save"] /\ i' = i + 1

\* :378-381 rename new.* to the destination.
MainInstall ==
    /\ Live(Main) /\ pc[Main] = "install" /\ newLoc[i] = "work"
    /\ newLoc' = [newLoc EXCEPT ![i] = "dest"]
    /\ installed' = installed \cup {i}
    /\ mdest' = [mdest EXCEPT ![i] = "new"]
    /\ AfterInstall
    /\ UNCHANGED <<process, dir, oldLoc, ctx, seen, hpc, ri, rp, saved, restoreFailed, mphase, errEarly>>

MainInstallFails ==
    /\ Live(Main) /\ pc[Main] = "install" /\ (newLoc[i] # "work" \/ RenameFails)
    /\ Rollback
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>

\* :383-384 install the new index last.
MainIndex ==
    /\ Live(Main) /\ pc[Main] = "index" /\ (WriteIndex => newLoc[1] = "work")
    /\ newLoc' = IF WriteIndex THEN [newLoc EXCEPT ![1] = "dest"] ELSE newLoc
    /\ mdest' = IF WriteIndex THEN [mdest EXCEPT ![1] = "new"] ELSE mdest
    /\ mphase' = "post"
    /\ pc' = [pc EXCEPT ![Main] = "drop"] /\ i' = 1
    /\ UNCHANGED <<process, dir, oldLoc, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, errEarly>>

MainIndexFails ==
    /\ Live(Main) /\ pc[Main] = "index" /\ WriteIndex /\ (newLoc[1] # "work" \/ RenameFails)
    /\ Rollback
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>

\* :385-388 unlink each backup.
MainDrop ==
    /\ Live(Main) /\ pc[Main] = "drop"
    /\ oldLoc' = IF i \in saved THEN [oldLoc EXCEPT ![i] = "gone"] ELSE oldLoc
    /\ IF i = N
       THEN pc' = [pc EXCEPT ![Main] = "release"] /\ UNCHANGED i
       ELSE i' = i + 1 /\ UNCHANGED pc
    /\ UNCHANGED <<process, dir, newLoc, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, mdest, mphase, errEarly>>

\* :389 store NONE, then :390 remove_work on main.
MainRelease ==
    /\ Live(Main) /\ pc[Main] = "release"
    /\ state' = NONE
    /\ pc' = [pc EXCEPT ![Main] = "drm"] /\ ctx' = [ctx EXCEPT ![Main] = "pub"]
    /\ ri' = [ri EXCEPT ![Main] = 1] /\ rp' = [rp EXCEPT ![Main] = 0]
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, disk, seen, hpc, records, mphase, errEarly>>

AfterRestore == IF i = 1 THEN pc' = [pc EXCEPT ![Main] = "failed"] /\ mphase' = "failed" /\ UNCHANGED i
                         ELSE i' = i - 1 /\ UNCHANGED <<pc, mphase>>

\* :394-404 from the last output back: rename old.* over the destination, or
\* unlink a new file installed where no old one was.
MainRestore ==
    /\ Live(Main) /\ pc[Main] = "rollback"
    /\ CASE i \in saved ->
              /\ oldLoc' = [oldLoc EXCEPT ![i] = "dest"]
              /\ newLoc' = [newLoc EXCEPT ![i] = IF @ = "dest" THEN "gone" ELSE @]
              /\ mdest' = [mdest EXCEPT ![i] = "old"]
         [] i \notin saved /\ i \in installed ->
              /\ newLoc' = [newLoc EXCEPT ![i] = "gone"]
              /\ mdest' = [mdest EXCEPT ![i] = "none"]
              /\ UNCHANGED oldLoc
         [] OTHER -> UNCHANGED <<oldLoc, newLoc, mdest>>
    /\ AfterRestore
    /\ UNCHANGED <<process, dir, ctx, seen, hpc, ri, rp, saved, installed, restoreFailed, errEarly>>

\* :397-399 or :401-402: the rename or unlink fails and the file stays.
MainRestoreFails ==
    /\ Live(Main) /\ pc[Main] = "rollback" /\ RestoreFails /\ (i \in saved \/ i \in installed)
    /\ restoreFailed' = IF i \in saved THEN restoreFailed \cup {i} ELSE restoreFailed
    /\ AfterRestore
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, saved, installed, mdest, errEarly>>

\* :407 with every old file back, exit() may discard the work files.
MainRearm ==
    /\ Live(Main) /\ pc[Main] = "failed"
    /\ state' = IF restoreFailed = {} THEN ARMED ELSE state
    /\ pc' = [pc EXCEPT ![Main] = "failexit"]
    /\ UNCHANGED <<exiting, proc, handlers, pending, finished, disk, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* :408 "Error replacing".
MainFailed ==
    /\ Live(Main) /\ pc[Main] = "failexit"
    /\ UtilExit(Main)
    /\ UNCHANGED <<state, proc, handlers, pending, finished, disk, seen, hpc, ri, rp, records, mphase>>

\* main.c:180 joins the reader threads once they return.
MainJoin ==
    /\ Live(Main) /\ pc[Main] = "join"
    /\ \A o \in Others : pc[o] = "run" /\ hpc[o] = "none"
    /\ pc' = [t \in Threads |-> IF t = Main THEN "return" ELSE "joined"]
    /\ UNCHANGED <<process, disk, ctx, seen, hpc, ri, rp, records, mphase, errEarly>>

\* main.c:183 return 0: exit(0) runs remove_partial and discard_work.
MainReturn ==
    /\ Live(Main) /\ pc[Main] = "return"
    /\ pc' = [pc EXCEPT ![Main] = "partial"]
    /\ ctx' = [ctx EXCEPT ![Main] = "exit0"]
    /\ UNCHANGED <<process, disk, seen, hpc, ri, rp, records, mphase, errEarly>>

\* Stutter once the process has ended.
Done == proc # "running" /\ UNCHANGED vars

MainStep ==
    \/ MainStage \/ MainHandlers \/ MainCreate \/ MainCreateFails \/ MainComplete
    \/ MainError \/ MainCheck \/ MainCheckFails \/ MainPublish \/ MainPublishAwaits \/ MainExitCheck
    \/ MainSave \/ MainSaveFails \/ MainInstall \/ MainInstallFails
    \/ MainIndex \/ MainIndexFails \/ MainDrop \/ MainRelease \/ MainRestore \/ MainRestoreFails
    \/ MainRearm \/ MainFailed \/ MainJoin \/ MainReturn

ThreadStep(t) ==
    \/ ExitPartial(t) \/ DiscardClaim(t) \/ DiscardUnlink(t) \/ DiscardRmdir(t) \/ DiscardEnd(t)

HandlerStep(t) ==
    \/ HandlerTake(t) \/ HandlerAwait(t) \/ HandlerResume(t) \/ HandlerPass(t)
    \/ HandlerUnlink(t) \/ HandlerRmdir(t) \/ HandlerRaise(t)

Next ==
    \/ MainStep
    \/ \E t \in Threads : ThreadStep(t) \/ HandlerStep(t) \/ SignalArrive(t)
    \/ \E o \in Others : OtherExit(o)
    \/ Done

Fairness ==
    /\ WF_vars(MainStep)
    /\ \A t \in Threads : WF_vars(ThreadStep(t)) /\ WF_vars(HandlerStep(t))

Spec == Init /\ [][Next]_vars /\ Fairness

-----------------------------------------------------------------------------
(* Checks. *)

Ended == proc # "running"
OldInPlace == \A f \in Existed : oldLoc[f] = "dest"

TypeOK ==
    /\ state \in States
    /\ exiting \in BOOLEAN
    /\ proc \in {"running", "exit0", "exit1", "signal"}
    /\ handlers \in BOOLEAN
    /\ pending \in 0..Signals
    /\ finished \in BOOLEAN
    /\ dir \in BOOLEAN
    /\ oldLoc \in [Files -> {"absent", "dest", "backup", "gone"}]
    /\ newLoc \in [Files -> {"none", "work", "dest", "gone"}]
    /\ pc \in [Threads -> {"mkdtemp", "plan", "write", "close", "check", "cas", "excheck", "save",
                           "install", "index", "drop", "release", "rollback", "failed", "failexit",
                           "join", "return", "pubwait", "run", "joined", "paused", "partial",
                           "dclaim", "dwait", "drm", "drmdir", "dend"}]
    /\ ctx \in [Threads -> {"exit0", "exit1", "pub"}]
    /\ seen \in [Threads -> States]
    /\ hpc \in [Threads -> {"none", "cas", "rm", "rmdir", "raise", "hwait"}]
    /\ ri \in [Threads -> Files]
    /\ rp \in [Threads -> 0..N]
    /\ i \in Files
    /\ saved \subseteq Existed
    /\ installed \subseteq (Files \ {1})
    /\ restoreFailed \subseteq saved
    /\ mdest \in [Files -> {"old", "new", "none"}]
    /\ mphase \in {"stage", "pre", "pub", "post", "failed"}
    /\ errEarly \in BOOLEAN

\* One of a handler, exit() and publication's :390 call removes the work files.
Removing(t) == pc[t] \in {"drm", "drmdir"}
HRemoving(t) == hpc[t] \in {"rm", "rmdir"}
OneCleanup ==
    /\ \A t, u \in Threads : Removing(t) /\ Removing(u) => t = u
    /\ \A t, u \in Threads : HRemoving(t) /\ HRemoving(u) => t = u
    /\ ~((\E t \in Threads : Removing(t)) /\ (\E t \in Threads : HRemoving(t)))

\* docs/usage.md:73 "An error before publication leaves the old files in place."
ErrorKeepsOld == Ended /\ errEarly => OldInPlace

\* docs/usage.md:75 "SIGHUP, SIGINT or SIGTERM before publication removes the
\* private directory and leaves the old files in place."
SignalCleans == proc = "signal" /\ mphase \in {"stage", "pre"} => ~dir /\ OldInPlace

\* docs/usage.md:75 "An interrupted publication leaves the new files it had not
\* installed and the old files it had set aside in that directory."
InterruptKeeps ==
    proc = "signal" /\ mphase = "pub" =>
        \A f \in Files : /\ HasNew(f) /\ f \notin installed => newLoc[f] = "work"
                         /\ f \in saved => oldLoc[f] \in {"backup", "dest"}

\* docs/usage.md:73 "A failed restoration ... keeps the new files it had not
\* installed beside it": a new output is never gone while its old file sits in
\* a backup.
NewNotLost == Ended => \A f \in Files : HasNew(f) /\ oldLoc[f] = "backup" => newLoc[f] \in {"work", "dest"}

\* run_outputs.c:143-144 "Only private files may be removed on exit." Each
\* destination holds what main's own renames and rollback left there.
Dest(f) == CASE oldLoc[f] = "dest" -> "old" [] newLoc[f] = "dest" -> "new" [] OTHER -> "none"
OnlyPrivateRemoved == Ended => \A f \in Files : Dest(f) = mdest[f]

\* run_outputs.c:144 "Backups survive a failed rollback."
BackupsSurvive == Ended => \A f \in restoreFailed : oldLoc[f] = "backup"

\* An error before publication also removes the private directory, unless a
\* signal ended the process first.
ErrorRemovesDir == Ended /\ errEarly /\ proc # "signal" => ~dir

\* A successful run leaves the new files at their destinations and neither
\* backups nor the private directory.
SuccessPublishes ==
    proc = "exit0" => /\ ~dir
                      /\ \A f \in Files : HasNew(f) => newLoc[f] = "dest"
                      /\ \A f \in Files : oldLoc[f] \in {"absent", "gone"}

\* docs/usage.md:73 "If a rename fails it attempts to restore the old files":
\* with every restoration done, each destination holds what it held before.
RollbackRestores ==
    Ended /\ mphase = "failed" /\ restoreFailed = {} =>
        \A f \in Files : Dest(f) = IF f \in Existed THEN "old" ELSE "none"

\* exit() never ends the process while a handler removes the work files or
\* main holds CLAIMING.
ExitEndsCleanly == proc \in {"exit0", "exit1"} => state \notin {DISCARDING, CLAIMING}

\* The process always ends: no thread waits forever with nothing left to end it.
Terminates == <>Ended

\* States the properties depend on, for the matrix's reach checks.
HandlerParked == \E t \in Threads : hpc[t] = "hwait"
ExitParked == \E t \in Threads : pc[t] = "dwait"
\* :362 found NONE: exit() on another thread already removed the work files.
PublishFindsNone == pc[Main] = "pubwait" /\ seen[Main] = NONE /\ state = NONE
PublishFindsDiscarding == pc[Main] = "pubwait" /\ seen[Main] = DISCARDING
\* A handler polls while exit() on another thread removes the work files.
HandlerWaitsForExit == \E t, u \in Threads : t # u /\ hpc[u] = "hwait" /\ ctx[t] # "pub" /\ Removing(t)
\* rmdir found the directory not empty and remove_work made another pass.
RemoveRetries == \E t \in Threads : rp[t] > 0
\* main claimed publication after another thread entered util_exit, moved nothing and gave the files back.
PublishBacksOff == pc[Main] = "pubwait" /\ seen[Main] = CLAIMING
\* exit() on another thread polls while main holds CLAIMING.
ExitWaitsForClaim == \E t \in Threads : pc[t] = "dclaim" /\ state = CLAIMING
\* A handler polls while main holds CLAIMING.
HandlerWaitsForClaim == \E t \in Threads : hpc[t] = "hwait" /\ state = CLAIMING
\* exit() on another thread ended the process during publication and left the work files.
ExitLeavesPublication == proc = "exit1" /\ mphase = "pub" /\ \E f \in Files : newLoc[f] = "work"
RollbackKeepsBackup == restoreFailed # {}
RollbackRearms == pc[Main] = "failexit" /\ state = ARMED
SignalDuringPublication == proc = "signal" /\ mphase = "pub"
CleanExit == proc = "exit0"
=============================================================================
