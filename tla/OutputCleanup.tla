---------------------------- MODULE OutputCleanup ----------------------------
(* Who publishes the staged output files of src/main/run_outputs.c, and who
   removes them, when the run can end at any point.

   cleanup.lock covers cleanup.armed and every step that publishes or removes
   a work file. Three parties take it:
   - main, in run_outputs_publish, for replace_all and remove_backups;
   - exit() on any thread, in discard_work;
   - the interrupt thread, in await_interrupt. It takes SIGHUP, SIGINT or
     SIGTERM with sigwait, removes the work files and keeps the lock until the
     process ends. hold_interrupts blocks these signals before mkdtemp, on main
     and so on every later thread, and one that arrives before the interrupt
     thread starts waits for it.

   Main creates the work files without the lock (open_fd, and vcf_index_write
   for the index), so a file can appear after remove_work unlinked its path.
   remove_work then makes another pass.

   Also modelled: util_exit's exiting flag (src/blbutil/utilities.c), whose
   first caller runs exit(1) and whose later callers pause; remove_partial
   (src/bgen/bgen_files.c), which exit() runs before discard_work; and
   sliding_window_close, which joins the reader threads after publication.

   Init chooses which outputs existed, whether there is BGEN output and
   whether main writes an index. Every run lets main fail at any step before
   publication, any rename and any rollback step fail, each reader thread in
   Others call util_exit, and one signal arrive, all at any time.

   Steps. Taking the lock and reading what it covers is one step, and so is
   the last step under the lock and its release. Each unlink, rename and rmdir
   is a step of its own. rmdir succeeds only on an empty directory.

   Fairness: weak fairness on main and on every step a thread takes once it
   started to exit or took a signal. The signal and an error on another thread
   have none.

   Not modelled: another process that uses the prefix; outputs written
   directly, without staging; a backup that remove_backups cannot unlink; an
   error after publication on main; a second signal, which stays blocked until
   await_interrupt has removed the work files; and PID 1, on which the default
   action has no effect and await_interrupt calls _exit. The BGEN members are
   one output. *)
EXTENDS Naturals

CONSTANT Others

Main == "main"
Intr == "interrupt"
Threads == {Main, Intr} \cup Others
Files == 1..3   \* the index, the VCF and the BGEN members, in replace_all's order
Free == "free"

ASSUME Main \notin Others /\ Intr \notin Others

\* remove_work's order.
Unlinks == <<2, 3, 1>>

VARIABLES
    existed,    \* the outputs that existed before the run
    new,        \* the outputs this run writes
    lock,       \* cleanup.lock's holder, or Free
    armed,      \* cleanup.armed
    u,          \* remove_work's next position in Unlinks
    pass,       \* remove_work's completed passes
    proc,       \* "running", or how the process ended: "exit0", "exit1" or "signal"
    signal,     \* a signal has arrived, and stays blocked until await_interrupt takes it
    exiting,    \* util_exit's exiting flag, which await_interrupt sets too
    finished,   \* bgen_files.c's finished flag
    dir,        \* the private directory exists
    oldLoc,     \* per output, the old file: "absent", "dest", "backup" or "gone"
    newLoc,     \* per output, the new file: "none", "work", "dest" or "gone"
    pc,         \* per thread
    i,          \* main's loop index
    saved,      \* replace_all's saved[]
    installed,  \* replace_all's installed[]
    stuck,      \* the outputs whose rollback step failed
    phase,      \* "before", "publishing", "done" or "failed" (rolled back)
    early       \* a thread called util_exit before publication started

inputs == <<existed, new>>
removal == <<u, pass>>
process == <<proc, signal, exiting, finished>>
disk == <<dir, oldLoc, newLoc>>
moves == <<saved, installed, stuck>>
vars == <<inputs, lock, armed, removal, process, disk, pc, i, moves, phase, early>>

Init ==
    /\ new \in {{2}, {1, 2}, {2, 3}, {1, 2, 3}}
    \* Only an old VCF or BGEN file makes run_outputs_stage stage the run.
    /\ existed \in {e \in SUBSET Files : e \ {1} # {} /\ (3 \in e => 3 \in new)}
    /\ lock = Free /\ armed = FALSE
    /\ u = 1 /\ pass = 0
    /\ proc = "running" /\ signal = FALSE /\ exiting = FALSE /\ finished = FALSE
    /\ dir = FALSE
    /\ oldLoc = [f \in Files |-> IF f \in existed THEN "dest" ELSE "absent"]
    /\ newLoc = [f \in Files |-> "none"]
    /\ pc = [t \in Threads |-> IF t = Main THEN "stage" ELSE "none"]
    /\ i = 3
    /\ saved = {} /\ installed = {} /\ stuck = {}
    /\ phase = "before" /\ early = FALSE

At(t, label) == proc = "running" /\ pc[t] = label
Goto(t, label) == pc' = [pc EXCEPT ![t] = label]

------------------------------------------------------------------------------
(* Ending the run: util_exit, exit() and the interrupt thread. *)

\* util_exit outside util_try, and util_oom.
UtilExit(t) ==
    /\ exiting' = TRUE
    /\ early' = (early \/ phase = "before")
    /\ Goto(t, IF exiting THEN "paused" ELSE "partial")

\* remove_partial removes the BGEN work files unless bgen_files_complete ran,
\* and afterwards bgen_files_open refuses.
ExitPartial(t) ==
    /\ At(t, "partial")
    /\ finished' = TRUE
    /\ newLoc' = IF ~finished /\ newLoc[3] = "work" THEN [newLoc EXCEPT ![3] = "gone"] ELSE newLoc
    /\ Goto(t, "discard")
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, signal, exiting, dir, oldLoc, i, moves, phase, early>>

\* discard_work.
ExitDiscard(t) ==
    /\ At(t, "discard") /\ lock = Free
    /\ IF armed
       THEN lock' = t /\ armed' = FALSE /\ u' = 1 /\ pass' = 0 /\ Goto(t, "unlink")
       ELSE UNCHANGED <<lock, armed, removal>> /\ Goto(t, "end")
    /\ UNCHANGED <<inputs, process, disk, i, moves, phase, early>>

\* Only main's return after publication ends with status 0.
ExitEnd(t) ==
    /\ At(t, "end")
    /\ proc' = IF t = Main /\ phase = "done" THEN "exit0" ELSE "exit1"
    /\ UNCHANGED <<inputs, lock, armed, removal, signal, exiting, finished, disk, pc, i, moves, phase, early>>

SignalArrives ==
    /\ proc = "running" /\ ~signal /\ signal' = TRUE
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, exiting, finished, disk, pc, i, moves, phase, early>>

\* await_interrupt.
InterruptTake ==
    /\ At(Intr, "wait") /\ signal /\ lock = Free
    /\ lock' = Intr /\ armed' = FALSE
    /\ u' = 1 /\ pass' = 0
    /\ exiting' = TRUE
    /\ Goto(Intr, IF armed THEN "unlink" ELSE "raise")
    /\ UNCHANGED <<inputs, proc, signal, finished, disk, i, moves, phase, early>>

InterruptRaise ==
    /\ At(Intr, "raise")
    /\ proc' = "signal"
    /\ UNCHANGED <<inputs, lock, armed, removal, signal, exiting, finished, disk, pc, i, moves, phase, early>>

Empty == \A f \in Files : oldLoc[f] # "backup" /\ newLoc[f] # "work"

\* remove_work, on whichever thread holds the lock.
RemoveUnlink(t) ==
    /\ At(t, "unlink")
    /\ newLoc' = [newLoc EXCEPT ![Unlinks[u]] = IF @ = "work" THEN "gone" ELSE @]
    /\ IF u = 3 THEN Goto(t, "rmdir") /\ UNCHANGED u ELSE u' = u + 1 /\ UNCHANGED pc
    /\ UNCHANGED <<inputs, lock, armed, pass, process, dir, oldLoc, i, moves, phase, early>>

RemoveRmdir(t) ==
    /\ At(t, "rmdir")
    /\ IF dir /\ ~Empty /\ pass < 3
       THEN u' = 1 /\ pass' = pass + 1 /\ Goto(t, "unlink") /\ UNCHANGED <<lock, dir, phase>>
       ELSE /\ dir' = (dir /\ ~Empty)
            /\ UNCHANGED removal
            /\ CASE t = Intr -> Goto(t, "raise") /\ UNCHANGED <<lock, phase>>
                 [] t = Main /\ phase = "publishing" -> Goto(t, "join") /\ lock' = Free /\ phase' = "done"
                 [] OTHER -> Goto(t, "end") /\ lock' = Free /\ UNCHANGED phase
    /\ UNCHANGED <<inputs, armed, process, oldLoc, newLoc, i, moves, early>>

\* A reader thread reports an error, before main joins it.
OtherExit(o) ==
    /\ At(o, "run")
    /\ UtilExit(o)
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, signal, finished, disk, i, moves, phase>>

ThreadStep(t) ==
    \/ ExitPartial(t) \/ ExitDiscard(t) \/ ExitEnd(t)
    \/ RemoveUnlink(t) \/ RemoveRmdir(t)

------------------------------------------------------------------------------
(* Main. *)

\* run_outputs_stage: mkdtemp, then arm.
MainStage ==
    /\ At(Main, "stage")
    /\ dir' = TRUE /\ armed' = TRUE
    /\ Goto(Main, "start")
    /\ UNCHANGED <<inputs, lock, removal, process, oldLoc, newLoc, i, moves, phase, early>>

\* The interrupt thread at the end of run_outputs_stage, then the reader
\* threads in sliding_window_open.
MainStart ==
    /\ At(Main, "start")
    /\ pc' = [t \in Threads |-> CASE t = Main -> "write" [] t = Intr -> "wait" [] OTHER -> "run"]
    /\ UNCHANGED <<inputs, lock, armed, removal, process, disk, i, moves, phase, early>>

\* window_writer_open creates the BGEN files and the VCF, and
\* window_writer_close the index. Without the directory only MainError is left.
MainCreate ==
    /\ At(Main, "write") /\ (i \in new => dir /\ ~(i = 3 /\ finished))
    /\ newLoc' = IF i \in new THEN [newLoc EXCEPT ![i] = "work"] ELSE newLoc
    /\ IF i = 1 THEN Goto(Main, "close") /\ UNCHANGED i ELSE i' = i - 1 /\ UNCHANGED pc
    /\ UNCHANGED <<inputs, lock, armed, removal, process, dir, oldLoc, moves, phase, early>>

\* bgen_files_complete.
MainClose ==
    /\ At(Main, "close")
    /\ finished' = TRUE
    /\ Goto(Main, "check")
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, signal, exiting, disk, i, moves, phase, early>>

\* run_outputs_publish finds the work file of every output that existed.
MainCheck ==
    /\ At(Main, "check") /\ \A f \in existed \cap new : newLoc[f] = "work"
    /\ Goto(Main, "publish")
    /\ UNCHANGED <<inputs, lock, armed, removal, process, disk, i, moves, phase, early>>

MainError ==
    /\ proc = "running" /\ pc[Main] \in {"start", "write", "close", "check"}
    /\ UtilExit(Main)
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, signal, finished, disk, i, moves, phase>>

\* The lock, then armed and util_exiting. Main stops for good when another
\* thread is ending the process.
MainPublish ==
    /\ At(Main, "publish") /\ lock = Free
    /\ IF armed /\ ~exiting
       THEN lock' = Main /\ phase' = "publishing" /\ i' = 1 /\ Goto(Main, "save")
       ELSE Goto(Main, "stopped") /\ UNCHANGED <<lock, phase, i>>
    /\ UNCHANGED <<inputs, armed, removal, process, disk, moves, early>>

\* replace_all: move each old file aside, then install the new one, except
\* that the new index waits until the end.
MainSave ==
    /\ At(Main, "save") /\ (i \in existed => dir)
    /\ IF i \in existed
       THEN oldLoc' = [oldLoc EXCEPT ![i] = "backup"] /\ saved' = saved \cup {i}
       ELSE UNCHANGED <<oldLoc, saved>>
    /\ IF i = 1 THEN i' = 2 /\ UNCHANGED pc ELSE Goto(Main, "install") /\ UNCHANGED i
    /\ UNCHANGED <<inputs, lock, armed, removal, process, dir, newLoc, installed, stuck, phase, early>>

MainInstall ==
    /\ At(Main, "install") /\ (i \in new => newLoc[i] = "work")
    /\ IF i \in new
       THEN newLoc' = [newLoc EXCEPT ![i] = "dest"] /\ installed' = installed \cup {i}
       ELSE UNCHANGED <<newLoc, installed>>
    /\ IF i = 3 THEN Goto(Main, "index") /\ UNCHANGED i ELSE i' = i + 1 /\ Goto(Main, "save")
    /\ UNCHANGED <<inputs, lock, armed, removal, process, dir, oldLoc, saved, stuck, phase, early>>

MainIndex ==
    /\ At(Main, "index") /\ (1 \in new => newLoc[1] = "work")
    /\ newLoc' = IF 1 \in new THEN [newLoc EXCEPT ![1] = "dest"] ELSE newLoc
    /\ i' = 1 /\ Goto(Main, "drop")
    /\ UNCHANGED <<inputs, lock, armed, removal, process, dir, oldLoc, moves, phase, early>>

MainRenameFails ==
    /\ \/ At(Main, "save") /\ i \in existed
       \/ At(Main, "install") /\ i \in new
       \/ At(Main, "index") /\ 1 \in new
    /\ i' = 3 /\ Goto(Main, "rollback")
    /\ UNCHANGED <<inputs, lock, armed, removal, process, disk, moves, phase, early>>

\* remove_backups, then remove_work.
MainDrop ==
    /\ At(Main, "drop")
    /\ oldLoc' = IF i \in saved THEN [oldLoc EXCEPT ![i] = "gone"] ELSE oldLoc
    /\ IF i = 3
       THEN armed' = FALSE /\ u' = 1 /\ pass' = 0 /\ Goto(Main, "unlink") /\ UNCHANGED i
       ELSE i' = i + 1 /\ UNCHANGED <<armed, removal, pc>>
    /\ UNCHANGED <<inputs, lock, process, dir, newLoc, moves, phase, early>>

\* replace_all's rollback, from the last output back. It keeps the work files
\* when an old file stayed in its backup.
MainRestore ==
    /\ At(Main, "rollback")
    /\ \/ /\ oldLoc' = IF i \in saved THEN [oldLoc EXCEPT ![i] = "dest"] ELSE oldLoc
          /\ newLoc' = [newLoc EXCEPT ![i] = IF @ = "dest" THEN "gone" ELSE @]
          /\ UNCHANGED stuck
       \/ /\ i \in saved \cup installed
          /\ stuck' = stuck \cup {i}
          /\ UNCHANGED <<oldLoc, newLoc>>
    /\ IF i = 1
       THEN /\ armed' = (stuck' \cap saved = {})
            /\ lock' = Free /\ phase' = "failed" /\ Goto(Main, "failed") /\ UNCHANGED i
       ELSE i' = i - 1 /\ UNCHANGED <<armed, lock, phase, pc>>
    /\ UNCHANGED <<inputs, removal, process, dir, saved, installed, early>>

\* run_outputs_publish reports the failed rename.
MainFailed ==
    /\ At(Main, "failed")
    /\ UtilExit(Main)
    /\ UNCHANGED <<inputs, lock, armed, removal, proc, signal, finished, disk, i, moves, phase>>

\* sliding_window_close joins the reader threads, and main returns.
MainJoin ==
    /\ At(Main, "join") /\ \A o \in Others : pc[o] = "run"
    /\ pc' = [t \in Threads |-> CASE t = Main -> "partial" [] t = Intr -> pc[t] [] OTHER -> "joined"]
    /\ UNCHANGED <<inputs, lock, armed, removal, process, disk, i, moves, phase, early>>

MainStep ==
    \/ MainStage \/ MainStart \/ MainCreate \/ MainClose \/ MainCheck \/ MainError
    \/ MainPublish \/ MainSave \/ MainInstall \/ MainIndex \/ MainRenameFails
    \/ MainDrop \/ MainRestore \/ MainFailed \/ MainJoin

\* The process ended: not a deadlock.
Done == proc # "running" /\ UNCHANGED vars

Next ==
    \/ MainStep
    \/ \E t \in Threads : ThreadStep(t)
    \/ InterruptTake \/ InterruptRaise
    \/ SignalArrives
    \/ \E o \in Others : OtherExit(o)
    \/ Done

Spec ==
    /\ Init /\ [][Next]_vars
    /\ WF_vars(MainStep)
    /\ \A t \in Threads : WF_vars(ThreadStep(t))
    /\ WF_vars(InterruptTake \/ InterruptRaise)

------------------------------------------------------------------------------
(* Checks. *)

TypeOK ==
    /\ existed \subseteq Files /\ new \subseteq Files
    /\ lock \in Threads \cup {Free}
    /\ {armed, signal, exiting, finished, dir, early} \subseteq BOOLEAN
    /\ u \in 1..3 /\ pass \in 0..3 /\ i \in Files
    /\ proc \in {"running", "exit0", "exit1", "signal"}
    /\ oldLoc \in [Files -> {"absent", "dest", "backup", "gone"}]
    /\ newLoc \in [Files -> {"none", "work", "dest", "gone"}]
    /\ pc \in [Threads -> {"none", "stage", "start", "write", "close", "check", "publish", "stopped",
                           "save", "install", "index", "drop", "rollback", "failed", "join",
                           "run", "joined", "paused", "partial", "discard", "end",
                           "wait", "raise", "unlink", "rmdir"}]
    /\ saved \subseteq existed /\ installed \subseteq new /\ stuck \subseteq saved \cup installed
    /\ phase \in {"before", "publishing", "done", "failed"}

Ended == proc # "running"
OldInPlace == /\ \A f \in Files : oldLoc[f] = IF f \in existed THEN "dest" ELSE "absent"
              /\ \A f \in Files : newLoc[f] # "dest"

\* Every step that publishes or removes a file runs under the lock.
Exclusive ==
    \A t \in Threads :
        pc[t] \in {"save", "install", "index", "drop", "rollback", "unlink", "rmdir", "raise"} => lock = t

\* docs/usage.md: an error or a signal before publication removes the private
\* directory and leaves the old files in place. An error that another thread
\* reported before publication started stops it.
EndBeforePublication == Ended /\ (phase = "before" \/ early) => ~dir /\ OldInPlace

\* docs/usage.md: a signal or an error on another thread waits for a
\* publication that has started.
PublicationFinishes == Ended => phase # "publishing"

SuccessPublishes ==
    Ended /\ phase = "done" => /\ ~dir
                               /\ \A f \in new : newLoc[f] = "dest"
                               /\ \A f \in Files : oldLoc[f] \in {"absent", "gone"}

\* docs/usage.md: "If a rename fails it attempts to restore the old files."
RollbackRestores == Ended /\ phase = "failed" /\ stuck = {} => ~dir /\ OldInPlace

\* docs/usage.md: a failed restoration keeps the backup, and the new file it
\* had not installed beside it.
FailedRestorationKeeps ==
    Ended => \A f \in stuck \cap saved :
                 oldLoc[f] = "backup" /\ (f \in new => newLoc[f] \in {"work", "dest"})

Terminates == <>Ended

\* States the checks depend on, which some run must reach.
SignalBeforeThread == signal /\ pc[Intr] = "none"
SignalWaitsForPublication == signal /\ pc[Intr] = "wait" /\ phase = "publishing"
ExitWaitsForPublication == phase = "publishing" /\ \E o \in Others : pc[o] = "discard"
RemoveRetries == pass > 0
PublishFindsExiting == pc[Main] = "stopped" /\ armed
PublishFindsRemoved == pc[Main] = "stopped" /\ ~armed
RollbackKeepsBackup == phase = "failed" /\ stuck \cap saved # {}
RollbackStaysArmed == phase = "failed" /\ armed
SignalAfterPublication == proc = "signal" /\ phase = "done"
\* The output is complete, and main returned before await_interrupt got the lock.
ExitBeforeSignal == proc = "exit0" /\ signal
CleanExit == proc = "exit0"
=============================================================================
