---------------------------- MODULE OutputCleanup ----------------------------
(* Who publishes the staged output files of src/main/run_outputs.c, and who
   removes them and a partial BGEN group, when the run can end at any point.

   A rerun stages: it writes to a private directory and then publishes. Any
   other run writes in place: at a fresh prefix, or over a link, a pipe or a
   file it cannot stage. An early end then removes only its BGEN files, each
   one only once its old contents are gone, and none after
   run_outputs_complete_bgen.

   cleanup.lock covers cleanup.armed, the BGEN entries of cleanup.work and
   every step that publishes or removes a file. Three parties take it:
   - main, in run_outputs_publish, for replace_all and remove_backups, in
     create_bgen, to create a BGEN file in place and record it, in
     truncate_bgen, to empty one that existed and record it, and in
     run_outputs_complete_bgen. truncate_bgen also runs on a file that
     create_bgen made, which changes nothing and is not modelled;
   - exit() on any thread, in discard_work;
   - the interrupt thread, in await_interrupt. It takes SIGHUP, SIGINT or
     SIGTERM with sigwait, removes the files and keeps the lock until the
     process ends. hold_interrupts blocks these signals before mkdtemp, on main
     and so on every later thread, and one that arrives before the interrupt
     thread starts waits for it.

   Main creates the staged files without the lock (open_fd, and vcf_index_write
   for the index), so a file can appear after remove_work unlinked its path.
   remove_work then makes another pass.

   Also modelled: util_exit's exiting flag (src/blbutil/utilities.c), whose
   first caller runs exit(1) and whose later callers pause; and
   sliding_window_close, which joins the reader threads after publication.

   Init chooses whether the run stages, which outputs existed, whether there is
   BGEN output and whether main writes an index. A run in place without BGEN
   output has nothing to remove, and run_outputs_stage returns before it holds
   the interrupts. Every run lets main fail at any step before
   publication, any rename and any rollback step fail, each reader thread in
   Others call util_exit, and one signal arrive, all at any time.

   Steps. Taking the lock and reading what it covers is one step, and so is
   the last step under the lock and its release. Each unlink, rename and rmdir
   is a step of its own. rmdir succeeds only on an empty directory.

   Fairness: weak fairness on main and on every step a thread takes once it
   started to exit or took a signal. The signal and an error on another thread
   have none.

   Not modelled: another process that uses the prefix; a run that stages some
   outputs and writes others in place; a VCF or an index that an in-place run
   writes over; what the open of a pipe waits for; a backup that
   remove_backups cannot unlink; an error after publication on main; a second
   signal, which stays blocked until await_interrupt has removed the files; and
   PID 1, on which the default action has no effect and await_interrupt calls
   _exit. The .bgen and the .info are one output, since
   bgen_writer_open creates both. *)
EXTENDS Naturals

CONSTANT Others

Main == "main"
Intr == "interrupt"
Threads == {Main, Intr} \cup Others
Files == 1..4   \* the index, the VCF, the .bgen with the .info, and the .sample, in replace_all's order
Bgen == {3, 4}
Free == "free"

ASSUME Main \notin Others /\ Intr \notin Others

\* remove_work's order.
Unlinks == <<2, 3, 4, 1>>
\* Main's order: bgen_writer_open, run_outputs_open_vcf, vcf_index_write, write_sample_file.
Creates == <<3, 2, 1, 4>>

VARIABLES
    staged,     \* a rerun that stages; otherwise the run writes in place
    existed,    \* the outputs that existed before the run
    new,        \* the outputs this run writes
    lock,       \* cleanup.lock's holder, or Free
    armed,      \* cleanup.armed
    recorded,   \* the files written in place that cleanup.work holds
    complete,   \* run_outputs_complete_bgen ran before any removal
    u,          \* remove_work's next position in Unlinks
    pass,       \* remove_work's completed passes
    proc,       \* "running", or how the process ended: "exit0", "exit1" or "signal"
    signal,     \* a signal has arrived, and stays blocked until await_interrupt takes it
    exiting,    \* util_exit's exiting flag, which await_interrupt sets too
    dir,        \* the private directory exists
    oldLoc,     \* per output, the old file: "absent", "dest", "backup", "truncated" or "gone"
    newLoc,     \* per output, the new file: "none", "work", "dest" or "gone"
    pc,         \* per thread
    i,          \* main's loop index
    saved,      \* replace_all's saved[]
    installed,  \* replace_all's installed[]
    stuck,      \* the outputs whose rollback step failed
    phase,      \* "before", "publishing", "done" or "failed" (rolled back)
    early       \* a thread called util_exit before publication started

inputs == <<staged, existed, new>>
group == <<recorded, complete>>
removal == <<u, pass>>
process == <<proc, signal, exiting>>
disk == <<dir, oldLoc, newLoc>>
moves == <<saved, installed, stuck>>
vars == <<inputs, lock, armed, group, removal, process, disk, pc, i, moves, phase, early>>

Init ==
    /\ staged \in BOOLEAN
    /\ new \in {{2}, {1, 2}, {2, 3, 4}, {1, 2, 3, 4}}
    \* Only an old VCF or BGEN file makes run_outputs_stage stage the run.
    /\ existed \in IF staged THEN {e \in SUBSET Files : e \ {1} # {} /\ e \cap Bgen \subseteq new} ELSE SUBSET Bgen
    /\ staged \/ Bgen \subseteq new
    /\ lock = Free /\ armed = FALSE /\ recorded = {} /\ complete = FALSE
    /\ u = 1 /\ pass = 0
    /\ proc = "running" /\ signal = FALSE /\ exiting = FALSE
    /\ dir = FALSE
    /\ oldLoc = [f \in Files |-> IF f \in existed THEN "dest" ELSE "absent"]
    /\ newLoc = [f \in Files |-> "none"]
    /\ pc = [t \in Threads |-> IF t = Main THEN "stage" ELSE "none"]
    /\ i = 1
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
    /\ Goto(t, IF exiting THEN "paused" ELSE "discard")

\* discard_work.
ExitDiscard(t) ==
    /\ At(t, "discard") /\ lock = Free
    /\ IF armed
       THEN lock' = t /\ armed' = FALSE /\ u' = 1 /\ pass' = 0 /\ Goto(t, "unlink")
       ELSE UNCHANGED <<lock, armed, removal>> /\ Goto(t, "end")
    /\ UNCHANGED <<inputs, group, process, disk, i, moves, phase, early>>

\* Only main's return after publication ends with status 0.
ExitEnd(t) ==
    /\ At(t, "end")
    /\ proc' = IF t = Main /\ phase = "done" THEN "exit0" ELSE "exit1"
    /\ UNCHANGED <<inputs, group, lock, armed, removal, signal, exiting, disk, pc, i, moves, phase, early>>

SignalArrives ==
    /\ proc = "running" /\ ~signal /\ signal' = TRUE
    /\ UNCHANGED <<inputs, group, lock, armed, removal, proc, exiting, disk, pc, i, moves, phase, early>>

\* await_interrupt.
InterruptTake ==
    /\ At(Intr, "wait") /\ signal /\ lock = Free
    /\ lock' = Intr /\ armed' = FALSE
    /\ u' = 1 /\ pass' = 0
    /\ exiting' = TRUE
    /\ Goto(Intr, IF armed THEN "unlink" ELSE "raise")
    /\ UNCHANGED <<inputs, group, proc, signal, disk, i, moves, phase, early>>

InterruptRaise ==
    /\ At(Intr, "raise")
    /\ proc' = "signal"
    /\ UNCHANGED <<inputs, group, lock, armed, removal, signal, exiting, disk, pc, i, moves, phase, early>>

Empty == \A f \in Files : oldLoc[f] # "backup" /\ newLoc[f] # "work"

\* remove_work, on whichever thread holds the lock.
RemoveUnlink(t) ==
    /\ At(t, "unlink")
    /\ newLoc' = [newLoc EXCEPT ![Unlinks[u]] = IF @ = "work" \/ Unlinks[u] \in recorded THEN "gone" ELSE @]
    /\ oldLoc' = [oldLoc EXCEPT ![Unlinks[u]] = IF @ = "dest" /\ Unlinks[u] \in recorded THEN "gone" ELSE @]
    /\ IF u = 4 THEN Goto(t, "rmdir") /\ UNCHANGED u ELSE u' = u + 1 /\ UNCHANGED pc
    /\ UNCHANGED <<inputs, group, lock, armed, pass, process, dir, i, moves, phase, early>>

RemoveRmdir(t) ==
    /\ At(t, "rmdir")
    /\ IF dir /\ ~Empty /\ pass < 4
       THEN u' = 1 /\ pass' = pass + 1 /\ Goto(t, "unlink") /\ UNCHANGED <<lock, dir, phase>>
       ELSE /\ dir' = (dir /\ ~Empty)
            /\ UNCHANGED removal
            /\ CASE t = Intr -> Goto(t, "raise") /\ UNCHANGED <<lock, phase>>
                 [] t = Main /\ phase = "publishing" -> Goto(t, "join") /\ lock' = Free /\ phase' = "done"
                 [] OTHER -> Goto(t, "end") /\ lock' = Free /\ UNCHANGED phase
    /\ UNCHANGED <<inputs, group, armed, process, oldLoc, newLoc, i, moves, early>>

\* A reader thread reports an error, before main joins it.
OtherExit(o) ==
    /\ At(o, "run")
    /\ UtilExit(o)
    /\ UNCHANGED <<inputs, group, lock, armed, removal, proc, signal, disk, i, moves, phase>>

ThreadStep(t) ==
    \/ ExitDiscard(t) \/ ExitEnd(t)
    \/ RemoveUnlink(t) \/ RemoveRmdir(t)

------------------------------------------------------------------------------
(* Main. *)

\* run_outputs_stage: arm, then mkdtemp for a rerun.
MainStage ==
    /\ At(Main, "stage")
    /\ dir' = staged /\ armed' = TRUE
    /\ Goto(Main, "start")
    /\ UNCHANGED <<inputs, group, lock, removal, process, oldLoc, newLoc, i, moves, phase, early>>

\* The interrupt thread at the end of run_outputs_stage, then the reader
\* threads in sliding_window_open.
MainStart ==
    /\ At(Main, "start")
    /\ pc' = [t \in Threads |-> CASE t = Main -> "write" [] t = Intr -> "wait" [] OTHER -> "run"]
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, i, moves, phase, early>>

\* A staged file needs the directory. create_bgen makes and records a BGEN file
\* in place under the lock, unless the cleanup ran. A refused open leaves only
\* MainError.
MayCreate(f) ==
    CASE staged -> dir
      [] ~staged /\ f \in Bgen -> lock = Free /\ armed
      [] OTHER -> TRUE

\* A BGEN file that existed and is written in place.
OverOld(f) == ~staged /\ f \in existed

MainCreate ==
    /\ At(Main, "write") /\ ~OverOld(Creates[i])
    /\ LET f == Creates[i]
       IN  IF f \in new
           THEN /\ MayCreate(f)
                /\ newLoc' = [newLoc EXCEPT ![f] = IF staged THEN "work" ELSE "dest"]
                /\ recorded' = IF staged THEN recorded ELSE recorded \cup ({f} \cap Bgen)
           ELSE UNCHANGED <<newLoc, recorded>>
    /\ IF i = 4 THEN Goto(Main, "close") /\ UNCHANGED i ELSE i' = i + 1 /\ UNCHANGED pc
    /\ UNCHANGED <<inputs, lock, armed, complete, removal, process, dir, oldLoc, moves, phase, early>>

\* open_fd on a file that existed, without the lock, since it can be a pipe.
MainOpen ==
    /\ At(Main, "write") /\ OverOld(Creates[i])
    /\ Goto(Main, "opened")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, i, moves, phase, early>>

\* truncate_bgen. When it fails, only MainError is left.
MainTruncate ==
    /\ At(Main, "opened") /\ lock = Free /\ armed
    /\ oldLoc' = [oldLoc EXCEPT ![Creates[i]] = "truncated"]
    /\ newLoc' = [newLoc EXCEPT ![Creates[i]] = "dest"]
    /\ recorded' = recorded \cup {Creates[i]}
    /\ IF i = 4 THEN Goto(Main, "close") /\ UNCHANGED i ELSE i' = i + 1 /\ Goto(Main, "write")
    /\ UNCHANGED <<inputs, lock, armed, complete, removal, process, dir, moves, phase, early>>

\* run_outputs_complete_bgen.
MainClose ==
    /\ At(Main, "close") /\ lock = Free
    /\ complete' = armed
    /\ recorded' = {}
    /\ Goto(Main, "check")
    /\ UNCHANGED <<inputs, lock, armed, removal, process, disk, i, moves, phase, early>>

\* run_outputs_publish finds the work file of every output that existed.
MainCheck ==
    /\ At(Main, "check") /\ (staged => \A f \in existed \cap new : newLoc[f] = "work")
    /\ Goto(Main, "publish")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, i, moves, phase, early>>

MainError ==
    /\ proc = "running" /\ pc[Main] \in {"start", "write", "opened", "close", "check"}
    /\ UtilExit(Main)
    /\ UNCHANGED <<inputs, group, lock, armed, removal, proc, signal, disk, i, moves, phase>>

\* run_outputs_publish returns at once when nothing is staged.
MainSkipPublish ==
    /\ At(Main, "publish") /\ ~staged
    /\ Goto(Main, "join")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, i, moves, phase, early>>

\* The lock, then armed and util_exiting. Main stops for good when another
\* thread is ending the process.
MainPublish ==
    /\ At(Main, "publish") /\ staged /\ lock = Free
    /\ IF armed /\ ~exiting
       THEN lock' = Main /\ phase' = "publishing" /\ i' = 1 /\ Goto(Main, "save")
       ELSE Goto(Main, "stopped") /\ UNCHANGED <<lock, phase, i>>
    /\ UNCHANGED <<inputs, group, armed, removal, process, disk, moves, early>>

\* replace_all: move each old file aside, then install the new one, except
\* that the new index waits until the end.
MainSave ==
    /\ At(Main, "save") /\ (i \in existed => dir)
    /\ IF i \in existed
       THEN oldLoc' = [oldLoc EXCEPT ![i] = "backup"] /\ saved' = saved \cup {i}
       ELSE UNCHANGED <<oldLoc, saved>>
    /\ IF i = 1 THEN i' = 2 /\ UNCHANGED pc ELSE Goto(Main, "install") /\ UNCHANGED i
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, dir, newLoc, installed, stuck, phase, early>>

MainInstall ==
    /\ At(Main, "install") /\ (i \in new => newLoc[i] = "work")
    /\ IF i \in new
       THEN newLoc' = [newLoc EXCEPT ![i] = "dest"] /\ installed' = installed \cup {i}
       ELSE UNCHANGED <<newLoc, installed>>
    /\ IF i = 4 THEN Goto(Main, "index") /\ UNCHANGED i ELSE i' = i + 1 /\ Goto(Main, "save")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, dir, oldLoc, saved, stuck, phase, early>>

MainIndex ==
    /\ At(Main, "index") /\ (1 \in new => newLoc[1] = "work")
    /\ newLoc' = IF 1 \in new THEN [newLoc EXCEPT ![1] = "dest"] ELSE newLoc
    /\ i' = 1 /\ Goto(Main, "drop")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, dir, oldLoc, moves, phase, early>>

MainRenameFails ==
    /\ \/ At(Main, "save") /\ i \in existed
       \/ At(Main, "install") /\ i \in new
       \/ At(Main, "index") /\ 1 \in new
    /\ i' = 4 /\ Goto(Main, "rollback")
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, moves, phase, early>>

\* remove_backups, then remove_work.
MainDrop ==
    /\ At(Main, "drop")
    /\ oldLoc' = IF i \in saved THEN [oldLoc EXCEPT ![i] = "gone"] ELSE oldLoc
    /\ IF i = 4
       THEN armed' = FALSE /\ u' = 1 /\ pass' = 0 /\ Goto(Main, "unlink") /\ UNCHANGED i
       ELSE i' = i + 1 /\ UNCHANGED <<armed, removal, pc>>
    /\ UNCHANGED <<inputs, group, lock, process, dir, newLoc, moves, phase, early>>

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
    /\ UNCHANGED <<inputs, group, removal, process, dir, saved, installed, early>>

\* run_outputs_publish reports the failed rename.
MainFailed ==
    /\ At(Main, "failed")
    /\ UtilExit(Main)
    /\ UNCHANGED <<inputs, group, lock, armed, removal, proc, signal, disk, i, moves, phase>>

\* sliding_window_close joins the reader threads, and main returns.
MainJoin ==
    /\ At(Main, "join") /\ \A o \in Others : pc[o] = "run"
    /\ pc' = [t \in Threads |-> CASE t = Main -> "discard" [] t = Intr -> pc[t] [] OTHER -> "joined"]
    /\ phase' = "done"
    /\ UNCHANGED <<inputs, group, lock, armed, removal, process, disk, i, moves, early>>

MainStep ==
    \/ MainStage \/ MainStart \/ MainCreate \/ MainOpen \/ MainTruncate \/ MainClose
    \/ MainCheck \/ MainError
    \/ MainSkipPublish \/ MainPublish \/ MainSave \/ MainInstall \/ MainIndex \/ MainRenameFails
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
    /\ {staged, armed, complete, signal, exiting, dir, early} \subseteq BOOLEAN
    /\ recorded \subseteq Bgen
    /\ u \in 1..4 /\ pass \in 0..4 /\ i \in Files
    /\ proc \in {"running", "exit0", "exit1", "signal"}
    /\ oldLoc \in [Files -> {"absent", "dest", "backup", "truncated", "gone"}]
    /\ newLoc \in [Files -> {"none", "work", "dest", "gone"}]
    /\ pc \in [Threads -> {"none", "stage", "start", "write", "opened", "close", "check", "publish", "stopped",
                           "save", "install", "index", "drop", "rollback", "failed", "join",
                           "run", "joined", "paused", "discard", "end",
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
EndBeforePublication == staged /\ Ended /\ (phase = "before" \/ early) => ~dir /\ OldInPlace

\* docs/usage.md: a run that writes in place and ends before the BGEN files are
\* complete removes them, complete ones stay, and a partial VCF stays.
PartialBgenRemoved == ~staged /\ Ended /\ ~complete => \A f \in Bgen : newLoc[f] # "dest"
CompleteBgenStays == ~staged /\ Ended /\ complete => \A f \in Bgen : newLoc[f] = "dest"
FreshVcfStays == ~staged => newLoc[2] # "gone"

\* docs/usage.md: it never removes a file that still has its old contents.
OldBgenStays == ~staged => \A f \in existed : oldLoc[f] # "gone"

\* docs/usage.md: a signal or an error on another thread waits for a
\* publication that has started.
PublicationFinishes == Ended => phase # "publishing"

SuccessPublishes ==
    Ended /\ phase = "done" => /\ ~dir
                               /\ \A f \in new : newLoc[f] = "dest"
                               /\ \A f \in Files : oldLoc[f] \in {"absent", IF staged THEN "gone" ELSE "truncated"}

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
SignalAfterPublication == staged /\ proc = "signal" /\ phase = "done"
InterruptRemovesBgen == proc = "signal" /\ newLoc[3] = "gone" /\ ~staged
InterruptKeepsCompleteBgen == proc = "signal" /\ complete /\ ~staged
InterruptKeepsOldBgen == proc = "signal" /\ pc[Main] = "opened" /\ oldLoc[3] = "dest"
InterruptRemovesTruncatedBgen == proc = "signal" /\ oldLoc[3] = "truncated" /\ newLoc[3] = "gone"
\* A removal already ran when main reaches truncate_bgen.
TruncateRefused == pc[Main] = "opened" /\ lock = Free /\ ~armed
\* The .sample waits for the interrupt thread, or exit() already removed the other two.
SampleWaitsForInterrupt == ~staged /\ pc[Main] = "write" /\ i = 4 /\ lock = Intr
SampleRefused == ~staged /\ pc[Main] = "write" /\ i = 4 /\ lock = Free /\ ~armed
\* The output is complete, and main returned before await_interrupt got the lock.
ExitBeforeSignal == staged /\ proc = "exit0" /\ signal
CleanExit == staged /\ proc = "exit0"
FreshCleanExit == ~staged /\ proc = "exit0"
=============================================================================
