---------------------------- MODULE OutputPublish ----------------------------
\* run_outputs_publish on ordinary files. Entry 1 is the index, 2 the VCF,
\* then BGEN, INFO and sample. A save or install can fail at any point.
\* Assume exclusive use of the prefix and successful rollback operations.
\* Source read at f87f6af.
EXTENDS Naturals
CONSTANT N
Files == 1..N

VARIABLES prior, wantIndex, old, saved, installed, pc, i
vars == <<prior, wantIndex, old, saved, installed, pc, i>>
target == IF wantIndex THEN Files ELSE Files \ {1}
finished == pc \in {"done", "aborted"}

Init ==
    /\ prior \in SUBSET Files
    /\ 1 \in prior => 2 \in prior
    /\ wantIndex \in BOOLEAN
    /\ old = prior
    /\ saved = {} /\ installed = {}
    /\ pc = "save" /\ i = 1

Save ==
    /\ pc = "save"
    /\ saved' = saved \cup (old \cap {i})
    /\ old' = old \ {i}
    /\ pc' = IF i = 1 THEN "save" ELSE "install"
    /\ i' = IF i = 1 THEN 2 ELSE i
    /\ UNCHANGED installed

Install ==
    /\ pc = "install"
    /\ installed' = installed \cup {i}
    /\ pc' = IF i = N THEN "index" ELSE "save"
    /\ i' = IF i = N THEN 1 ELSE i + 1
    /\ UNCHANGED <<old, saved>>

Publish ==
    /\ pc = "index"
    /\ installed' = IF wantIndex THEN installed \cup {1} ELSE installed
    /\ saved' = {}
    /\ pc' = "done"
    /\ UNCHANGED <<old, i>>

Fail ==
    /\ pc \in {"save", "install", "index"}
    /\ pc' = "restore" /\ i' = N
    /\ UNCHANGED <<old, saved, installed>>

Restore ==
    /\ pc = "restore"
    /\ old' = old \cup (saved \cap {i})
    /\ saved' = saved \ {i}
    /\ installed' = installed \ {i}
    /\ pc' = IF i = 1 THEN "aborted" ELSE "restore"
    /\ i' = IF i = 1 THEN 1 ELSE i - 1

Next ==
    /\ UNCHANGED <<prior, wantIndex>>
    /\ (Save \/ Install \/ Publish \/ Fail \/ Restore \/ (finished /\ UNCHANGED vars))

Spec == Init /\ [][Next]_vars /\ WF_vars(Next)

TypeOK ==
    /\ i \in Files
    /\ old \cap installed = {}
    /\ old \cap saved = {}
    /\ installed \subseteq target

IndexMatches ==
    /\ 1 \in old => 2 \in old
    /\ 1 \in installed => 2 \in installed

Recoverable == pc # "done" => old \cup saved = prior
FinalNames ==
    /\ finished => saved = {}
    /\ pc = "done" => (installed = target /\ old = {})
    /\ pc = "aborted" => (old = prior /\ installed = {})

Terminates == <>finished
=============================================================================
