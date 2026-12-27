# PBQP spill repair

The default allocator is unchanged. For an assertion-enabled X86 backend,
run from a fresh directory per variant with the IR copied to kernel.ll.

```sh
llc -O3 -mcpu=haswell -relocation-model=pic -enable-new-pm=false \
    -regalloc=pbqp -verify-machineinstrs -pbqp-dump-graphs \
    -pbqp-repair=2 -pbqp-report kernel.ll -o kernel.s 2>rounds.log
```

A positive move cap reconsiders spilled vertices in their graph order
once after native backpropagation. One permits a direct free register,
two also permits moving a blocker and larger values permit multiple
direct blockers. Each tentative change keeps the center fixed, tests
both orientations of the original matrices and updates blockers in edge
order. Later choices see earlier moves. Revert all tentative writes,
then commit the feasible alternative with the largest positive unary
gain. No new spill is allowed. A failed greedy move is inconclusive.

A pooled snapshot preserves costs across the destructive native solve.
The postpass skips soft edges, noncontiguous vertex IDs and invalid
starting assignments. Every accepted change strictly decreases the
sum of unary costs in double arithmetic on supported graphs. This is
a local heuristic. Another round can have different vertices and costs.

With `-pbqp-report`, each line starts with `PBQP-ROUND`, then round
index, snapshot ns, native solve ns, repair ns, supported cost structure
(0/1), distinct matrix pointers, alternatives tried, rescues, total
vertices written in accepted changes, `before` and the initial option
indices, `after` and the final indices, both in graph order. Option
zero is a spill. A zero cap disables rescues. Phase counters omit
printing, object destruction and mapping to registers. Run again without
reporting and dumps for compiler timings. The graph text has rounded
entries. Check feasibility and compare candidates within the same round.
