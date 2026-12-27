# Working together

Find the [current work](roadmap.md) and the [goals](../AGENTS.md). Search for
a previous attempt by workload, method or symptom. Read only what helps you
make the next decision. When collaborating, agree on the question and
where changes need to meet. Let the people doing the work choose the methods
and divide the effort. Leave room for another approach.
Use [focused checks](../tools/testing.md) as you iterate. Rebuild after
changing compiler, flags or build rules. See [continuous integration](ci.md)
for shared checks and their limits.

## What would change your mind?

Can we replace a block with a smaller one that draws exactly the same
current from its supply? If we care about an internal detector, look at
[these two passive networks](../lab/observability/README.md). They draw
the same current for every drive. With a 1 V step only one trips the
detector. Two distinct test loads at the hidden node resolve the DC
ambiguity under the stated assumptions. That tells the next engineer which
measurements to collect before attempting a million-device reduction.

- **Try to break the premise cheaply.** Name the decision, the baseline and
  an observation that would kill the idea. Ask someone else to derive an
  answer or surprise you with a circuit. Working alone? Write down the
  expected result before looking at the solver output.
- **Find out how far the result travels.** Change the topology, model,
  initial condition or requested measurement. Save the first failure. If the
  method works only on a subset, can you recognize that subset cheaply and
  safely? Who pays the cost of checking it on every other circuit?
- **Share the part worth keeping.** An issue can carry an unexpected result
  that still needs explaining. A pull request can contribute a minimal
  failing example with an independent calculation, a useful bound, a
  reproducible negative result or a working improvement. Explain exactly
  which assumption failed and what might rescue the idea.

## Where does it belong?

Use `lab/` for an isolated experiment and `bench/` for a repeatable comparison.
Keep a short explanation with the files. Link back from the relevant
[engineering question](evidence.md) or [research page](research/README.md).
A dead end may need only the two input decks and a derivation. Keep working
examples in `examples/` and regression checks in `tests/`.

For a promising shortcut, follow one request through the [core](core.md).
Once the method can check its assumptions and preserve the requested
measurements, try it in `src/` with the actual CLI and host script.
Show both an eligible case and a near miss. Verify that the latter still
gets a correct answer or a clear diagnostic. A method can decline before it
takes over. Preserve a real failure after it accepts the problem.

Before making it the default, compare against the previous behavior on
fresh inputs at matched error. Count dispatch, retries and fallback in the
[whole script](experiments.md). Exercise the interaction most likely to
fail, such as a second request after a rejected step. A lab result only
describes that experiment.

## Parallel Git work

Git uses one staging area per [worktree](https://git-scm.com/docs/git-worktree).
Even agents editing different files can collide or commit each other's
staged changes in a shared checkout. Give each concurrent writer a unique
branch and directory. Read-only reviewers can share.

For example, from the integration checkout, give one writer a committed base.
Use a distinct name for each assignment.

```sh
git worktree list
git worktree add -b work/rc-17 ../mirch-rc-17 HEAD
git -C ../mirch-rc-17 --no-optional-locks status -sb
```

Start the writer in that directory and verify the branch. The new worktree
excludes uncommitted edits. Stage explicit paths, inspect `git diff --cached`,
commit frequently and hand back the commit ID and checks. One integrator
combines changes in the target checkout. Once integrated and clean, retire
the example with `git worktree remove ../mirch-rc-17` from the original checkout.

If separate directories are unavailable, divide file ownership and let one
agent handle all staging, commits and branch changes in the shared checkout.
Use `git --no-optional-locks status --short` for background checks.

### If Git reports index.lock

1. Pause writes in that checkout. Locate its lock with
   `git rev-parse --git-path index.lock`. Check with the writer, including
   any editor, hook or signing prompt. Give an active operation time to finish.
2. Inspect status, `git diff --cached` and the latest commit before retrying
   the interrupted step. Another writer may already have changed the index.
3. If ownership is unclear, leave the lock and edits intact. Continue from a
   known commit in a fresh worktree. Reconcile outstanding edits with their
   owner. Only after confirming the original process exited and all writers
   are paused may the checkout owner set aside a confirmed orphaned lock
   for recovery. Age alone proves nothing. Never remove the index itself.

## When two workloads need different things

Suppose reusing setup cuts a fixed-topology sizing sweep from 10 s to 6 s
but raises a topology-changing sweep from 10 s to 11 s. At equal error,
one sizing sweep saves as much time as four edit sweeps lose. The two
engineers can measure the actual mix and ask a reviewer to insert a topology
edit between identical parameter updates. Compare each result with a fresh
run. Stale answers disqualify that optimization. If the mix is unknown, report
both costs and consider a cheaper way to detect changes.

## Independent review

Consider a contribution that changes the solver and the tests. Decide what
you expect using the original inputs and a trusted verifier. Inspect changes
to budgets, omitted cases and failure handling separately. If a criterion
was wrong, show why and preserve results under both criteria where possible.
After tuning on a surprise case, keep it as a regression and seek a new one.

Treat outside patches, build files, tests and native modules as untrusted
code. Inspect the diff first. For manual review use a disposable cloud VM
without credentials, private data, privileged mounts or access to private
services. Limit network access, runtime and output. A second Git worktree
shares the same machine and provides no security boundary.

For a numerical check, pin the base and candidate commits. Build the
candidate inside the VM. From a separate read-only copy of the trusted
base, point the [verifier](../bench/verify/README.md) at the candidate.
Set `candidate` to the absolute path of its `out/mirch` executable.

```sh
python3 bench/verify/audit.py falsify --candidate "$candidate" --show
```

Check which cases ran and which were skipped. Try the smallest relevant
circuit on both versions. The verifier runs candidate code in the VM.
Treat its report as untrusted too. Recheck the actual revision being
integrated if the patch or base changes. See the [security policy](../SECURITY.md)
for reporting concerns.

## Give discoveries a lasting credit

When you combine two patches, keep both sources in the note beside the
experiment. A review that ruled out an unsafe shortcut deserves credit
even if none of its code landed. Ask which public name or handle to use.
A closing comment can be as simple as this.

> The original report found the missed edge. The independent replay
> narrowed it to one capacitor. We kept that circuit in the regression
> suite. The faster path is still open for circuits without that coupling.

Link each contribution where you describe it. If someone would prefer to
stay anonymous, honor that. When a patch supersedes another, link the
earlier evidence in the surviving PR and explain what carried over.

## Leave a short trail

Document a consequential decision where the next contributor will look.
Include the invariant, what changed, why and what evidence would reverse it.
Keep hypotheses distinct from derivations, citations and measured outcomes.
For [experiments](experiments.md), record the measured revision, local
changes, settings, input or generator with seed, reference and replay command.
Try it from a clean checkout. If a revision is unavailable there, identify
the gap and give a public replay when possible. Keep the original result
distinct from the rerun. A matching file alone cannot establish that two
builds were identical. See [historical examples](history.md).

Update status when others depend on it. A useful handoff says what works,
where it lives, what remains uncertain and which decision is open. Credit
the people who supplied the circuit, broke the idea or reproduced it. Run
`python3 tools/guide.py check` to catch missing links and topics.

Periodically have a fresh contributor try the README, locate a claim and
reproduce it. Judge the experience against the project values. Fix recurring
friction directly, whether that means fewer instructions, a better diagnostic
or a selective test that runs in seconds.
