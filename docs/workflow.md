# Working together

[Contributing](../CONTRIBUTING.md) covers issues and pull requests.
Use [parallel Git work](#parallel-git-work) for concurrent edits and
[independent review](#independent-review) before running outside code.

For faster iteration, `make -j4 dev` builds a separate
[development executable](../tools/testing.md#development-and-optimized-builds).
Validate with optimized `make -j4 check` before integration.

## What would change your mind?

Two [passive networks](../lab/observability/README.md) draw the same supply
current for every drive. With a 1 V step, only one trips an internal
detector. Two distinct test loads at the hidden node resolve the DC
ambiguity under the stated assumptions. Which observations must your
shortcut preserve?

Agree on the decision, baseline and interfaces. Predict a result before
running the solver, or ask a colleague for an independent circuit.
Change the topology, model, initial state or measurement. Keep the smallest
case that defeats the idea and explain what might rescue it.

## Where does it belong?

| Contribution | Place |
|---|---|
| Isolated trial or counterexample | `lab/` with the decks and derivation |
| Repeatable comparison | `bench/` with the [procedure and results](experiments.md#evidence-to-keep) |
| Runnable example or regression | `examples/` or `tests/` respectively |
| Simulator change | Follow a request through the [core](core.md) in `src/` |

Link the result from the relevant [decision](evidence.md) or
[research page](research/README.md). Exercise a shortcut through the CLI
and host script on an eligible case and a near miss. It may decline before
solving. Preserve failures after acceptance. Try a second request after a
rejected step. Before changing defaults, compare fresh inputs against the
previous behavior at [matched error](experiments.md#decide-whether-a-change-wins),
including dispatch, retries and fallback.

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

Suppose reuse cuts a sizing sweep from 10 s to 6 s but raises an edit
sweep from 10 s to 11 s at equal error. One sizing sweep offsets four
edit sweeps. Measure the actual mix or report both costs. Insert a wiring
change between identical parameter updates and compare each answer to a
fresh run. A stale result rules out the optimization.

## Independent review

Use the original inputs and a trusted verifier. Inspect changes to budgets,
omitted cases and failure handling separately. After tuning on a surprise
case, keep it as a regression and seek a new one.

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

[Credit contributors](../CONTRIBUTING.md#give-credit-where-the-result-lives)
beside the result. When merging or replacing patches, link earlier evidence
and explain what survived, including reviews that ruled out a shortcut.

## Leave a short trail

Record the invariant, what changed, why and what evidence would reverse the
decision. Distinguish hypotheses, derivations, citations and measurements.
Point to a [replay](history.md) and name the open question. Update any status
others rely on. Run `python3 tools/guide.py check` to find broken links.

Have a [fresh contributor](../bench/handoff/README.md) try the README and
reproduce a claim. Fix the first obstacle, whether it needs fewer instructions,
a clearer diagnostic or a [focused check](../tools/testing.md). See [CI](ci.md)
for shared checks and omissions.
