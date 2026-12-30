# Continuous integration

## Replay a check

Run the [same script](../tools/ci.sh) from a fresh Linux checkout with
Git, a C++20 compiler, GNU Make, GNU ar and Python 3.10 or newer. No model
downloads, private decks or auxiliary repositories are needed.

```sh
tools/ci.sh
```

Success is quiet unless you set `MIRCH_CI_TIMINGS=1` for phase times. On failure the script prints the first part of the log
and the command to replay. Local logs and numerical reports go in
`out/ci/`. Hosted runs upload no artifacts. For faster iteration, see
[focused checks](../tools/testing.md).

The [workflow](../.github/workflows/ci.yml) runs **Mirch core** on Ubuntu 24.04
x86-64 (15 minutes), Linux ARM64 and Apple Silicon core (20 minutes each).
It checks the
[proposed merge](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#pull_request),
pushes to `main` and merge queue candidates. A new push to a PR cancels
its earlier run. Main pushes also test the shared library on Apple Silicon
and build BSIM4 in a separate Mac job.

All four jobs [cache compiler outputs](../.github/actions/ccache/action.yml).
Only a successful main job saves its ccache directory. Other runs can
restore from main. Each job, OS and architecture has its own prefix.
ccache checks compiler content, flags and dependencies before reuse.
Every build still links and runs its checks. Compare the reported hits
and misses alongside step times. For a cold rebuild bump the prefix
version in the action or clear the entries in GitHub Actions.

## What a pass covers

* `make -s -j4 check` builds Mirch and runs unit, CLI, lab and guide checks.
  The script also tests the guide, focused runner and replayable challenge prompts.
* Offline fixtures check the challenge generator, optional reference lookup
  and installer errors. The [linear replay](../bench/linear/README.md) also
  checks its instrumentation against the current sources without linking KLU.
* The [portable verifier](../bench/verify/README.md) tests its own scoring,
  checks error budgets and exercises moving capacitors, saturating inductors
  and circuit edits. Its `verify.json` lists skipped comparisons.
* [Weak AC](../bench/verify/weak_ac.py) checks small signals including sensor
  impedance. The [current-sharing experiment](../bench/verify/sharing.md)
  checks whether a diode pair crosses a current limit from two initial loads.

The offline Linux checks omit external simulators, BSIM4 and OSDI builds and
foundry kits. Test affected configurations separately. A single shared-runner
timing cannot establish a speedup.

## Maintainer setup

Enable [private vulnerability reporting](https://docs.github.com/en/code-security/security-advisories/working-with-repository-security-advisories/configuring-private-vulnerability-reporting-for-a-repository)
so that the [security policy](../SECURITY.md) has a private channel.

1. In [Settings → Actions → General](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/enabling-features-for-your-repository/managing-github-actions-settings-for-a-repository),
   allow the pinned `actions/checkout` and `actions/cache` actions and require full commit SHAs.
   Select read-only workflow permissions. Leave creation and approval of
   pull requests by Actions disabled. Require workflow approval for **all
   outside contributors**.
2. Keep [public PRs on hosted runners](https://docs.github.com/en/actions/reference/security/secure-use).
   The job requests only `contents: read`, disables credential persistence
   and uses no repository secrets. Cache only public build inputs and outputs. Keep fork builds
   on `pull_request`.
   Never execute their code in a privileged `pull_request_target` workflow.
3. After a successful run, add an active [branch ruleset](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-rulesets/available-rules-for-rulesets)
   targeting `main`. Require a pull request and the **Mirch core** status
   check from GitHub Actions. Keep that job name unique and avoid path filters
   that would leave the required check pending.
4. Before [approving a fork run](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/approve-runs-from-forks),
   review the exact diff, especially workflows, build rules and scripts.
   A PR can change its own tests. For independent review use a disposable,
   credential-free VM, pin the candidate commit and compare against trusted
   cases from outside the patch. Review the evidence before merging.
   Recheck the latest diff after each update, especially changes to error
   budgets, skipped cases and scoring. A passing core job says nothing
   about an optional comparison such as `tests/parser/bins.py`. Ask which
   relevant check ran and how its outcome changed.

## Recheck public models and process kits

On a reviewed revision, a maintainer can run [modelcheck](../tools/modelcheck.py)
after a solver change or from a periodic job in a trusted, disposable Linux
environment. Keep it separate from fork CI. The build executes upstream code
and the solver loads native modules. Use trusted binaries and public inputs.

For initial setup on Linux x86-64, follow the [model](models.md#build-the-example-once)
and [reference](references.md) prerequisites. Supply the serial Xyce 7.10.0
executable as `out/references/bin/Xyce-7.10.0` after installing ngspice.
From a fresh checkout, the online preparation commands are

```sh
python3 tools/models.py --fetch -j4
python3 tools/references.py install --fetch -j4
python3 bench/pdk/sky130.py fetch out/sky130
out/mirch pdk init asap7 out/fins --cache out/asap7 --build-module --fetch
```

For a new revision, rebuild the candidate from the reviewed sources.
With the model builder's default cache, the offline replay is

```sh
python3 tools/models.py --sources out/model-sources --rebuild -j4
python3 tools/references.py verify
python3 tools/modelcheck.py
```

Use `--help` for alternate paths. The default `--mirch out/mirch`
requires the combined model build. `--refs`
names a directory containing both `ngspice-47` and `Xyce-7.10.0`. Each suite
has a 600-second limit, adjustable with `--timeout`.

* The model suites compare bulk and multigate devices, a mixed buffer,
  gradients and startup. [SKY130](../bench/pdk/README.md) checks six
  inverter and NAND anchors. [ASAP7](../bench/asap7/README.md) exercises
  three corners, four threshold flavors and two transient refinements.
* The [audit](../bench/verify/README.md) runs with both reference engines
  and three timing repetitions. Compare the same settings and error budgets
  in `audit.json` across revisions. Suite durations include reference runs.
  Shared model equations limit the independence of comparisons.
* Each run creates a new directory under `out/modelcheck/`. Look in
  `report.json` for the harness revision and dirty flag, solver and engine
  identities, module digests, kit pins, commands, logs and measured results.
  The harness revision alone cannot identify a prebuilt solver. A wrapper
  digest covers only the wrapper. Archive underlying build records separately.
  Review local paths before sharing reports.
* Exit 0 requires every suite to pass. Exit 2 with an `incomplete` report
  means inputs were missing. Exit 1 means a check failed, an input was
  invalid or a binary changed. Independent suites still run. A report
  marked `running` is unfinished. Exercise reporting without models using
  `python3 tools/test_modelcheck.py`.
