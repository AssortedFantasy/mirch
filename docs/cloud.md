# Contribute to Mirch with Codex

Give your coding agent a question or let it choose. You can use your
usual tools or work entirely online with a GitHub account and access to
[Codex Cloud](https://developers.openai.com/codex/cloud/).

## Paste this

```text
Help me contribute to Mirch.
https://github.com/AssortedFantasy/mirch
Pick something ambitious and use up to
10% of my remaining usage to pursue it.
```

Change the budget or add an idea in your own words. For example,
“Find a circuit where a passing timing check would make me pick the
wrong transistor.” Try a [different prompt](prompts.md) or pick
[a question with a first experiment](../CONTRIBUTING.md#pick-a-question).

**10%** means a tenth of what you have left at the start. The
[project instructions](../AGENTS.md) ask the agent to check the usage
meter when available, say when it can’t and stop early for a strong result.
The prompt can’t enforce a hard cap.

## Open your fork

For Codex Cloud, [fork Mirch](https://github.com/AssortedFantasy/mirch/fork),
connect your fork to Codex and choose its `main` branch in a cloud environment.
Start a task with the prompt above. The example below shows one setup.
Use any available model and effort level.

<picture>
  <source media="(prefers-reduced-motion: reduce)" srcset="assets/codex-steps.png">
  <img src="assets/codex-setup.gif" alt="Example of choosing a Codex Cloud environment, setting effort and starting the task.">
</picture>

[Open animation](assets/codex-setup.gif) · [See all four steps at once](assets/codex-steps.png)

## Share what you found

Ask the agent to show you one result you can check, how to repeat it
and what might change its answer. Read the diff before sending a patch.
Push the branch to your fork and [open a pull request](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/proposing-changes-to-your-work-with-pull-requests/creating-a-pull-request-from-a-fork)
back to Mirch’s `main`. Say what you checked and where the agent helped.

You can also [report a surprise or a blocker](https://github.com/AssortedFantasy/mirch/issues/new?template=unexpected_result.md)
or [propose an experiment](https://github.com/AssortedFantasy/mirch/issues/new?template=experiment.md)
without a patch. Share only public examples and leave private details out.
