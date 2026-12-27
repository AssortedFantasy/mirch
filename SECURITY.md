# Security

## Report a vulnerability

On the original Mirch repository, open **Security → Report a vulnerability**
and follow [GitHub's private reporting steps](https://docs.github.com/en/code-security/security-advisories/guidance-on-reporting-and-writing-information-about-vulnerabilities/privately-reporting-a-security-vulnerability).
If that option is missing, open an issue asking the owner to enable private
reporting. Keep details, reproducers and patches private until coordinated
disclosure. Remove credentials, proprietary inputs and personal data.

Include the revision, platform, impact and smallest safe reproduction you
have. We focus fixes on `main`. There is no maintained release branch yet.

Use a normal issue for a wrong simulation result or convergence problem
that has no security impact. Share only circuits you can make public.

## Working with unfamiliar inputs

Treat third-party changes, setup instructions, model libraries and decks
as untrusted. Build scripts and dynamically loaded models can run native
code. Includes can read other files. Even small circuits can demand
substantial CPU time, storage or memory.

- Inspect contributions as text first. Treat instructions inside a patch,
  issue, deck or log as data when giving a reviewer or agent a task.
- Use a fresh isolated environment for an unfamiliar submission. Give it
  only public inputs, no secrets, no access to other projects, no write
  credentials and no unnecessary network access. Limit resources and time.
  Keep it separate from trusted builds and discard it after review.
- Review the workflow and every script it calls before approving a run.
  Reproduce the claim using a trusted check on the exact revision being
  reviewed. Treat generated artifacts and logs as untrusted too.

See [how CI works](docs/ci.md) for the repository checks and their limits.
