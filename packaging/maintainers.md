# Releasing Mirch

1. Update the version in `pyproject.toml`, `python/mirch/__init__.py` and
   `src/version.hpp`. Update [the release notes](RELEASE.md) and check the
   [PyPI description](README.md). Review the notices in `bundle.py` when
   changing dependencies.
2. Run [Release](../.github/workflows/release.yml) with **publish_version**
   blank for a dry run. Each runner builds one solver and shared library,
   packs both formats, checks the wheel metadata, and exercises the archive,
   pip and uvx from outside the checkout. The four targets upload artifacts
   for inspection. The build scripts use Python 3.12.
   Download the artifacts with `gh run download RUN_ID --dir candidate`.
   Use [the release checks](../bench/qualification/README.md) to compare
   the installed build with its predecessor. Keep the run ID and hashes.
   If main moves, qualify the new revision before publishing.
3. On the tested revision of main, run Release with the exact version
   (e.g. `0.3.0`, without the v) and the successful dry run's numeric
   **qualified_run** ID. The workflow checks the origin and revision,
   downloads and retests each artifact pair, stages a draft with SHA256SUMS,
   sends those wheels to PyPI through Trusted Publishing, then publishes
   the GitHub release and tag.
   Only the PyPI job requests an identity token.
4. Check the tag revision, download the assets and run `sha256sum -c SHA256SUMS`.
   Compare the wheel digests with PyPI and run the install examples in an
   empty environment.

If a job fails after staging, inspect both the draft and the PyPI files
before retrying. Re-run only failed jobs when possible so each published
wheel matches the staged bytes. PyPI filenames cannot be reused. A changed
build after a successful upload requires a new version.

## Windows x64

Run [Windows packages](../.github/workflows/windows.yml) on its own for a
non-publishing rehearsal. Release requires the same checks on the exact
wheel and ZIP that will ship. The Linux builder needs Python 3.12 with
build and wheel, GNU Make and Ubuntu's g++-mingw-w64-x86-64-posix package.

```sh
python3 packaging/prepare.py --windows --fetch
make -j4 -f packaging/windows.mk
python3 packaging/bundle.py --windows
```

Transfer the two files in dist to a Windows x64 machine with Python 3.12
and uv. From the same source revision run `python packaging/check.py`.
Keep dist free of other packages during this test. The ZIP and wheel
include BSIM4. Windows OSDI support requires a separate loader and native
model builds.
