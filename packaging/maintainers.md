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
include BSIM4 and an OSDI 0.5 loader. Model binaries are separate.

For an external model, use Linux x86-64 with the same MinGW toolchain.
The helper checks the pinned OpenVAF release, selects the Windows GNU target,
links against the Windows CRT and prints the resulting module SHA-256.

```sh
python3 tools/osdi_windows.py --fetch --model cmg111 out/bsimcmg.osdi
python3 tools/osdi_windows.py --fetch --va tests/osdi_generic/cell.va out/cell.osdi
```

Use `cmg107` for ASAP7, `psp103` for SG13G2 MOS or `r3` for its
R3_CMC resistors. Windows pins in
`tools/models.py` and `bench/ihp/r3.py` come from Ubuntu 24.04's MinGW GCC 13 POSIX toolchain.
Rebuild twice in independent directories when updating them. A change in
the linker or runtime may require the [explicit builder hash](../docs/pdk.md).
Transfer trusted modules
alongside your decks and pass an explicit path to `--osdi`. On Windows,
`python packaging/check.py dist out/cell.osdi` also checks the module
hash, five-terminal device, and DLL Jacobian. CI transfers this test
device separately and excludes it from release assets.
