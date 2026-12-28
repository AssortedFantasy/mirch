"""Keep all model imports of a single-process .mi circuit on one corner."""
from __future__ import annotations

from dataclasses import dataclass, field
from os.path import normpath
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple

from ._worker import WorkerError, decode, modules

if TYPE_CHECKING:
    from . import Answer, Design


class _Inputs(NamedTuple):
    build: str
    modules: tuple[str, ...]
    files: tuple[tuple[str, str], ...]
    imports: tuple[tuple[str, str], ...]


def _binding(answer):
    record = answer.row.get("record")
    if not record:
        raise ValueError("Use study(..., record=True) to check process bindings")
    models = record["experiment"].get("model_imports")
    if not models:
        raise ValueError("Expected a .mi circuit with imported model sections")
    # Keep the exact source paths, including nested aliases. Looking up a
    # path on disk now could select a different version from the frozen one.
    inputs = tuple((item["path"], item["sha256"]) for item in record["inputs"])
    imports = tuple(sorted((name, model["path"]) for name, model in models.items()))
    identity = _Inputs(record["build"]["sha256"], tuple(h for _, h in modules(record)),
                       inputs, imports)
    return identity, models


def _local_inputs(manifest, model, inputs):
    # A local process.lib points to unmodified files below inputs/. Matching
    # the outer library alone would also accept edits to those files. Compare
    # bytes from the recorded solve, without reopening any path on disk.
    root = Path(model["path"]).parent / "inputs"
    try:
        files = manifest["section_inputs"][model["section"]]
        hashes = manifest["inputs_sha256"]
        if not isinstance(files, list) or not files or not isinstance(hashes, dict):
            raise ValueError("Invalid local process input list")
        missing = set(files)
        for path, digest in inputs.items():
            source = Path(path)
            if source.is_relative_to(root):
                key = normpath(source.relative_to(root))
                if hashes.get(key) != digest:
                    raise ValueError(f"Recorded local input {key} differs from the process manifest")
                missing.discard(key)
        if missing:
            raise ValueError(f"Missing recorded local input {sorted(missing)[0]}")
    except (KeyError, TypeError) as error:
        raise ValueError("Invalid local process input list") from error


@dataclass(frozen=True)
class ProcessCorners:
    """A group of recorded .mi imports that should change section together."""

    sections: tuple[str, ...]
    namespaces: tuple[str, ...]
    _identity: _Inputs = field(repr=False)

    @classmethod
    def bind(cls, project: str | Path, sample: Answer) -> ProcessCorners:
        """Match every external model import to a verified --all-corners project."""
        identity, models = _binding(sample)
        try:
            manifest = decode((Path(project) / "process.json").read_bytes())
            if manifest["schema"] != "mirch.pdk.v1":
                raise ValueError("Expected a mirch.pdk.v1 process manifest")
            sections = manifest.get("sections")
            if (not isinstance(sections, list) or not sections
                    or not all(isinstance(s, str) and s for s in sections)
                    or len(set(sections)) != len(sections)):
                raise ValueError("Prepare the process with pdk init --all-corners")
            module = manifest.get("module_sha256")
            if "OSDI" in manifest["engine"] and not module:
                raise ValueError("Prepare this process with pdk init --build-module")
            if module and module not in identity.modules:
                raise ValueError("Recorded OSDI module differs from the process manifest")
            library = manifest["library_sha256"]
        except (KeyError, TypeError, WorkerError) as error:
            raise ValueError("Invalid process.json") from error
        inputs = dict(identity.files)
        if len(inputs) != len(set(identity.files)):
            raise ValueError("Conflicting recordings of a single input path")
        for name, model in models.items():
            if not library or inputs.get(model["path"]) != library:
                raise ValueError(f"{name} does not use this project's process library")
            if model.get("section") not in sections:
                raise ValueError(f"{name} needs a section from this project's process library")
            if manifest.get("kit") == "local":
                _local_inputs(manifest, model, inputs)
        return cls(tuple(sections), tuple(sorted(models)), identity)

    def _require_section(self, section):
        if section not in self.sections:
            raise ValueError(f"Unknown section {section!r}. Choose from {', '.join(self.sections)}")

    def check(self, answer: Answer, section: str) -> None:
        """Reject a manual run on different inputs or with even one wrong section."""
        identity, models = _binding(answer)
        if identity != self._identity:
            raise ValueError("Circuit inputs, model imports or solver differ from the sample")
        self._require_section(section)
        for name, model in models.items():
            if model.get("section") != section:
                raise ValueError(f"{name}.section is {model.get('section')!r}, expected {section!r}")

    def ask(self, design: Design, section: str, /, **probes: str) -> Answer:
        """Set every section and check the actual bindings before returning."""
        self._require_section(section)
        edits = dict(design.edits)
        for name in self.namespaces:
            key = name + ".section"
            if key in edits and edits[key] != section:
                raise ValueError(f"{key} already has a conflicting edit: {edits[key]!r}")
            design = design.edit(key, section)
        result = design.ask(**probes)
        self.check(result, section)
        return result
