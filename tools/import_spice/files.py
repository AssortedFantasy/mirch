"""Opt-in directory access for the import CLI. No search or expansion."""
import os
from pathlib import Path
import stat

from .source import Includes


def read_relative(root, path, limit):
    # Pin each directory while opening the next. Never follow a link out
    # of the selected tree, or wait for a writer on a named pipe.
    flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY
    directory = os.open(root, flags)
    try:
        for component in path.parts[:-1]:
            child = os.open(component, flags, dir_fd=directory)
            os.close(directory)
            directory = child
        if not stat.S_ISREG(os.stat(path.name, dir_fd=directory, follow_symlinks=False).st_mode):
            raise ValueError("expected a regular file, without symbolic links")
        fd = os.open(path.name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=directory)
    finally:
        os.close(directory)
    with os.fdopen(fd, "rb") as handle:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise ValueError("expected a regular file")
        data = handle.read(limit + 1)
        if len(data) > limit:
            raise ValueError("exceeded the 64 MiB total include limit")
        return data


class DirectoryIncludes(Includes):
    """Follow deck-relative files. Explicit bindings always take precedence."""

    def __init__(self, deck, bindings, paths):
        super().__init__(bindings)
        self.paths = paths
        self.deck = deck.resolve(strict=True)
        self.root = self.deck.parent
        self.remaining = 64 * 1024 * 1024
        self.count = 0

    def take(self, name, parents, *, quoted=False):
        if name in self.paths:
            if name not in self.unused:
                raise ValueError(f"Already used --include binding {name!r}. Refusing automatic fallback.")
            path = self.paths[name]
            source = path.relative_to(self.root) if path.is_relative_to(self.root) else path
            return str(source), self.unused.pop(name)

        try:
            parent = Path(parents[-1]).parent
            if (Path(name).is_absolute() or parent.is_absolute() or name.startswith("~")
                    or ("$" in name and not quoted)):
                raise ValueError("expected a literal relative path within the deck directory")
            parts = list(Path(name).parts)
            while parts and parts[0] == ".." and parent.parts:
                parts.pop(0)
                parent = parent.parent
            if not parts or ".." in parts or name.endswith(("/", "/.")):
                raise ValueError("use a file in the deck directory tree and only leading ../ components")
            path = parent.joinpath(*parts)
            source = str(path)
            if source in parents or self.root / path == self.deck:
                raise ValueError("include cycle through " + " -> ".join((*parents[1:], source)))
            self.count += 1
            if self.count > 4096:
                raise ValueError("exceeded the limit of 4096 automatic includes")
            data = read_relative(self.root, path, self.remaining)
            self.remaining -= len(data)
            return source, data.decode("utf-8")
        except (OSError, ValueError) as exc:
            raise ValueError(f"Cannot follow {name!r} from {parents[-1] or self.deck.name!r}. "
                             f"{exc}. Use --include NAME=FILE for an explicit binding.") from exc
