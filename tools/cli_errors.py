"""Common request diagnostics for the installation-relative Python commands."""

import argparse
import json
import os
import sys


def invalid(code, message, **extra):
    print(json.dumps(dict(case="default", status="invalid", solve="not_run",
                          error=dict(code=code, message=str(message)), **extra)))


def requested_json(*flags):
    # Parsing can stop before the output flag. A literal file named --json
    # after the option terminator still belongs to a text request.
    for arg in sys.argv[1:]:
        if arg == "--":
            break
        if arg == "--json" or arg in flags:
            return True
    return False


class Parser(argparse.ArgumentParser):
    def __init__(self, *args, json_flags=(), error_fields=None, example=None, **kwargs):
        super().__init__(*args, **kwargs)
        self.example = example
        self.json_flags = json_flags
        self.error_fields = error_fields or {}

    def format_help(self):
        text = super().format_help()
        if self.example:
            text += f"\nFrom the checkout\n  mirch {self.example}\n"
        return text

    def error(self, message, *, code="E_OPTION"):
        if requested_json(*self.json_flags):
            invalid(code, message, **self.error_fields)
        super().error(message)


class Once(argparse.Action):
    """Reject repeated scalar controls instead of silently using the last value."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            raise argparse.ArgumentError(self, f"supply {option_string} only once")
        setattr(namespace, self.dest, values)


def validate_threads(parser, value):
    """Match CliInput's positive unsigned limit before starting workers."""
    source = "--threads"
    if value is None:
        source = "MIRCH_THREADS"
        value = os.getenv(source)
    if value is not None:
        digits = value.lstrip("0")
        if not digits.isascii() or not digits.isdecimal() or len(digits) > 10 or int(digits) >= 2**32:
            parser.error(f"{source} expects a positive integer.")
