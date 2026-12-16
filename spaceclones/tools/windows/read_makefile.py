"""Portable runner for this repository's phony Makefile targets on Windows.

Only simple Python command recipes are supported. No shell substitution,
implicit targets, arbitrary variables or general GNU Make syntax.
"""
from pathlib import Path
import shlex
import subprocess
import sys


def plan(text, target):
    recipes = {}
    phony = set()
    name = None
    for line in text.splitlines():
        if not line or line.startswith("#") or line == "PYTHON ?= python":
            continue
        if line.startswith(".PHONY:"):
            phony.update(line.partition(":")[2].split())
        elif line.startswith("\t$(PYTHON) ") and name:
            args = shlex.split(line[1:])[1:]
            if not args or any(c in line[11:] for c in "$;&|<>"):
                raise ValueError(f"Unsupported recipe {line}")
            recipes[name].append(args)
        elif line.endswith(":") and line[:-1].isidentifier():
            name = line[:-1]
            if name in recipes:
                raise ValueError(f"Repeated target {name}")
            recipes[name] = []
        else:
            raise ValueError(f"Unsupported Makefile line {line!r}")
    if target not in phony or not recipes.get(target):
        raise ValueError(f"No phony target {target!r}")
    return recipes[target]


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Pass one Makefile target.")
    print("Windows Python Makefile runner", sys.argv[1], flush=True)
    for args in plan(Path("Makefile").read_text(encoding="utf-8"), sys.argv[1]):
        print("python", *args, flush=True)
        subprocess.run([sys.executable, *args], check=True)
