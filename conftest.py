"""Skip the doctests of modules whose optional dependency is missing."""

import importlib.util

collect_ignore = []
if importlib.util.find_spec("cypari2") is None:
    collect_ignore.append("src/cue_series/modular.py")
