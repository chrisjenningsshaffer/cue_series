"""Skip the doctests of modules whose optional dependency is missing."""

import importlib.util

collect_ignore = []
if importlib.util.find_spec("cypari2") is None:
    collect_ignore.append("src/cue_series/modular.py")

import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--runslow", action="store_true", default=False, help="also run slow tests"
    )


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: slow test, run only with --runslow")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--runslow"):
        return
    skip = pytest.mark.skip(reason="slow; use --runslow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip)
