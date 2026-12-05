"""
Every dataclass in the package takes keyword arguments only.

A dataclass built by position, e.g. PairwisePermutationResult(0.4, 0.6, ...),
lets two values of the same type be swapped with no error. Keyword-only
fields make each value name its field, so a swap is visible and a missing
or misspelled name is refused. This test walks every module in the package
and checks every dataclass it defines, so a new one written without
kw_only=True fails here.
"""

import dataclasses
import importlib
import inspect
import pkgutil

import pytest

import interrater


def _package_dataclasses():
    """Each dataclass defined in the package, once, by its qualified name."""
    found = {}
    for module_info in pkgutil.walk_packages(interrater.__path__, "interrater."):
        module = importlib.import_module(module_info.name)
        for _, obj in inspect.getmembers(module, inspect.isclass):
            # Defined here, not imported from elsewhere
            if obj.__module__ == module.__name__ and dataclasses.is_dataclass(obj):
                found[f"{obj.__module__}.{obj.__qualname__}"] = obj
    return found


DATACLASSES = _package_dataclasses()


def test_dataclasses_were_found():
    """Guards the walk itself: an empty list would pass the test below vacuously."""
    assert len(DATACLASSES) >= 60


@pytest.mark.parametrize("name", sorted(DATACLASSES))
def test_every_field_is_keyword_only(name):
    positional = [f.name for f in dataclasses.fields(DATACLASSES[name]) if not f.kw_only]
    assert positional == [], f"{name} takes {positional} by position; add kw_only=True"
