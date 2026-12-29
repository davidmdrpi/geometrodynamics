"""Shared fixtures for the geometrodynamics test suite."""

import pytest


@pytest.fixture
def l_values():
    """Default angular momentum values for radial mode tests."""
    return [1, 3, 5]


@pytest.fixture
def about():
    """Turn an archived record into one that a new calculation can equal

    Words, whole numbers and flags have to be the same. Every float gets a little room, because its last digits depend
    on the computer.
    """
    def close(x):
        if isinstance(x, dict):
            return {name: close(value) for name, value in x.items()}
        if isinstance(x, list):
            return [close(value) for value in x]
        return pytest.approx(x, rel=1e-9, abs=1e-12) if isinstance(x, float) else x
    return close
