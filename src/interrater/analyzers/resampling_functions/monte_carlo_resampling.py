"""Monte Carlo draws of new ratings, for hypothesis tests.

Each draw puts a new category in every rated cell and leaves empty cells
empty, so every rater keeps their workload and every subject its number of
ratings. Unlike the permutations, no observed answer is reused.
"""

from __future__ import annotations

from collections.abc import Iterator

import numpy as np

from ...contracts import EMPTY

_ERROR_PREFIX = "[monte_carlo_resampling] Error"


def uniform_guess(
    category_index: np.ndarray,
    n_categories: int,
    n_resamples: int = 5000,
    random_state: int = 42,
) -> Iterator[np.ndarray]:
    """
    Yield arrays in which every rated cell holds a uniformly random category.

    Parameters
    ----------
    category_index : np.ndarray
        Shape (n_subjects, n_raters); EMPTY marks a cell not rated.
    n_categories : int
        K, from the semantics.
    n_resamples : int, default 5000
    random_state : int, default 42
    """
    rated = _rated_cells(category_index, n_resamples, random_state)
    _check_k(n_categories)
    rng = np.random.default_rng(random_state)
    n_rated = int(rated.sum())
    for _ in range(n_resamples):
        drawn = np.full_like(category_index, EMPTY)
        drawn[rated] = rng.integers(0, n_categories, size=n_rated)
        yield drawn


def fixed_probability_guess(
    category_index: np.ndarray,
    probabilities: np.ndarray,
    n_resamples: int = 5000,
    random_state: int = 42,
) -> Iterator[np.ndarray]:
    """
    Yield arrays in which every rated cell holds a category drawn with the
    given probabilities.

    Parameters
    ----------
    category_index : np.ndarray
        Shape (n_subjects, n_raters); EMPTY marks a cell not rated.
    probabilities : np.ndarray
        Shape (K,), in category order; each above 0, summing to 1.
    n_resamples : int, default 5000
    random_state : int, default 42
    """
    rated = _rated_cells(category_index, n_resamples, random_state)
    probabilities = np.asarray(probabilities, dtype=np.float64)
    if probabilities.ndim != 1:
        raise ValueError(
            f"{_ERROR_PREFIX}: probabilities must be 1-D, "
            f"got {probabilities.ndim}-D."
        )
    _check_k(probabilities.size)
    if not (
        np.all(probabilities > 0)
        and np.isclose(probabilities.sum(), 1.0, rtol=0, atol=1e-9)
    ):
        raise ValueError(
            f"{_ERROR_PREFIX}: probabilities must be above 0 and sum to 1, "
            f"got {probabilities.tolist()}."
        )
    rng = np.random.default_rng(random_state)
    n_rated = int(rated.sum())
    for _ in range(n_resamples):
        drawn = np.full_like(category_index, EMPTY)
        drawn[rated] = rng.choice(
            probabilities.size, size=n_rated, p=probabilities
        )
        yield drawn


def _rated_cells(category_index, n_resamples, random_state) -> np.ndarray:
    """Check the shared arguments; return the mask of rated cells."""
    if not isinstance(category_index, np.ndarray) or category_index.ndim != 2:
        raise TypeError(
            f"{_ERROR_PREFIX}: category_index must be a 2-D np.ndarray, "
            f"got {type(category_index).__name__}."
        )
    for name, value, low in (
        ("n_resamples", n_resamples, 1), ("random_state", random_state, 0),
    ):
        # bool is a subclass of int, so True would pass as 1
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
            raise TypeError(
                f"{_ERROR_PREFIX}: {name} must be an integer, "
                f"got {type(value).__name__}."
            )
        if value < low:
            raise ValueError(
                f"{_ERROR_PREFIX}: {name} must be {low} or more, got {value}."
            )
    return category_index != EMPTY


def _check_k(n_categories) -> None:
    if isinstance(n_categories, bool) or not isinstance(
        n_categories, (int, np.integer)
    ) or n_categories < 2:
        raise ValueError(
            f"{_ERROR_PREFIX}: there must be at least 2 categories, "
            f"got {n_categories!r}."
        )
