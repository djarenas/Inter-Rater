"""Analytical variance formulas for inter-rater agreement coefficients.

This module holds closed-form variance expressions used for parametric
confidence intervals and hypothesis tests. Each function computes the
variance of a specific coefficient under a specific assumption. As of
version 2 there are only two formulas, and both are for the null
assumptions. They come from the original statistical literature and are
cited in the docstrings.

These exist for:
- Parametric null CIs (ci_method="parametric_null")
- Parametric hypothesis tests (tester_method: parametric_null)
- Reproducing published results that used these formulas

Note on bias correction:
    Fleiss, Nee & Landis (1979) Eq. 17 adds a bias correction of
    1/(N*(n-1)) to kappa before computing the z-statistic, for the slight
    negative bias of kappa under the null. The package applies it as
    published, as the null mean of the Fleiss and Scott parametric null
    test. FNL's bias term approximates E[chi-square] by N - 1, which
    overstates the bias for small N. With that and the normal approximation,
    the test rejects more often than alpha at small N (see
    hypothesis_testers/README.md). The permutation tests do not rely on
    either. The variance formula itself (Eq. 12) does not include the
    correction.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_ERROR_PREFIX = "[variance_functions] Error"


# Where each null variance comes from, as results print it.
FLEISS_NULL_VARIANCE_REFERENCE = "Fleiss, Nee & Landis (1979), Eq. 12"
COHEN_NULL_VARIANCE_REFERENCE = "Fleiss, Cohen & Everitt (1969), Eq. 9"
COHEN_UNWEIGHTED_NULL_VARIANCE_REFERENCE = "Fleiss, Cohen & Everitt (1969), Eq. 14"


@dataclass(frozen=True, kw_only=True)
class NullVariance:
    """
    A coefficient's published variance under H₀, with its mean and source.

    Attributes
    ----------
    variance : float
        The variance under H₀.
    mean : float
        The coefficient's mean under H₀: -1/(N(n-1)) for Fleiss' kappa and
        Scott's pi (Fleiss, Nee & Landis 1979, Eq. 17; it overstates the
        bias for small N, see the module note), 0 for Cohen's kappa.
    reference : str
        Where the variance comes from, as results print it.
    """

    variance: float
    mean: float
    reference: str


def parametric_null_problem(
    balance_profile, weighted: bool, allow_weights: bool
) -> str | None:
    """
    Why a published null variance cannot be used on these data, or None.

    The variances assume every subject has the same number of raters. Only
    some have a weighted form (``allow_weights``).
    """
    if not balance_profile.is_balanced:
        counts = balance_profile.n_per_subject
        return (
            f"assumes every subject has the same number of raters; these "
            f"data have {int(counts.min())} to {int(counts.max())}"
        )
    if weighted and not allow_weights:
        return (
            "uses an unweighted null variance, but the semantics declares a "
            "weighted kind"
        )
    return None


def fleiss_null_variance(
    pj: np.ndarray,
    n_subjects: int,
    n_raters: int,
) -> float:
    """
    Null variance of Fleiss' kappa under H₀: κ = 0.

    This is Equation 12 from Fleiss, Nee & Landis (1979), which corrected
    the variance formulas published in Fleiss (1971); the paper checks the
    new formula by Monte Carlo simulation.

    This variance is valid for:
    - Testing H₀: κ = 0 (hypothesis testing)
    - Large N (asymptotic approximation)
    - Constant n raters per subject (balanced data)
    - Null hypothesis is true

    This variance is NOT valid for:
    - An interval around a nonnull κ. The ``parametric_null`` interval uses
      this variance anyway, scaled as if κ = 0; the bootstrap interval is
      the one that does not assume the null.
    - Small N (asymptotic approximation breaks down)

    Parameters
    ----------
    pj : np.ndarray
        Category proportions, shape (n_categories,). Must sum to 1.
    n_subjects : int
        Number of subjects (N in Fleiss' notation).
    n_raters : int
        Number of raters per subject (n in Fleiss' notation).

    Returns
    -------
    float
        Var(κ) under the null hypothesis.

    Raises
    ------
    ValueError
        If pj does not sum to 1 (within tolerance).
        If n_subjects or n_raters are not positive.
        If denominator is zero (all ratings in a single category).

    References
    ----------
    Fleiss, J. L., Nee, J. C. M., & Landis, J. R. (1979). Large sample
        variance of kappa in the case of different sets of raters.
        Psychological Bulletin, 86(5), 974-977. Equation 12.

    Fleiss, J. L. (1971). Measuring nominal scale agreement among many
        raters. Psychological Bulletin, 76(5), 378-382.
    """
    # Validate inputs
    if n_subjects <= 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: n_subjects must be positive, got {n_subjects}."
        )
    if n_raters <= 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: n_raters must be positive, got {n_raters}."
        )
    if not np.isclose(pj.sum(), 1.0, atol=1e-6):
        raise ValueError(
            f"{_ERROR_PREFIX}: pj must sum to 1, got {pj.sum():.6f}."
        )

    # qj = 1 - pj
    qj = 1.0 - pj

    # Fleiss, Nee & Landis (1979) Eq. 12:
    # Var(κ) = [2 / (N * n * (n-1) * (Σ pj*qj)²)]
    #        × [(Σ pj*qj)² - Σ pj*qj*(qj - pj)]

    pq = pj * qj                    # pj * qj for each category
    sum_pq = np.sum(pq)             # Σ pj * qj
    sum_pq_sq = sum_pq ** 2         # (Σ pj * qj)²
    sum_pq_diff = np.sum(pq * (qj - pj))  # Σ pj * qj * (qj - pj)

    N = n_subjects
    n = n_raters

    numerator = 2.0 * (sum_pq_sq - sum_pq_diff)
    denominator = N * n * (n - 1) * sum_pq_sq

    if denominator == 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: denominator is zero. This happens when all "
            f"ratings fall into a single category (perfect marginal agreement)."
        )

    return numerator / denominator


def cohen_null_variance(
    p_a: np.ndarray,
    p_b: np.ndarray,
    n_subjects: int,
    weight_matrix: np.ndarray | None = None,
) -> float:
    """
    Null variance of Cohen's (weighted) kappa under H₀: κ_w = 0.

    The large-sample null variance for two raters with individual
    marginals, supporting both unweighted and weighted kappa. Under the null,
    the two raters are independent, so the joint probability factorizes as
    p_ij = p_a_i * p_b_j.

    The formula (weighted case):

        σ₀²(κ_w) = [1 / (N * (1 - Pe_w)²)]
                  × [Σ_ij p_a_i * p_b_j * (w_ij - w̄_i· - w̄·_j)² - Pe_w²]

    where:
        w̄_i·  = Σ_j  w_ij * p_b_j     (row-weighted mean of weights)
        w̄·_j  = Σ_i  w_ij * p_a_i     (column-weighted mean of weights)
        Pe_w   = Σ_ij w_ij * p_a_i * p_b_j   (chance agreement)

    For unweighted kappa (w_ij = δ_ij), this reduces to Equation 14:

        σ₀²(κ) = [Pe + Pe² - Σ_i p_a_i * p_b_i * (p_a_i + p_b_i)]
               / [N * (1 - Pe)²]

    Provenance chain; the formula has been independently verified:

        1. Cohen (1960, 1968) published standard error formulas for kappa
           and weighted kappa. These were shown to be incorrect.
        2. Fleiss, Cohen & Everitt (1969) derived corrected formulas
           (Equations 9 and 14). This is the source of the formula above.
        3. Landis & Koch (1977a) confirmed the 1969 corrections analytically.
        4. Cicchetti & Fleiss (1977) and Fleiss & Cicchetti (1978) confirmed
           them by Monte Carlo simulation.
        5. Fleiss, Nee & Landis (1979) explicitly states that the 1969 two-
           rater formulas "have been confirmed analytically by Landis and
           Koch (1977a) and have been confirmed by means of Monte Carlo
           simulation" (p. 974). The 1979 paper corrects a different formula
           (Fleiss' 1971 multi-rater kappa variance), not the 1969 two-rater
           formula implemented here.

    This variance is valid for:
    - Testing H₀: κ_w = 0 (hypothesis testing)
    - Large N (asymptotic approximation)
    - Exactly two raters with individual marginals
    - Both weighted and unweighted kappa

    This variance is NOT valid for:
    - An interval around a nonnull κ. The ``parametric_null`` interval uses
      this variance anyway, scaled as if κ = 0; the bootstrap interval is
      the one that does not assume the null.
    - Small N (asymptotic approximation breaks down)
    - More than two raters (use Conger/Fleiss instead)

    Parameters
    ----------
    p_a : np.ndarray
        Rater A's marginal category proportions, shape (K,). Must sum to 1.
    p_b : np.ndarray
        Rater B's marginal category proportions, shape (K,). Must sum to 1.
    n_subjects : int
        Number of subjects both raters rated (N in the paper's notation).
    weight_matrix : np.ndarray or None
        K×K weight matrix. None means identity (unweighted kappa).
        Must satisfy w_ij = w_ji (symmetric) and w_ii = 1 (diagonal).

    Returns
    -------
    float
        Var(κ_w) under the null hypothesis.

    Raises
    ------
    ValueError
        If p_a or p_b does not sum to 1 (within tolerance).
        If p_a and p_b have different shapes.
        If n_subjects is not positive.
        If weight_matrix has wrong shape.
        If denominator is zero (perfect marginal concentration).
        If the variance is zero: one rater used a single category, so kappa
        is 0 by construction and there is no null spread to test against.

    References
    ----------
    Fleiss, J. L., Cohen, J., & Everitt, B. S. (1969). Large sample
        standard errors of kappa and weighted kappa. Psychological
        Bulletin, 72(5), 323-327. Equations 9 (weighted) and 14
        (unweighted).

    Cicchetti, D. V., & Fleiss, J. L. (1977). Comparison of the null
        distributions of weighted kappa and the C ordinal statistic.
        Applied Psychological Measurement, 1, 195-201.

    Cohen, J. (1960). A coefficient of agreement for nominal scales.
        Educational and Psychological Measurement, 20(1), 37-46.

    Cohen, J. (1968). Weighted kappa: nominal scale agreement with
        provision for scaled disagreement or partial credit.
        Psychological Bulletin, 70(4), 213-220.

    Fleiss, J. L., & Cicchetti, D. V. (1978). Inference about weighted
        kappa in the non-null case. Applied Psychological Measurement, 2,
        113-117.

    Fleiss, J. L., Nee, J. C. M., & Landis, J. R. (1979). Large sample
        variance of kappa in the case of different sets of raters.
        Psychological Bulletin, 86(5), 974-977. Confirms the 1969
        two-rater formulas on p. 974.

    Landis, J. R., & Koch, G. G. (1977a). The measurement of observer
        agreement for categorical data. Biometrics, 33, 159-174.
    """
    # Validate inputs
    if n_subjects <= 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: n_subjects must be positive, got {n_subjects}."
        )
    if not np.isclose(p_a.sum(), 1.0, atol=1e-6):
        raise ValueError(
            f"{_ERROR_PREFIX}: p_a must sum to 1, got {p_a.sum():.6f}."
        )
    if not np.isclose(p_b.sum(), 1.0, atol=1e-6):
        raise ValueError(
            f"{_ERROR_PREFIX}: p_b must sum to 1, got {p_b.sum():.6f}."
        )
    if p_a.shape != p_b.shape:
        raise ValueError(
            f"{_ERROR_PREFIX}: p_a and p_b must have the same shape, "
            f"got {p_a.shape} and {p_b.shape}."
        )

    K = p_a.shape[0]

    # Build or validate weight matrix
    if weight_matrix is None:
        W = np.eye(K)
    else:
        W = weight_matrix
        if W.shape != (K, K):
            raise ValueError(
                f"{_ERROR_PREFIX}: weight_matrix must be ({K}, {K}), "
                f"got {W.shape}."
            )

    # Fleiss, Cohen & Everitt (1969):
    #
    # w̄_i·  = Σ_j  w_ij * p_b_j       row-weighted average of weights
    # w̄·_j  = Σ_i  w_ij * p_a_i       column-weighted average of weights
    # Pe_w   = Σ_ij w_ij * p_a_i * p_b_j   chance agreement under weighting

    w_bar_row = W @ p_b            # shape (K,): w̄_i· for each i
    w_bar_col = W.T @ p_a          # shape (K,): w̄·_j for each j
    Pe_w = float(p_a @ W @ p_b)    # scalar

    # diff_ij = w_ij - w̄_i· - w̄·_j
    diff = W - w_bar_row[:, np.newaxis] - w_bar_col[np.newaxis, :]

    # Σ_ij p_a_i * p_b_j * diff_ij²
    joint_null = p_a[:, np.newaxis] * p_b[np.newaxis, :]  # (K, K)
    sum_term = float(np.sum(joint_null * diff ** 2))

    numerator = sum_term - Pe_w ** 2
    denominator = n_subjects * (1.0 - Pe_w) ** 2

    if denominator == 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: denominator is zero. This happens when "
            f"Pe_w = 1, i.e. chance agreement is perfect because all "
            f"probability mass concentrates on one category."
        )
    # One rater on a single category makes the numerator exactly zero; in
    # floating point it comes out as rounding noise of either sign, and a
    # z built on it would be infinite or NaN.
    if numerator <= 1e-12:
        raise ValueError(
            f"{_ERROR_PREFIX}: the null variance is zero. This happens when "
            f"one rater used a single category: kappa is then 0 by "
            f"construction and has no null spread to test against. Use the "
            f"permutation test, or a bootstrap interval."
        )

    return numerator / denominator
