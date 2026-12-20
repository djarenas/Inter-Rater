"""Configuration for permutation analysis across rater combinations."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, fields
from typing import TYPE_CHECKING

from ...contracts import GUARD_MAX_EVALUATIONS
from .permutation_bootstrap_mean_config import PermutationBootstrapMeanConfig

if TYPE_CHECKING:
    from .analyzer_config import AnalyzerConfig

_ERROR_PREFIX = "[PermutationConfig] Error"


@dataclass(frozen=True, kw_only=True)
class PermutationConfig(ABC):
    """
    I am the abstract base configuration for permutation analysis, and am
    extended by PairwisePermutationConfig or SubsetPermutationConfig.

    Permutation analysis computes a coefficient across multiple rater
    combinations (pairs, subsets). I hold three things:

    - The name of the coefficient to compute (as a string)
    - The nested AnalyzerConfig that specifies all analytical decisions
      for computing that coefficient (including per-combination bootstrap)
    - An optional PermutationBootstrapMeanConfig that controls whether
      and how the mean across combinations is bootstrapped

    I validate that the coefficient name is one of the known, allowed
    coefficients. Subclasses (PairwisePermutationConfig,
    SubsetPermutationConfig) further validate that the coefficient is
    appropriate for their specific permutation mode, and that
    config_of_coefficient is the right type.

    If bootstrap_mean_config asks for the "independent" mean, I check that
    config_of_coefficient allows it: at least 2 draws per combination, and
    ci_method "percentile" (BCa not implemented for this choice).

    Attributes
    ----------
    coefficient_to_compute : str
        The name of the coefficient: "fleiss_kappa", "cohen_kappa",
        "scott_pi", "conger_kappa", etc. Must be one of the known
        coefficients in coefficient_support.
    config_of_coefficient : AnalyzerConfig
        The nested config (FleissKappaConfig, CohenKappaConfig, etc.) that
        specifies analytical decisions: n_resamples, alpha, random_state,
        ci_method, etc. This controls per-combination
        bootstrap (resampling subjects within a combination).
    subset_k : int | list[int] | str | None, default None
        Subset size(s) for subset permutation. Accepts a single int,
        a list of ints, or "all". Only used if this config is used by
        SubsetPermutationConfig (which validates fully).
        PairwisePermutationConfig will reject this in __post_init__.
    bootstrap_mean_config : PermutationBootstrapMeanConfig | None, default None
        Configuration for bootstrapping the mean coefficient across
        combinations. None means no mean-level bootstrap. When present,
        it chooses the procedure ("correlated" or "independent"); the
        draw count, interval method, level and seed are the ones in
        config_of_coefficient.
    balanced_data_only : bool, default False
        Whether the whole panel must be balanced, every subject rated the
        same number of times. False runs on an unbalanced panel: each pair
        uses the subjects both raters rated, each subset the subjects at
        least two of its raters rated. True refuses an unbalanced panel
        before anything runs. This is about the panel; the flag of the
        same name inside config_of_coefficient is about the coefficient,
        and is applied to each pair or subset.
    keep_draws : bool, default True
        Whether the result keeps each pair's or subset's bootstrap draws.
        False tosses each unit's draws once its interval is built and its
        share of the mean added, to save memory.
    max_evaluations : int, default GUARD_MAX_EVALUATIONS (2,000,000)
        The most times the run may compute the coefficient. The analysis
        counts them before anything runs and refuses a run above this.
    """

    # Attribute declarations
    # Populated at this level

    # Required (no defaults)
    coefficient_to_compute: str
    config_of_coefficient: AnalyzerConfig

    # With defaults
    subset_k: int | list | str | None = None
    bootstrap_mean_config: PermutationBootstrapMeanConfig | None = None
    balanced_data_only: bool = False
    keep_draws: bool = True
    max_evaluations: int = GUARD_MAX_EVALUATIONS

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate permutation configuration."""
        from .. import coefficient_support as _c

        from .analyzer_config import AnalyzerConfig

        # Get all known permutation coefficients
        all_permutation_coefficients = (
            _c.PAIRWISE_PERMUTATION_COEFFICIENTS
            | _c.SUBSET_PERMUTATION_COEFFICIENTS
        )

        name = "coefficient_to_compute"
        if not isinstance(getattr(self, name), str):
            raise TypeError(
                f"{_ERROR_PREFIX}: {name} must be a string, "
                f"got {type(getattr(self, name)).__name__}"
            )

        # Validate coefficient_to_compute is a known coefficient
        if self.coefficient_to_compute not in all_permutation_coefficients:
            raise ValueError(
                f"{_ERROR_PREFIX}: coefficient_to_compute must be one of "
                f"{sorted(all_permutation_coefficients)}, "
                f"got '{self.coefficient_to_compute}'"
            )

        # Validate that config_of_coefficient is an AnalyzerConfig
        if not isinstance(self.config_of_coefficient, AnalyzerConfig):
            raise TypeError(
                f"{_ERROR_PREFIX}: config_of_coefficient must be an "
                f"AnalyzerConfig (FleissKappaConfig, CohenKappaConfig, "
                f"etc.), got {type(self.config_of_coefficient).__name__}"
            )

        # A test there would never run: pairwise and subset analyses give an
        # interval for each pair or subset, not a test
        if self.config_of_coefficient.hypothesis_test_config is not None:
            raise ValueError(
                f"{_ERROR_PREFIX}: config_of_coefficient has a "
                f"hypothesis_test, but pairwise and subset analyses do not "
                f"run one: they give an interval for each pair or subset. "
                f"Remove hypothesis_test here; to test the whole panel, give "
                f"it to the coefficient's own analyzer config instead (e.g. "
                f"FleissKappaConfig)."
            )

        # Validate subset_k type if provided.
        # Accept int, list, or str ("all"). Detailed validation
        # (values >= 2, no dupes, "all" only) is in SubsetPermutationConfig.
        if self.subset_k is not None:
            if isinstance(self.subset_k, bool):
                raise TypeError(
                    f"{_ERROR_PREFIX}: subset_k must be int, list[int], "
                    f"'all', or None, "
                    f"got {type(self.subset_k).__name__}"
                )
            if not isinstance(self.subset_k, (int, list, str)):
                raise TypeError(
                    f"{_ERROR_PREFIX}: subset_k must be int, list[int], "
                    f"'all', or None, "
                    f"got {type(self.subset_k).__name__}"
                )

        if not isinstance(self.balanced_data_only, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: balanced_data_only must be bool, "
                f"got {type(self.balanced_data_only).__name__}"
            )

        if not isinstance(self.keep_draws, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: keep_draws must be bool, "
                f"got {type(self.keep_draws).__name__}"
            )

        if isinstance(self.max_evaluations, bool) or not isinstance(
            self.max_evaluations, int
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: max_evaluations must be an integer, "
                f"got {type(self.max_evaluations).__name__}"
            )
        if self.max_evaluations < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: max_evaluations must be at least 1, "
                f"got {self.max_evaluations}"
            )

        # Validate bootstrap_mean_config type if provided
        if self.bootstrap_mean_config is not None:
            if not isinstance(
                self.bootstrap_mean_config, PermutationBootstrapMeanConfig
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: bootstrap_mean_config must be "
                    f"PermutationBootstrapMeanConfig or None, "
                    f"got {type(self.bootstrap_mean_config).__name__}"
                )

        # Every interval here is a bootstrap interval. The package does not
        # implement a parametric null for permutation analyses. Refused now,
        # rather than once the analysis has started.
        if self.config_of_coefficient.ci_method == "parametric_null":
            raise ValueError(
                f"{_ERROR_PREFIX}: config_of_coefficient.ci_method="
                f"'parametric_null' is not available for permutation "
                f"analyses: the package does not implement a parametric null "
                f"for them. Use 'percentile' or 'bca'."
            )

        if self.bootstrap_mean_config is not None:
            # The independent mean draws one value from each combination's
            # bootstrap draws, so it needs at least two of them; and BCa's
            # acceleration needs a jackknife over the units the bootstrap
            # resamples, which no jackknife matches here.
            if self.bootstrap_mean_config.method == "independent":
                coc = self.config_of_coefficient
                if coc.n_resamples < 2:
                    raise ValueError(
                        f"{_ERROR_PREFIX}: bootstrap_mean_config method "
                        f"'independent' needs at least 2 draws per "
                        f"combination (config_of_coefficient.n_resamples "
                        f">= 2), but n_resamples={coc.n_resamples}"
                    )
                if coc.ci_method != "percentile":
                    raise ValueError(
                        f"{_ERROR_PREFIX}: bootstrap_mean_config method "
                        f"'independent' needs "
                        f"config_of_coefficient.ci_method='percentile', got "
                        f"'{coc.ci_method}'. BCa's acceleration needs a "
                        f"jackknife that leaves out the units the bootstrap "
                        f"resamples. The independent mean resamples each "
                        f"combination separately and mixes the draws; "
                        f"therefore, the jackknife does not work the same way "
                        f"here. Use 'percentile', or method 'correlated'."
                    )

    # Private helpers -------------------------------------------------------- #

    @classmethod
    def _prepare_dict(cls, data_dict: dict) -> dict:
        """
        Validate inputs and hydrate shared nested configs.

        Does the work that is common to all PermutationConfig children:
        validates that data_dict is a dict, normalizes YAML key aliases,
        and hydrates bootstrap_mean_config from a sub-dict into a
        PermutationBootstrapMeanConfig object.

        Does NOT hydrate config_of_coefficient: that requires knowing
        which AnalyzerConfig subclass to use, which is the child's job.

        Parameters
        ----------
        data_dict : dict
            Raw configuration dict. Mutated in place.

        Returns
        -------
        dict
            The same dict, with bootstrap_mean_config hydrated.

        Raises
        ------
        TypeError
            If data_dict is not a dict.
        ValueError
            If data_dict is None, or holds an unknown key.
        """
        if data_dict is None:
            raise ValueError(
                f"{_ERROR_PREFIX}: _prepare_dict: data_dict must be "
                f"a dictionary. Got None type"
            )
        if not isinstance(data_dict, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: _prepare_dict: data_dict must be "
                f"a dictionary. Got {type(data_dict).__name__}"
            )

        from ...yaml_utils import normalize_yaml_key, refuse_unknown_keys

        # Normalize alias → canonical key
        normalize_yaml_key(data_dict, "bootstrap_mean_config")

        # After the aliases, so 'bootstrap_mean' is accepted
        refuse_unknown_keys(
            data_dict, {f.name for f in fields(cls)}, cls.__name__
        )

        # Hydrate: convert sub-dict to typed config object
        if "bootstrap_mean_config" in data_dict:
            bmc = data_dict["bootstrap_mean_config"]
            if isinstance(bmc, dict):
                data_dict["bootstrap_mean_config"] = (
                    PermutationBootstrapMeanConfig.build_from_dict(bmc)
                )

        return data_dict

    @staticmethod
    def _resolve_config_class(coefficient: str) -> type | None:
        """
        The AnalyzerConfig subclass for a coefficient name, or None if
        unknown.

        The leaf configs are imported here; this prevents
        importing all of the leaf config modules when this module is imported.
        """
        from .brennan_prediger_config import BrennanPredigerConfig
        from .cohen_kappa_config import CohenKappaConfig
        from .conger_kappa_config import CongerKappaConfig
        from .fleiss_kappa_config import FleissKappaConfig
        from .gwet_ac1_config import GwetAC1Config
        from .krippendorff_alpha_config import KrippendorffAlphaConfig
        from .scott_pi_config import ScottPiConfig

        return {
            "cohen_kappa": CohenKappaConfig,
            "scott_pi": ScottPiConfig,
            "conger_kappa": CongerKappaConfig,
            "gwet_ac1": GwetAC1Config,
            "fleiss_kappa": FleissKappaConfig,
            "brennan_prediger": BrennanPredigerConfig,
            "krippendorff_alpha": KrippendorffAlphaConfig,
        }.get(coefficient)

    # Public API ------------------------------------------------------------- #

    @classmethod
    @abstractmethod
    def build_from_dict(cls, data_dict: dict) -> PermutationConfig:
        """
        Build a config from a plain dictionary.

        Abstract: each child calls ``cls._prepare_dict(data_dict)`` for the
        shared work, then turns config_of_coefficient into the right
        AnalyzerConfig subclass (which only the child class knows).

        Parameters
        ----------
        data_dict : dict
            Configuration as plain Python types. Mutated in place.

        Returns
        -------
        PermutationConfig
            Instantiated config object with validation applied.
        """
        # Just an extra precaution to ensure proper inheritance of the
        # abstract method.
        raise NotImplementedError(
            f"{_ERROR_PREFIX}: build_from_dict() must be implemented by "
            f"subclass"
        )

    @classmethod
    def build_from_yaml(cls, path: str) -> PermutationConfig:
        """
        Load configuration from a YAML file.

        Reads the file and delegates to ``build_from_dict``, which
        normalizes aliases, refuses unknown keys, and turns the nested
        ``bootstrap_mean`` entry into its config object; children also turn
        ``config_of_coefficient`` into its config.
        Children that implement ``build_from_dict`` get
        correct dispatch via ``cls`` without overriding this method.

        Parameters
        ----------
        path : str
            Path to YAML file.

        Returns
        -------
        PermutationConfig
            Instantiated config object with validation applied.

        Raises
        ------
        FileNotFoundError
            If the YAML file does not exist.
        TypeError
            If the file does not hold a mapping, or configuration values have
            the wrong type.
        ValueError
            If the file is empty, contains unknown keys, or configuration
            values fail validation.
        """
        import yaml

        with open(path, "r", encoding="utf-8") as f:
            data_dict = yaml.safe_load(f)

        # Uses the build_from_dict defined by the child classes
        return cls.build_from_dict(data_dict)

    def summary(self) -> dict:
        """
        Return configuration including nested coefficient config.

        Returns
        -------
        dict
            Keys: coefficient_to_compute, subset_k, balanced_data_only,
            keep_draws, max_evaluations, config_of_coefficient (nested
            summary), bootstrap_mean_config (nested summary or None).
        """
        result = {
            "coefficient_to_compute": self.coefficient_to_compute,
            "subset_k": self.subset_k,
            "balanced_data_only": self.balanced_data_only,
            "keep_draws": self.keep_draws,
            "max_evaluations": self.max_evaluations,
            "config_of_coefficient": self.config_of_coefficient.summary(),
            "bootstrap_mean_config": (
                self.bootstrap_mean_config.summary()
                if self.bootstrap_mean_config is not None
                else None
            ),
        }
        return result
