"""Base configuration for all inter-rater agreement analyzers."""

from __future__ import annotations

from dataclasses import dataclass, fields
from typing import TYPE_CHECKING, ClassVar

if TYPE_CHECKING:
    from ...injectors.configs import InjectorConfig
    from .convergence_test_config import ConvergenceTestConfig
    from .hypothesis_test_configs import HypothesisTestConfig

_ERROR_PREFIX = "[AnalyzerConfig] Error"
_WARNING_PREFIX = "[AnalyzerConfig] Warning"
_TEST_NEEDS_A_COEFFICIENT = (
    "a hypothesis test needs the config of one coefficient, such as "
    "FleissKappaConfig;"
)


@dataclass(frozen=True, kw_only=True)
class AnalyzerConfig:
    """
    I am the base configuration for all inter-rater agreement analyzers.

    Every analyzer needs these decisions: how many bootstrap resamples, what
    confidence level, which confidence-interval (CI) method, and what random
    seed for reproducibility. I validate these choices upfront so they're
    documented in YAML and auditable in every analysis.

    There is currently a placeholder for convergence diagnostics, the ability
    to verify that your n_resamples is large enough that CI bounds have
    stabilized.

    My summary includes the package version, for reproducibility.

    Attributes
    ----------
    n_resamples : int, default 1000
        Number of bootstrap draws to take. Higher is more stable but slower.
    alpha : float, default 0.05
        Significance level. For alpha=0.05, a 95% interval.
    random_state : int, default 42
        Random seed for reproducibility. None is refused, so every run can
        be reproduced.
    ci_method : str, default "percentile"
        Method for computing confidence interval: "percentile", "bca"
        (bias-corrected and accelerated), or "parametric_null" (Fleiss,
        Cohen and Scott only; the other configs refuse it).
    convergence_test_config : ConvergenceTestConfig | None, default None
        Convergence diagnostics are not supported in this version yet, so
        anything but None is refused when the config is built. The field
        stays so that configs carrying ``convergence_test: null`` load
        (``convergence_test`` is accepted in YAML as an alias).
    hypothesis_test_config : HypothesisTestConfig | None, default None
        The hypothesis test, one leaf per tester_method; None means no
        test. Built for COEFFICIENT_NAME, so only a coefficient's config
        takes one.
    injection : tuple[InjectorConfig, ...] | None, default None
        Injection pipeline: a sequence of injection steps applied to
        the Ratings before analysis. Each step adds synthetic raters.
        Steps are applied in order (chaining). None means no injection.
        Accepts a single InjectorConfig, a list, or a tuple; all are
        normalized to a tuple in __post_init__.
        In YAML, this is a list of dicts, each with a ``type`` key that
        dispatches to the appropriate injector config class.
    """

    # The coefficient a leaf config is for; empty on the abstract configs,
    # which take no hypothesis test
    COEFFICIENT_NAME: ClassVar[str] = ""

    # Attribute declarations
    # Populated at this level
    n_resamples: int = 1000
    alpha: float = 0.05
    random_state: int = 42
    ci_method: str = "percentile"
    convergence_test_config: ConvergenceTestConfig | None = None
    hypothesis_test_config: HypothesisTestConfig | None = None
    injection: tuple[InjectorConfig, ...] | None = None

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate configuration after construction."""

        # Check that numeric fields are not fed as booleans.
        # bool is a subclass of int (PEP 285); True would pass the int
        # check
        for name in ("n_resamples", "alpha", "random_state"):
            if isinstance(getattr(self, name), bool):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} cannot be bool, "
                    f"got {type(getattr(self, name)).__name__}"
                )

        # Validate n_resamples
        if not isinstance(self.n_resamples, int):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_resamples must be int, "
                f"got {type(self.n_resamples).__name__}"
            )
        if self.n_resamples < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_resamples must be >= 1, got {self.n_resamples}"
            )

        # Validate alpha
        if not isinstance(self.alpha, (int, float)):
            raise TypeError(
                f"{_ERROR_PREFIX}: alpha must be float, "
                f"got {type(self.alpha).__name__}"
            )
        if not (0 < self.alpha < 1):
            raise ValueError(
                f"{_ERROR_PREFIX}: alpha must be in (0, 1), "
                f"got {self.alpha}"
            )

        # Validate random_state: no None, so every run can be reproduced
        if not isinstance(self.random_state, int):
            raise TypeError(
                f"{_ERROR_PREFIX}: random_state must be an int (default 42) "
                f"so the run can be reproduced, "
                f"got {type(self.random_state).__name__}"
            )
        if self.random_state < 0:
            raise ValueError(
                f"{_ERROR_PREFIX}: random_state must be non-negative, got "
                f"{self.random_state}. NumPy's random generator takes seeds of "
                f"0 or more."
            )

        # Validate ci_method
        if not isinstance(self.ci_method, str):
            raise TypeError(
                f"{_ERROR_PREFIX}: ci_method must be a string, "
                f"got {type(self.ci_method).__name__}"
            )

        if self.ci_method not in {"percentile", "bca", "parametric_null"}:
            raise ValueError(
                f"{_ERROR_PREFIX}: ci_method must be 'percentile', 'bca', or "
                f"'parametric_null', got '{self.ci_method}'"
            )

        # Validate convergence_test_config type
        if self.convergence_test_config is not None:
            from .convergence_test_config import ConvergenceTestConfig

            if not isinstance(
                self.convergence_test_config, ConvergenceTestConfig
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: convergence_test_config must be "
                    f"ConvergenceTestConfig or None, "
                    f"got {type(self.convergence_test_config).__name__}"
                )
            # Refused here, not in estimate(): a permutation analysis and
            # hypothesis_test() never reach that check, so they ran and
            # ignored the setting.
            raise ValueError(
                f"{_ERROR_PREFIX}: convergence_test_config is not supported "
                f"in this version yet. Set convergence_test: null in YAML, "
                f"or leave convergence_test_config as None."
            )

        # Validate hypothesis_test_config: its type, and that it was built
        # for my coefficient
        if self.hypothesis_test_config is not None:
            from .hypothesis_test_configs import HypothesisTestConfig

            if not isinstance(self.hypothesis_test_config, HypothesisTestConfig):
                raise TypeError(
                    f"{_ERROR_PREFIX}: hypothesis_test_config must be "
                    f"HypothesisTestConfig or None, "
                    f"got {type(self.hypothesis_test_config).__name__}"
                )
            if not self.COEFFICIENT_NAME:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {_TEST_NEEDS_A_COEFFICIENT} "
                    f"{type(self).__name__} is not one."
                )
            tested = self.hypothesis_test_config.coefficient_name
            if tested != self.COEFFICIENT_NAME:
                raise ValueError(
                    f"{_ERROR_PREFIX}: hypothesis_test_config is for "
                    f"{tested}, but this config is for "
                    f"{self.COEFFICIENT_NAME}."
                )

        # Normalize and validate injection
        if self.injection is not None:
            from ...injectors.configs import InjectorConfig

            # Normalize: single config → tuple, list → tuple
            if isinstance(self.injection, InjectorConfig):
                object.__setattr__(
                    self, "injection", (self.injection,)
                )
            elif isinstance(self.injection, list):
                object.__setattr__(
                    self, "injection", tuple(self.injection)
                )

            # Validate type is tuple after normalization
            if not isinstance(self.injection, tuple):
                raise TypeError(
                    f"{_ERROR_PREFIX}: injection must be a tuple, list, "
                    f"or single InjectorConfig (or None), "
                    f"got {type(self.injection).__name__}"
                )

            # Validate non-empty
            if len(self.injection) == 0:
                raise ValueError(
                    f"{_ERROR_PREFIX}: injection cannot be empty. "
                    f"Provide at least one injection step, or None "
                    f"to skip injection."
                )

            # Validate each element
            for i, step in enumerate(self.injection):
                if not isinstance(step, InjectorConfig):
                    raise TypeError(
                        f"{_ERROR_PREFIX}: injection[{i}] must be "
                        f"an InjectorConfig, "
                        f"got {type(step).__name__}"
                    )

    # Subclass helpers -------------------------------------------------------- #

    def _warn_parametric_null(self) -> None:
        """
        Warn that ``ci_method='parametric_null'`` is a reproduction tool.

        **Not called from __post_init__.** Only the three configs whose
        coefficient has a published closed-form null variance call this:
        Fleiss, Cohen and Scott. The other five reject ``parametric_null``
        outright, and they do it *after* calling ``super().__post_init__()``.

        It fires at config construction rather than when the interval
        appears, because this is the moment the choice was made and the
        moment the caller still knows which parameter to change. The interval
        warns again when it is built, in different words: by then the useful
        thing to say is what the width is scaled as, not where the knob lives.
        """
        import warnings

        warnings.warn(
            f"{_WARNING_PREFIX}: ci_method='parametric_null' builds the "
            f"interval from the variance under H0: coefficient = 0, which is "
            f"the right variance for a hypothesis test and the wrong one for an "
            f"interval around a non-zero estimate. It is here so that such an "
            f"interval can be reproduced or compared against. "
            f"For reporting uncertainty, set ci_method='percentile' or "
            f"'bca'.",
            UserWarning,
            stacklevel=4,
        )

    # Public API ------------------------------------------------------------- #

    @classmethod
    def build_from_dict(cls, data_dict: dict) -> AnalyzerConfig:
        """
        Build a config from a plain dictionary.

        Normalizes YAML key aliases and hydrates nested objects.
        Hydration here means converting a plain sub-dict into its typed
        config object (e.g. a ``hypothesis_test`` dict becomes a
        ``HypothesisTestConfig``).

        Parameters
        ----------
        data_dict : dict
            Configuration as plain Python types. Mutated in place
            (alias keys are renamed, nested sub-dicts are replaced
            with hydrated config objects).

        Returns
        -------
        AnalyzerConfig
            Instantiated config object with validation applied.

        Raises
        ------
        TypeError
            If data_dict is not a dict, or it holds a key removed in 2.1.0
            (weights_type, custom_weights_path).
        ValueError
            If data_dict is None, holds an unknown key, or configuration
            values fail validation.

        Examples
        --------
        >>> from interrater import CohenKappaConfig
        >>> config = CohenKappaConfig.build_from_dict(
        ...     {"n_resamples": 2000, "alpha": 0.05}
        ... )
        """
        if data_dict is None:
            raise ValueError(
                f"{_ERROR_PREFIX}: build_from_dict: data_dict must be "
                f"a dictionary. Got None type"
            )
        if not isinstance(data_dict, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: build_from_dict: data_dict must be "
                f"a dictionary. Got {type(data_dict).__name__}"
            )

        # Checked here, not in build_from_yaml, so that a config nested
        # inside a pairwise or subset config gets the same message.
        removed = sorted(set(data_dict) & {"weights_type", "custom_weights_path"})
        if removed:
            raise TypeError(
                f"{_ERROR_PREFIX}: build_from_dict: {removed} were removed "
                f"in 2.1.0. Weights are declared in the semantics file "
                f"instead: categories kind 'ordered' with 'weighting', or "
                f"kind 'weighted' with 'weights' or 'weights_file'. Delete "
                f"these lines from your config."
            )

        from ...yaml_utils import normalize_yaml_key, refuse_unknown_keys
        from .hypothesis_test_configs import HypothesisTestConfig

        # Normalize alias → canonical key
        normalize_yaml_key(data_dict, "hypothesis_test_config")
        normalize_yaml_key(data_dict, "convergence_test_config")

        # After the aliases, so 'hypothesis_test' is accepted; checked here,
        # not only in build_from_yaml, so a config nested in a pairwise or
        # subset config gets the same message.
        refuse_unknown_keys(data_dict, {f.name for f in fields(cls)}, cls.__name__)

        # The nested configs are built here, before cls() runs, so their
        # errors get this class's prefix in front, as cls()'s own errors do
        outer = f"[{cls.__name__}] Error"

        # Hydrate: convert sub-dict to typed config object
        if "hypothesis_test_config" in data_dict:
            ht_data = data_dict["hypothesis_test_config"]
            if isinstance(ht_data, dict):
                if not cls.COEFFICIENT_NAME:
                    raise ValueError(
                        f"{outer}: {_TEST_NEEDS_A_COEFFICIENT} "
                        f"{cls.__name__} is not one."
                    )
                # The test config is built for my coefficient, which picks
                # the leaf from tester_method and checks they go together
                try:
                    data_dict["hypothesis_test_config"] = (
                        HypothesisTestConfig.build_from_dict(
                            ht_data, cls.COEFFICIENT_NAME
                        )
                    )
                except (TypeError, ValueError) as error:
                    raise type(error)(f"{outer}: {error}") from error

        # Hydrate injection steps: dict or list of dicts → tuple of InjectorConfigs
        if "injection" in data_dict:
            inj = data_dict["injection"]
            # Normalize single dict → list (YAML shorthand for one step)
            if isinstance(inj, dict):
                inj = [inj]
            if isinstance(inj, list) and len(inj) > 0 and isinstance(inj[0], dict):
                from ...injectors.registry import hydrate_injection_step

                try:
                    data_dict["injection"] = tuple(
                        hydrate_injection_step(step) for step in inj
                    )
                except (TypeError, ValueError) as error:
                    raise type(error)(f"{outer}: {error}") from error

        return cls(**data_dict)

    @classmethod
    def build_from_yaml(cls, path: str) -> AnalyzerConfig:
        """
        Load configuration from a YAML file.

        This method reads the file and then delegates to ``build_from_dict``,
        which normalizes aliases, refuses unknown keys, and turns the nested
        ``hypothesis_test`` and ``injection`` entries into their config
        objects.

        Parameters
        ----------
        path : str
            Path to YAML file containing analyzer configuration.

        Returns
        -------
        AnalyzerConfig
            Instantiated config object with validation applied.

        Raises
        ------
        FileNotFoundError
            If the YAML file does not exist.
        TypeError
            If the file does not hold a mapping, or it holds a key removed in
            2.1.0 (weights_type, custom_weights_path).
        ValueError
            If the file is empty, contains unknown keys, or configuration
            values fail validation.

        Examples
        --------
        >>> from interrater import FleissKappaConfig
        >>> config = FleissKappaConfig.build_from_yaml(
        ...     "example_data/SR1_OSF2018/SR1_prelim_analyzer_config.yaml"
        ... )
        """
        import yaml

        with open(path, "r", encoding="utf-8") as f:
            data_dict = yaml.safe_load(f)

        return cls.build_from_dict(data_dict)

    def summary(self) -> dict:
        """
        Return configuration as a dictionary for documentation and audit.

        Returns
        -------
        dict
            Plain-type representation of all configuration fields, including
            package version for reproducibility.
        """
        result = {
            "n_resamples": self.n_resamples,
            "alpha": self.alpha,
            "random_state": self.random_state,
            "ci_method": self.ci_method,
        }

        if self.convergence_test_config is not None:
            result["convergence_test"] = self.convergence_test_config.summary()

        if self.hypothesis_test_config is not None:
            result["hypothesis_test"] = self.hypothesis_test_config.summary()

        if self.injection is not None:
            result["injection"] = [
                step.summary() for step in self.injection
            ]

        # Add package version to audit trail for reproducibility
        try:
            from ... import __version__

            result["_package_version"] = __version__
        except ImportError:
            result["_package_version"] = "unknown"

        return result
