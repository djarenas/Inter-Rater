"""Base configuration for all rater injectors."""

from __future__ import annotations

from dataclasses import dataclass, fields

from ...yaml_utils import refuse_unknown_keys



@dataclass(frozen=True, kw_only=True)
class InjectorConfig:
    """
    I am the base configuration for rater injection strategies.

    I hold the fields every injector needs. Leaf configs inherit me and add
    their own (prevalences, source raters, noise rate, and so on).

    I am frozen: once built, nothing changes. The injector reads me but
    never writes me. My ``summary()`` includes the package version, for the
    audit trail.

    Attributes
    ----------
    n_new_raters : int
        How many synthetic raters to inject. Each draws independently.
    random_state : int, default 42
        Seed for reproducibility, as in every other config. None is refused,
        so every run can be reproduced. Every injector uses this, mixed with
        its position in the pipeline, to initialise its RNG.
    """

    n_new_raters: int = 1
    random_state: int = 42

    # Constructor ------------------------------------------------------------ #

    @property
    def _error_prefix(self) -> str:
        """The start of every error, naming the concrete config class."""
        return f"[{type(self).__name__}] Error"

    def __post_init__(self) -> None:
        """Validate base fields."""
        # n_new_raters: positive int, no bools
        if isinstance(self.n_new_raters, bool) or not isinstance(
            self.n_new_raters, int
        ):
            raise TypeError(
                f"{self._error_prefix}: n_new_raters must be int, "
                f"got {type(self.n_new_raters).__name__}"
            )
        if self.n_new_raters < 1:
            raise ValueError(
                f"{self._error_prefix}: n_new_raters must be >= 1, "
                f"got {self.n_new_raters}"
            )

        # random_state: int, no None (every run can be reproduced), no bools
        if isinstance(self.random_state, bool) or not isinstance(
            self.random_state, int
        ):
            raise TypeError(
                f"{self._error_prefix}: random_state must be an int (default 42) "
                f"so the run can be reproduced, "
                f"got {type(self.random_state).__name__}"
            )
        if self.random_state < 0:
            raise ValueError(
                f"{self._error_prefix}: random_state must be non-negative, "
                f"got {self.random_state}"
            )

    # Public API ------------------------------------------------------------- #

    @classmethod
    def build_from_dict(cls, data_dict: dict) -> InjectorConfig:
        """
        Build a config from a plain dictionary.

        Refuses unknown keys, then calls ``cls(**data_dict)`` so each
        config validates its own fields. Child classes that need YAML
        lists turned into tuples override this and then call
        ``super().build_from_dict``.

        Parameters
        ----------
        data_dict : dict
            Configuration as plain Python types.

        Returns
        -------
        InjectorConfig
            Instantiated config object with validation applied.

        Raises
        ------
        TypeError
            If data_dict is not a dict.
        ValueError
            If data_dict is None or configuration values fail
            validation.

        Examples
        --------
        >>> config = DistributionInjectorConfig.build_from_dict(
        ...     {"prevalences": [0.5, 0.3, 0.2], "n_new_raters": 2}
        ... )
        """
        prefix = f"[{cls.__name__}] Error"
        if data_dict is None:
            raise ValueError(
                f"{prefix}: build_from_dict: data_dict must be "
                f"a dictionary. Got None type"
            )
        if not isinstance(data_dict, dict):
            raise TypeError(
                f"{prefix}: build_from_dict: data_dict must be "
                f"a dictionary. Got {type(data_dict).__name__}"
            )

        # Checked here, not only in build_from_yaml, so that an injection
        # step inside an analyzer config gets the same message.
        refuse_unknown_keys(data_dict, {f.name for f in fields(cls)}, cls.__name__)

        return cls(**data_dict)

    @classmethod
    def build_from_yaml(cls, path: str) -> InjectorConfig:
        """
        Load configuration from a YAML file.

        Reads the file and passes it to ``build_from_dict``, which refuses
        unknown keys.

        Parameters
        ----------
        path : str
            Path to YAML file containing injector configuration.

        Returns
        -------
        InjectorConfig
            Instantiated config object with validation applied.

        Raises
        ------
        FileNotFoundError
            If the YAML file does not exist.
        ValueError
            If the YAML contains unknown keys, or configuration values fail
            validation.

        Examples
        --------
        >>> config = ExtremalInjectorConfig.build_from_yaml(
        ...     "example_data/SR1_OSF2018/SR1_prelim_extremal_injector_config.yaml"
        ... )
        """
        import yaml

        with open(path) as f:
            data_dict = yaml.safe_load(f)

        return cls.build_from_dict(data_dict)

    def summary(self) -> dict:
        """
        Return configuration as a dictionary for documentation and audit.

        Child classes extend it with their own fields, starting from
        ``super().summary()``.

        Returns
        -------
        dict
            Plain-type representation of all configuration fields,
            including package version for reproducibility.
        """
        result = {
            "n_new_raters": self.n_new_raters,
            "random_state": self.random_state,
        }

        # Add package version to audit trail for reproducibility
        try:
            from ... import __version__

            result["_package_version"] = __version__
        except ImportError:
            result["_package_version"] = "unknown"

        return result
