"""Base configuration for hypothesis tests."""

from __future__ import annotations

from dataclasses import dataclass, fields
from typing import ClassVar

from ...coefficient_support import ALL_COEFFICIENTS

_ALTERNATIVES = ("greater", "less", "two-sided")
_DEFAULT_TESTER_METHOD = "within_rater_shuffle"


@dataclass(frozen=True, kw_only=True)
class HypothesisTestConfig:
    """
    I am the base of the hypothesis test configs, one leaf per tester.

    Build me with ``build_from_dict``, which picks the leaf from
    ``tester_method``.

    Attributes
    ----------
    coefficient_name : str
        The coefficient to test, e.g. "fleiss_kappa". The analyzer config
        passes its own.
    alternative : str, default "greater"
        "greater", "less" or "two-sided".
    alpha : float, default 0.05
        Significance level, in (0, 1).
    """

    # Set by each leaf
    TESTER_METHOD: ClassVar[str]
    SUPPORTED_COEFFICIENTS: ClassVar[frozenset[str]]
    # Why a coefficient outside SUPPORTED_COEFFICIENTS is refused
    _SUPPORT_REASON: ClassVar[str] = ""
    # Hidden fields the leaf refuses, each with the reason
    _NOT_APPLICABLE: ClassVar[dict[str, str]] = {}

    # Every leaf, by its tester_method; filled by __init_subclass__
    _LEAVES: ClassVar[dict[str, type[HypothesisTestConfig]]] = {}

    # Attribute declarations
    # Populated at this level
    coefficient_name: str
    alternative: str = "greater"
    alpha: float = 0.05

    # Constructor ------------------------------------------------------------ #

    def __init_subclass__(cls, **kwargs) -> None:
        """Register a leaf, and refuse one that declares no coefficients."""
        super().__init_subclass__(**kwargs)
        if "TESTER_METHOD" not in cls.__dict__:
            return
        if not isinstance(
            getattr(cls, "SUPPORTED_COEFFICIENTS", None), frozenset
        ):
            raise TypeError(
                f"[HypothesisTestConfig] Error: {cls.__name__} sets "
                f"TESTER_METHOD but not SUPPORTED_COEFFICIENTS."
            )
        HypothesisTestConfig._LEAVES[cls.TESTER_METHOD] = cls

    def __post_init__(self) -> None:
        """Validate the shared fields, the hidden ones and the coefficient."""
        if "TESTER_METHOD" not in type(self).__dict__:
            raise TypeError(
                f"{self._error_prefix}: {type(self).__name__} is abstract. "
                f"Use HypothesisTestConfig.build_from_dict with a "
                f"tester_method, one of {sorted(self._LEAVES)}."
            )
        for name in ("coefficient_name", "alternative"):
            if not isinstance(getattr(self, name), str):
                raise TypeError(
                    f"{self._error_prefix}: {name} must be a string, "
                    f"got {type(getattr(self, name)).__name__}."
                )
        if self.alternative not in _ALTERNATIVES:
            raise ValueError(
                f"{self._error_prefix}: alternative must be one of "
                f"{list(_ALTERNATIVES)}, got {self.alternative!r}."
            )
        # bool is a subclass of int, so True would pass as 1
        if isinstance(self.alpha, bool) or not isinstance(
            self.alpha, (int, float)
        ):
            raise TypeError(
                f"{self._error_prefix}: alpha must be a number, "
                f"got {type(self.alpha).__name__}."
            )
        if not 0 < self.alpha < 1:
            raise ValueError(
                f"{self._error_prefix}: alpha must be in (0, 1), "
                f"got {self.alpha}."
            )
        self._refuse_not_applicable()
        self._check_coefficient()

    # Public API ------------------------------------------------------------- #

    @classmethod
    def build_from_dict(
        cls, data_dict: dict, coefficient_name: str
    ) -> HypothesisTestConfig:
        """
        Build the leaf that ``tester_method`` names.

        Without ``tester_method``, a leaf builds itself and the base builds
        ``within_rater_shuffle``.

        Raises
        ------
        TypeError
            If ``data_dict`` is not a mapping.
        ValueError
            For an unknown ``tester_method`` or key, or the ``method`` and
            ``scheme`` keys replaced in 2.3.0.
        """
        from ....yaml_utils import refuse_unknown_keys

        prefix = "[HypothesisTestConfig] Error"
        if not isinstance(data_dict, dict):
            raise TypeError(
                f"{prefix}: expected a mapping, "
                f"got {type(data_dict).__name__}."
            )
        data = dict(data_dict)
        replaced = sorted(key for key in ("method", "scheme") if key in data)
        if replaced:
            verb = "was" if len(replaced) == 1 else "were"
            raise ValueError(
                f"{prefix}: {replaced} {verb} replaced in 2.3.0 by "
                f"tester_method, which names the test: one of "
                f"{sorted(cls._LEAVES)}."
            )
        default = cls.__dict__.get("TESTER_METHOD", _DEFAULT_TESTER_METHOD)
        tester_method = data.pop("tester_method", default)
        leaf = cls._LEAVES.get(tester_method)
        valid = sorted(
            name for name, c in cls._LEAVES.items() if issubclass(c, cls)
        )
        if leaf is None:
            raise ValueError(
                f"{prefix}: unknown tester_method {tester_method!r}; "
                f"expected one of {valid}."
            )
        if not issubclass(leaf, cls):
            raise ValueError(
                f"{prefix}: tester_method {tester_method!r} does not build "
                f"a {cls.__name__}; expected one of {valid}."
            )
        # Hidden fields go on to the constructor, which gives the reason
        hidden = set(leaf._NOT_APPLICABLE)
        refuse_unknown_keys(
            {k: v for k, v in data.items() if k not in hidden},
            ({f.name for f in fields(leaf)} - {"coefficient_name"} - hidden)
            | {"tester_method"},
            leaf.__name__,
        )
        return leaf(coefficient_name=coefficient_name, **data)

    @classmethod
    def build_from_yaml(
        cls, path: str, coefficient_name: str
    ) -> HypothesisTestConfig:
        """Read a YAML file and build from it, as ``build_from_dict``."""
        import yaml

        with open(path, "r", encoding="utf-8") as f:
            data_dict = yaml.safe_load(f)
        return cls.build_from_dict(data_dict, coefficient_name)

    def summary(self) -> dict:
        """My settings as a plain dict, with tester_method first."""
        result = {"tester_method": self.TESTER_METHOD}
        for f in fields(self):
            if f.name not in self._NOT_APPLICABLE:
                result[f.name] = getattr(self, f.name)
        return result

    # Private helpers -------------------------------------------------------- #

    @property
    def _error_prefix(self) -> str:
        return f"[{type(self).__name__}] Error"

    def _refuse_not_applicable(self) -> None:
        """Refuse a hidden field that was set, with the leaf's reason."""
        for name, reason in self._NOT_APPLICABLE.items():
            if getattr(self, name) is not None:
                raise ValueError(
                    f"{self._error_prefix}: {name} does not apply to "
                    f"tester_method: {self.TESTER_METHOD}. {reason}"
                )

    def _check_coefficient(self) -> None:
        """
        Refuse a coefficient this test does not support.

        Leaves declare SUPPORTED_COEFFICIENTS; do not override this.
        """
        name = self.coefficient_name
        if name not in ALL_COEFFICIENTS:
            raise ValueError(
                f"{self._error_prefix}: hypothesis tests take one of "
                f"{sorted(ALL_COEFFICIENTS)}, got {name!r}."
            )
        if name in self.SUPPORTED_COEFFICIENTS:
            return
        others = sorted(
            method for method, leaf in self._LEAVES.items()
            if name in leaf.SUPPORTED_COEFFICIENTS
        )
        raise ValueError(
            f"{self._error_prefix}: tester_method: {self.TESTER_METHOD} "
            f"takes only {sorted(self.SUPPORTED_COEFFICIENTS)}"
            f"{'; ' + self._SUPPORT_REASON if self._SUPPORT_REASON else '.'} "
            f"For {name}, use one of {others}."
        )
