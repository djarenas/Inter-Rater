"""Base hypothesis tester."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import TYPE_CHECKING, ClassVar

if TYPE_CHECKING:
    from ..analyzer import Analyzer
    from ..configs.hypothesis_test_configs import HypothesisTestConfig
    from ...intermediates.results.hypothesis_test_results import (
        HypothesisTestResult,
    )


class HypothesisTester(ABC):
    """
    I run one hypothesis test on an analyzer's ratings and return its result.

    Build me with ``HypothesisTester.build(analyzer, config)``, which picks
    the leaf for the config's tester_method. ``run()`` takes the same steps
    for every test: point, null, p-value, decision, result.
    """

    # Set by each leaf
    TESTER_METHOD: ClassVar[str]
    CONFIG_CLASS: ClassVar[type]
    RESULT_CLASS: ClassVar[type]
    # Chance models whose coefficient is 0 under this null
    ZERO_FOR: ClassVar[frozenset[str]]
    # H₀ in words, printed for a coefficient outside ZERO_FOR
    _NULL_WORDS: ClassVar[str] = ""

    # Every leaf, by its tester_method; filled by __init_subclass__
    _LEAVES: ClassVar[dict[str, type[HypothesisTester]]] = {}

    def __init_subclass__(cls, **kwargs) -> None:
        """Register a leaf, after checking its config, result and ZERO_FOR."""
        super().__init_subclass__(**kwargs)
        if "TESTER_METHOD" not in cls.__dict__:
            return
        for name in ("CONFIG_CLASS", "RESULT_CLASS"):
            other = getattr(cls, name, None)
            if getattr(other, "TESTER_METHOD", None) != cls.TESTER_METHOD:
                raise TypeError(
                    f"[HypothesisTester] Error: {cls.__name__}.{name} must "
                    f"be the {cls.TESTER_METHOD} class, got {other!r}."
                )
        if not isinstance(getattr(cls, "ZERO_FOR", None), frozenset):
            raise TypeError(
                f"[HypothesisTester] Error: {cls.__name__} sets "
                f"TESTER_METHOD but not ZERO_FOR."
            )
        HypothesisTester._LEAVES[cls.TESTER_METHOD] = cls

    @classmethod
    def build(
        cls, analyzer: Analyzer, config: HypothesisTestConfig
    ) -> HypothesisTester:
        """The leaf tester for ``config``, checked against ``analyzer``."""
        leaf = cls._LEAVES.get(getattr(config, "TESTER_METHOD", None))
        if leaf is None:
            raise TypeError(
                f"[HypothesisTester] Error: config must be a hypothesis test "
                f"config, got {type(config).__name__}."
            )
        return leaf(analyzer, config)

    def __init__(
        self, analyzer: Analyzer, config: HypothesisTestConfig
    ) -> None:
        """Check the config and the data. Nothing is computed yet."""
        prefix = self._error_prefix
        if "TESTER_METHOD" not in type(self).__dict__:
            raise TypeError(f"{prefix}: {type(self).__name__} is abstract.")
        if not isinstance(config, self.CONFIG_CLASS):
            raise TypeError(
                f"{prefix}: config must be a {self.CONFIG_CLASS.__name__}, "
                f"got {type(config).__name__}."
            )
        if config.coefficient_name != analyzer._COEFFICIENT_KEY:
            raise ValueError(
                f"{prefix}: the config is for {config.coefficient_name}, "
                f"but the analyzer computes {analyzer._COEFFICIENT_KEY}."
            )
        self._analyzer = analyzer
        self._config = config
        self._check_data()

    # Public API ------------------------------------------------------------- #

    def run(self) -> HypothesisTestResult:
        """Test, and return the result."""
        point = self._point()
        null = self._null_distribution()
        p_value = self._p_value(point, null)
        return self._result(point, null, p_value, self._reject(p_value))

    # Private helpers -------------------------------------------------------- #

    @property
    def _error_prefix(self) -> str:
        return f"[{type(self).__name__}] Error"

    def _check_data(self) -> None:
        """Refuse data this test cannot use. Nothing by default."""

    def _point(self) -> float:
        """The analyzer's coefficient on its ratings; NaN is refused."""
        analyzer = self._analyzer
        point = analyzer._estimate_from_input(analyzer.estimator_input)
        analyzer._refuse_undefined_point(point)
        return float(point)

    def _reject(self, p_value: float) -> bool:
        return bool(p_value < self._config.alpha)

    def _null_statement(self, null) -> str:
        """
        "H₀: <coefficient> = 0" when this null makes the coefficient 0;
        otherwise H₀ in words, with the null mean.
        """
        from ...intermediates.results.analyzer_results import (
            result_class_for,
        )

        result_class = result_class_for(self._config.coefficient_name)
        tested = result_class.PRINTED_NAME
        weights = self._analyzer._weights_kind()
        if weights != "identity":
            tested += f" ({weights} weights)"
        if result_class.CHANCE_MODEL in self.ZERO_FOR:
            return f"H₀: {tested} = 0"
        return (
            f"H₀: {self._NULL_WORDS} ({tested} null mean "
            f"{self._null_center(null):.3f})"
        )

    def _shared_fields(self, point, null, p_value, reject) -> dict:
        """The fields every result has."""
        return {
            "null_hypothesis": self._null_statement(null),
            "coefficient_name": self._config.coefficient_name,
            "weights_type": self._analyzer._weights_kind(),
            "weight_matrix": self._analyzer._weight_matrix(),
            "point_estimate": point,
            "alternative": self._config.alternative,
            "alpha": self._config.alpha,
            "p_value": p_value,
            "reject_null": reject,
        }

    @abstractmethod
    def _null_distribution(self):
        """The coefficient's distribution under H₀."""

    @abstractmethod
    def _null_center(self, null) -> float:
        """The mean of the null distribution."""

    @abstractmethod
    def _p_value(self, point: float, null) -> float:
        """The p-value of point against null, for the alternative."""

    @abstractmethod
    def _result(self, point, null, p_value, reject) -> HypothesisTestResult:
        """Build my RESULT_CLASS."""
