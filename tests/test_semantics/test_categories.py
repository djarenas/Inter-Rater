"""
Tests for the Categories hierarchy.

Categories own K -- the number of responses a rater was allowed to give.
They are the foundation of the data-object chain: every RatingsSemantics
holds one, and every Ratings validates against it.

Three subclasses:
- UnorderedCategories: nominal, no distances, every disagreement equally wrong.
- OrderedCategories: ranked scale, distances derived from position.
- WeightedCategories: distances supplied as an explicit matrix.

The base class (Categories) is abstract; its shared validation is tested
through UnorderedCategories, the simplest concrete subclass.

The build_categories factory dispatches a plain dict to the right subclass,
which is the path YAML declarations take.
"""

import numpy as np
import pytest
import yaml

from interrater.semantics.categories import (
    UnorderedCategories,
    OrderedCategories,
    WeightedCategories,
    build_categories,
)

from .conftest import TWO_CAT_NAMES, THREE_CAT_NAMES


# -- Base validation (tested through UnorderedCategories) -------------------- #


class TestCategoriesBaseValidation:
    """Shared validation inherited by every subclass."""

    def test_fewer_than_two_names(self):
        """A single category cannot produce agreement or disagreement."""
        with pytest.raises(ValueError, match="at least 2"):
            UnorderedCategories(("only_one",))

    def test_empty_names(self):
        """Zero categories is not a rating task."""
        with pytest.raises(ValueError, match="at least 2"):
            UnorderedCategories(())

    def test_127_categories_accepted(self):
        """The most a category position stored as int8 can hold."""
        cats = UnorderedCategories([f"c{i}" for i in range(127)])
        assert cats.n_categories == 127

    def test_more_than_127_categories_refused(self):
        """Position 128 and up would not fit the int8 the ratings use."""
        with pytest.raises(ValueError, match="at most 127 categories, got 128"):
            UnorderedCategories([f"c{i}" for i in range(128)])

    def test_cap_applies_to_every_kind(self):
        with pytest.raises(ValueError, match="at most 127"):
            OrderedCategories([f"c{i}" for i in range(300)], weighting="linear")

    def test_duplicate_names(self):
        """Two codes meaning the same thing is never intentional."""
        with pytest.raises(ValueError, match="duplicate"):
            UnorderedCategories(("yes", "no", "yes"))

    def test_labels_with_unknown_category(self):
        """A label for a category that does not exist is a typo."""
        with pytest.raises(ValueError, match="not in this set"):
            UnorderedCategories(
                TWO_CAT_NAMES, labels={"nonexistent": "display name"}
            )


# -- Category names are always text ----------------------------------------- #


class TestCategoryNamesAreText:
    """
    Ratings are matched as text, so names are stored as text. YAML gives a
    number for unquoted 1 and -1, which becomes '1' and '-1'; it gives a
    boolean for unquoted yes/no, which cannot be turned back into the word
    and is refused with a hint to quote the names.
    """

    def test_unquoted_numbers_from_yaml_become_text(self):
        spec = yaml.safe_load("names: [1, 0, -1]")
        assert spec["names"] == [1, 0, -1]  # what YAML gives
        cats = UnorderedCategories(spec["names"])
        assert cats.names == ("1", "0", "-1")
        assert cats.index_of("-1") == 2

    def test_number_label_keys_become_text(self):
        spec = yaml.safe_load("names: [1, 0]\nlabels: {1: include, 0: exclude}")
        cats = UnorderedCategories(spec["names"], labels=spec["labels"])
        assert cats.labels == {"1": "include", "0": "exclude"}

    @pytest.mark.parametrize("written", ["[yes, no]", "[on, off]", "[true, false]"])
    def test_unquoted_yes_no_refused_with_quoting_hint(self, written):
        names = yaml.safe_load(f"names: {written}")["names"]
        assert names == [True, False]  # the words are already gone
        with pytest.raises(ValueError, match="quote the names"):
            UnorderedCategories(names)

    def test_boolean_label_key_refused(self):
        with pytest.raises(ValueError, match="quote the names"):
            UnorderedCategories(("yes", "no"), labels={True: "Yes"})

    def test_none_refused(self):
        """YAML gives None for an empty entry (``[a, , b]`` or ``~``)."""
        with pytest.raises(ValueError, match="must be text or a number, got NoneType"):
            UnorderedCategories(("a", None, "b"))




class TestErrorPrefix:
    """Every kind's errors start with its own prefix, once, like every class."""

    @pytest.mark.parametrize("make, prefix", [
        (lambda: UnorderedCategories(["x"]), "[UnorderedCategories] Error: "),
        (lambda: OrderedCategories(["x"]), "[OrderedCategories] Error: "),
        (lambda: OrderedCategories(["x", "y"], weighting="cubic"), "[OrderedCategories] Error: "),
        (lambda: WeightedCategories(["x", "y"], weights=np.ones((3, 3))), "[WeightedCategories] Error: "),
        (lambda: UnorderedCategories([True, False]), "[UnorderedCategories] Error: "),
    ])
    def test_prefix_once(self, make, prefix):
        with pytest.raises(ValueError) as info:
            make()
        message = str(info.value)
        assert message.startswith(prefix)
        assert message.count("] Error") == 1


class TestNamesMustBeAList:
    """
    A string is never split into names, at commas or anywhere else: a name
    may hold a comma, and splitting would make categories nobody declared.
    """

    @pytest.mark.parametrize("cls", [UnorderedCategories, OrderedCategories])
    @pytest.mark.parametrize("written, example", [
        ("x, y", 'Did you mean ["x", "y"]?'),
        ("xy", 'Write each name as its own item, such as ["x", "y"].'),
        ("[a, b]", 'Did you mean ["a", "b"]?'),
    ])
    def test_string_refused_with_the_list_to_write(self, cls, written, example):
        with pytest.raises(ValueError, match=rf"\[{cls.__name__}\] Error: names must be a list, got the string") as info:
            cls(written)
        assert "never split into a list" in str(info.value)
        assert example in str(info.value)

    def test_quoted_list_named(self):
        with pytest.raises(ValueError, match="a list inside quotes"):
            UnorderedCategories("[x, y]")

    def test_string_refused_through_build_categories(self):
        with pytest.raises(ValueError, match="names must be a list"):
            build_categories({"kind": "unordered", "names": "x, y"})

    def test_one_name_with_a_comma_gets_a_hint(self):
        """YAML's ["x, y"] is one name; the count error says how to write two."""
        names = yaml.safe_load('names: ["x, y"]')["names"]
        with pytest.raises(ValueError, match="at least 2 categories") as info:
            UnorderedCategories(names)
        assert "not split at commas" in str(info.value)
        assert 'write each as its own item: ["x", "y"]' in str(info.value)

    @pytest.mark.parametrize("written", [
        'names: ["depression, with psychosis", none]',
        "names:\n  - depression, with psychosis\n  - none",
    ])
    def test_a_name_may_hold_a_comma(self, written):
        names = yaml.safe_load(written)["names"]
        assert UnorderedCategories(names).names == ("depression, with psychosis", "none")


# -- UnorderedCategories ----------------------------------------------------- #


class TestUnorderedCategories:
    """Nominal categories with no distances."""

    def test_construction(self, two_cat):
        """Valid construction stores names as a tuple."""
        assert two_cat.names == TWO_CAT_NAMES

    def test_n_categories(self, two_cat):
        """K is the length of names."""
        assert two_cat.n_categories == 2

    def test_index_of(self, two_cat):
        """Position in names is the integer code."""
        assert two_cat.index_of("include") == 0
        assert two_cat.index_of("exclude") == 1

    def test_index_of_unknown(self, two_cat):
        """Looking up a category that does not exist raises KeyError."""
        with pytest.raises(KeyError, match="no category"):
            two_cat.index_of("maybe")

    def test_label_for_with_label(self):
        """Labels override the category name for display."""
        cats = UnorderedCategories(TWO_CAT_NAMES, labels={"include": "Inc"})
        assert cats.label_for("include") == "Inc"

    def test_label_for_without_label(self, two_cat):
        """Without a label, the category name is its own display name."""
        assert two_cat.label_for("include") == "include"

    def test_to_dict_round_trip(self, two_cat):
        """to_dict produces a mapping build_categories can rebuild from."""
        spec = two_cat.to_dict()
        rebuilt = build_categories(spec)
        assert rebuilt == two_cat

    def test_equality_same(self):
        """Two instances with the same names are equal."""
        a = UnorderedCategories(TWO_CAT_NAMES)
        b = UnorderedCategories(TWO_CAT_NAMES)
        assert a == b

    def test_equality_different_names(self):
        """Different names means different categories."""
        a = UnorderedCategories(("yes", "no"))
        b = UnorderedCategories(("include", "exclude"))
        assert a != b

    def test_equality_different_type(self):
        """Unordered != Ordered, even with the same names."""
        u = UnorderedCategories(THREE_CAT_NAMES)
        o = OrderedCategories(THREE_CAT_NAMES)
        assert u != o

    def test_equality_not_comparable(self):
        """Comparing with a non-Categories returns NotImplemented."""
        assert UnorderedCategories(TWO_CAT_NAMES).__eq__("not categories") is NotImplemented


# -- OrderedCategories ------------------------------------------------------- #


class TestOrderedCategories:
    """Ranked scale with distances derived from position."""

    def test_construction_quadratic(self, three_cat_ordered):
        """Quadratic weighting is the default in the medical literature."""
        assert three_cat_ordered.names == THREE_CAT_NAMES
        assert three_cat_ordered.weighting == "quadratic"

    def test_construction_linear(self):
        """Linear weighting penalises distance evenly."""
        cats = OrderedCategories(THREE_CAT_NAMES, weighting="linear")
        assert cats.weighting == "linear"

    def test_invalid_weighting(self):
        """Only linear and quadratic are allowed."""
        with pytest.raises(ValueError, match="must be one of"):
            OrderedCategories(THREE_CAT_NAMES, weighting="cubic")

    def test_weight_matrix_quadratic(self, three_cat_ordered):
        """Quadratic weights for 3 categories: 1 - d^2/d_max^2."""
        w = three_cat_ordered.weight_matrix()
        # K=3, distances: 0,1,2. d_max=2. d^2: 0,1,4. w = 1 - d^2/4
        expected = np.array([
            [1.0,  0.75, 0.0],
            [0.75, 1.0,  0.75],
            [0.0,  0.75, 1.0],
        ])
        np.testing.assert_allclose(w, expected)

    def test_weight_matrix_linear(self):
        """Linear weights for 3 categories: 1 - d/d_max."""
        cats = OrderedCategories(THREE_CAT_NAMES, weighting="linear")
        w = cats.weight_matrix()
        expected = np.array([
            [1.0, 0.5, 0.0],
            [0.5, 1.0, 0.5],
            [0.0, 0.5, 1.0],
        ])
        np.testing.assert_allclose(w, expected)

    def test_weight_matrix_diagonal_is_one(self, three_cat_ordered):
        """A category agrees perfectly with itself."""
        w = three_cat_ordered.weight_matrix()
        np.testing.assert_array_equal(np.diag(w), [1.0, 1.0, 1.0])

    def test_weight_matrix_symmetric(self, three_cat_ordered):
        """How wrong a disagreement is does not depend on who said which."""
        w = three_cat_ordered.weight_matrix()
        np.testing.assert_array_equal(w, w.T)

    def test_to_dict_includes_weighting(self, three_cat_ordered):
        """The weighting survives a round trip."""
        spec = three_cat_ordered.to_dict()
        assert spec["weighting"] == "quadratic"
        rebuilt = build_categories(spec)
        assert rebuilt == three_cat_ordered

    def test_equality_different_weighting(self):
        """Same names, different weighting -- not equal."""
        lin = OrderedCategories(THREE_CAT_NAMES, weighting="linear")
        quad = OrderedCategories(THREE_CAT_NAMES, weighting="quadratic")
        assert lin != quad


# -- WeightedCategories ------------------------------------------------------ #


class TestWeightedCategories:
    """Explicit distance matrix, no ranking required."""

    @pytest.fixture
    def valid_weights(self):
        """A 2x2 weight matrix for testing."""
        return np.array([[1.0, 0.3], [0.3, 1.0]])

    def test_construction(self, valid_weights):
        """Valid construction stores the weight matrix."""
        cats = WeightedCategories(TWO_CAT_NAMES, valid_weights)
        assert cats.names == TWO_CAT_NAMES
        np.testing.assert_array_equal(cats.weight_matrix(), valid_weights)

    def test_wrong_shape(self):
        """Weight matrix must be (K, K)."""
        bad = np.array([[1.0, 0.3, 0.0], [0.3, 1.0, 0.5]])
        with pytest.raises(ValueError, match="must be"):
            WeightedCategories(TWO_CAT_NAMES, bad)

    def test_not_symmetric(self):
        """Disagreement cost cannot depend on who said which."""
        bad = np.array([[1.0, 0.3], [0.5, 1.0]])
        with pytest.raises(ValueError, match="symmetric"):
            WeightedCategories(TWO_CAT_NAMES, bad)

    def test_diagonal_not_one(self):
        """A category must agree perfectly with itself."""
        bad = np.array([[0.9, 0.3], [0.3, 1.0]])
        with pytest.raises(ValueError, match="diagonal"):
            WeightedCategories(TWO_CAT_NAMES, bad)

    def test_values_out_of_range(self):
        """Weights must lie in [0, 1]."""
        bad = np.array([[1.0, 1.5], [1.5, 1.0]])
        with pytest.raises(ValueError, match=r"\[0, 1\]"):
            WeightedCategories(TWO_CAT_NAMES, bad)

    def test_to_dict_round_trip(self, valid_weights):
        """The weight matrix survives a round trip through to_dict."""
        cats = WeightedCategories(TWO_CAT_NAMES, valid_weights)
        spec = cats.to_dict()
        rebuilt = build_categories(spec)
        assert rebuilt == cats

    def test_equality_different_weights(self):
        """Same names, different matrix -- not equal."""
        w1 = np.array([[1.0, 0.3], [0.3, 1.0]])
        w2 = np.array([[1.0, 0.7], [0.7, 1.0]])
        assert WeightedCategories(TWO_CAT_NAMES, w1) != WeightedCategories(TWO_CAT_NAMES, w2)


# -- build_categories factory ------------------------------------------------ #


class TestBuildCategories:
    """The YAML dispatch: a plain dict becomes the right subclass."""

    def test_dispatches_unordered(self):
        """kind='unordered' builds UnorderedCategories."""
        result = build_categories({"kind": "unordered", "names": list(TWO_CAT_NAMES)})
        assert isinstance(result, UnorderedCategories)

    def test_dispatches_ordered(self):
        """kind='ordered' builds OrderedCategories."""
        result = build_categories({
            "kind": "ordered", "names": list(THREE_CAT_NAMES), "weighting": "linear",
        })
        assert isinstance(result, OrderedCategories)

    def test_dispatches_weighted(self):
        """kind='weighted' builds WeightedCategories."""
        result = build_categories({
            "kind": "weighted",
            "names": list(TWO_CAT_NAMES),
            "weights": [[1.0, 0.3], [0.3, 1.0]],
        })
        assert isinstance(result, WeightedCategories)

    def test_invalid_kind(self):
        """An unknown kind is rejected."""
        with pytest.raises(ValueError, match="must be one of"):
            build_categories({"kind": "fuzzy", "names": ["a", "b"]})

    def test_missing_names(self):
        """Every kind needs names."""
        with pytest.raises(KeyError, match="names"):
            build_categories({"kind": "unordered"})


# -- weights_file ------------------------------------------------------------ #


_MATRIX = [[1.0, 0.8, 0.0], [0.8, 1.0, 0.2], [0.0, 0.2, 1.0]]


def _weights_file(folder, names=("1", "0", "-1"), matrix=_MATRIX, name="weights.yaml", **extra):
    """Write a weights file holding names and matrix (and any extra keys)."""
    path = folder / name
    path.write_text(yaml.safe_dump({"names": list(names), "matrix": matrix, **extra}))
    return path


def _weighted_spec(**overrides) -> dict:
    return {"kind": "weighted", "names": ["1", "0", "-1"], **overrides}


class TestWeightsFile:
    """
    A weighted scheme's matrix may live in its own YAML file. The file
    names its categories, so a matrix cannot be read against the wrong
    ones; anything ambiguous is refused.
    """

    def test_file_matches_inline(self, tmp_path):
        _weights_file(tmp_path)
        from_file = build_categories(_weighted_spec(weights_file="weights.yaml"), base_dir=tmp_path)
        inline = build_categories(_weighted_spec(weights=_MATRIX))
        assert from_file == inline
        np.testing.assert_array_equal(from_file.weight_matrix(), np.array(_MATRIX))

    def test_relative_path_read_from_base_dir_not_working_directory(self, tmp_path, monkeypatch):
        semantics_dir = tmp_path / "study"
        semantics_dir.mkdir()
        _weights_file(semantics_dir)
        monkeypatch.chdir(tmp_path)  # the file is not here
        cats = build_categories(_weighted_spec(weights_file="weights.yaml"), base_dir=semantics_dir)
        np.testing.assert_array_equal(cats.weight_matrix(), np.array(_MATRIX))

    def test_names_mismatch_refused(self, tmp_path):
        _weights_file(tmp_path, names=("yes", "maybe", "no"))
        with pytest.raises(ValueError, match="is written for categories"):
            build_categories(_weighted_spec(weights_file="weights.yaml"), base_dir=tmp_path)

    def test_names_in_another_order_refused(self, tmp_path):
        """Same names, other order: every weight would land on the wrong pair."""
        _weights_file(tmp_path, names=("-1", "0", "1"))
        with pytest.raises(ValueError, match="same order"):
            build_categories(_weighted_spec(weights_file="weights.yaml"), base_dir=tmp_path)

    def test_both_inline_and_file_refused(self, tmp_path):
        _weights_file(tmp_path)
        with pytest.raises(ValueError, match="both 'weights' and 'weights_file'"):
            build_categories(
                _weighted_spec(weights=_MATRIX, weights_file="weights.yaml"), base_dir=tmp_path,
            )

    @pytest.mark.parametrize("name", ["weights.csv", "weights.json", "weights.txt"])
    def test_non_yaml_file_refused(self, tmp_path, name):
        _weights_file(tmp_path, name=name)
        with pytest.raises(ValueError, match="must be a YAML file"):
            build_categories(_weighted_spec(weights_file=name), base_dir=tmp_path)

    def test_extra_key_in_file_refused(self, tmp_path):
        _weights_file(tmp_path, kind="weighted")
        with pytest.raises(ValueError, match="must hold exactly 'names' and 'matrix'"):
            build_categories(_weighted_spec(weights_file="weights.yaml"), base_dir=tmp_path)

    def test_only_for_weighted_kind(self, tmp_path):
        """An ordered scale derives its weights from 'weighting'."""
        _weights_file(tmp_path)
        spec = {"kind": "ordered", "names": ["1", "0", "-1"], "weighting": "linear",
                "weights_file": "weights.yaml"}
        with pytest.raises(ValueError, match="only allowed with kind 'weighted'"):
            build_categories(spec, base_dir=tmp_path)

    def test_missing_file_says_where_it_looked(self, tmp_path):
        with pytest.raises(FileNotFoundError, match="read from the folder of the semantics file"):
            build_categories(_weighted_spec(weights_file="nowhere.yaml"), base_dir=tmp_path)


class TestReadOnly:
    """Once built, categories cannot change: names, labels, weighting, weights."""

    @pytest.mark.parametrize("make, attr, value", [
        (lambda: UnorderedCategories(("x", "y")), "names", ("x",)),
        (lambda: OrderedCategories(("x", "y", "z")), "weighting", "linear"),
        (lambda: WeightedCategories(("x", "y"), weights=np.eye(2)), "weights", np.ones((2, 2))),
    ], ids=["unordered", "ordered", "weighted"])
    def test_attribute_cannot_be_set(self, make, attr, value):
        cats = make()
        with pytest.raises(AttributeError, match=rf"\[{type(cats).__name__}\] Error: .* read-only, so {attr} cannot be set"):
            setattr(cats, attr, value)

    def test_attribute_cannot_be_deleted(self):
        with pytest.raises(AttributeError, match="cannot be deleted"):
            del UnorderedCategories(("x", "y")).names

    def test_labels_cannot_be_edited(self):
        cats = UnorderedCategories(("x", "y"), labels={"x": "X"})
        with pytest.raises(TypeError):
            cats.labels["x"] = "Z"
        assert cats.label_for("x") == "X"

    def test_weights_cannot_be_edited(self):
        cats = WeightedCategories(("x", "y"), weights=[[1.0, 0.5], [0.5, 1.0]])
        with pytest.raises(ValueError, match="read-only"):
            cats.weights[0, 1] = 0.9

    def test_weights_copied_from_the_caller(self):
        """A later edit to the caller's array does not reach the categories."""
        given = np.array([[1.0, 0.5], [0.5, 1.0]])
        cats = WeightedCategories(("x", "y"), weights=given)
        given[0, 1] = given[1, 0] = 0.1
        assert cats.weights[0, 1] == 0.5

