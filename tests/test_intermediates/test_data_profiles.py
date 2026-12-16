"""
Tests for the data_profiles sub-package: BalanceProfile, RaterSharedMatrix
and RaterProfile.

BalanceProfile describes the subjects -- whether every subject was rated the
same number of times, and how many subjects got how many ratings. That much
is in a counts matrix too, so it is built from either. RaterSharedMatrix
counts, for every pair of raters, how many subjects both of them rated.
RaterProfile describes the raters -- names, how much each rated, and their
overlap -- and needs rater identity, so it is built only from Ratings.

Organised bottom-up: BalanceProfile first, then RaterSharedMatrix, then
RaterProfile, which holds one.

Hand-verified datasets from conftest anchor every test. Each is small
enough that every property can be checked by counting on fingers.
"""

import numpy as np
import pytest

from interrater.contracts import EMPTY
from interrater.intermediates.data_profiles.balance_profile import BalanceProfile
from interrater.intermediates.data_profiles.rater_profile import RaterProfile
from interrater.intermediates.data_profiles.rater_shared_matrix import RaterSharedMatrix
from interrater.semantics.categories import UnorderedCategories
from interrater.semantics.ratings_semantics import RatingsSemantics

from fixtures.from_counts import ratings_from_counts
from fixtures.through_cleaner import clean_ratings

from .conftest import SIMPLE_SHARED


@pytest.fixture
def gappy_ratings():
    """5 subjects, raters ann, bob, cat; bob and cat each missed one subject."""
    index = np.array([
        [0, 0, 1],
        [1, 1, 1],
        [0, EMPTY, 0],
        [1, 0, EMPTY],
        [0, 0, 0],
    ])
    semantics = RatingsSemantics(
        raters=["ann", "bob", "cat"], categories=UnorderedCategories(("x", "y")),
    )
    return clean_ratings(index, semantics)


# -- Helpers ----------------------------------------------------------------- #


def _balanced_profile(**overrides):
    """A balanced BalanceProfile: 4 subjects, every subject rated 3 times."""
    defaults = dict(n_per_subject=np.array([3, 3, 3, 3]))
    defaults.update(overrides)
    return BalanceProfile(**defaults)


def _unbalanced_profile(**overrides):
    """An unbalanced BalanceProfile: 4 subjects, rated [3, 2, 4, 2] times."""
    defaults = dict(n_per_subject=np.array([3, 2, 4, 2]))
    defaults.update(overrides)
    return BalanceProfile(**defaults)


# ============================================================================ #
#                              BalanceProfile                                  #
# ============================================================================ #


class TestBalanceProfileConstruction:
    """How BalanceProfile validates and stores its fields."""

    def test_balanced_valid(self):
        """Constant counts give a balanced profile."""
        bp = _balanced_profile()
        assert bp.is_balanced is True
        assert bp.raters_per_subject == 3

    def test_unbalanced_valid(self):
        """Varying counts give an unbalanced profile."""
        bp = _unbalanced_profile()
        assert bp.is_balanced is False
        assert bp.raters_per_subject is None

    def test_frozen(self):
        """BalanceProfile is immutable."""
        bp = _balanced_profile()
        with pytest.raises(AttributeError):
            bp.n_per_subject = np.array([2, 2, 2, 2])

    def test_keeps_its_own_copy(self):
        """A later edit to the caller's array does not reach me."""
        counts = np.array([3, 3, 3, 3])
        bp = BalanceProfile(n_per_subject=counts)
        counts[0] = 2
        assert bp.is_balanced is True


class TestBalanceProfileValidationRejects:
    """BalanceProfile rejects invalid field values."""

    def test_no_rater_fields(self):
        """The rater side is RaterProfile's: these are not mine to hold."""
        for field in ("n_raters", "n_raters_exact", "n_per_rater", "fill_rate"):
            with pytest.raises(TypeError, match=f"unexpected keyword argument '{field}'"):
                _balanced_profile(**{field: None})

    def test_n_per_subject_not_array(self):
        """n_per_subject must be a numpy array, not a list."""
        with pytest.raises(TypeError, match="n_per_subject must be numpy"):
            _balanced_profile(n_per_subject=[3, 3, 3, 3])

    def test_n_per_subject_empty(self):
        """n_per_subject must not be empty."""
        with pytest.raises(ValueError, match="n_per_subject is empty"):
            _balanced_profile(n_per_subject=np.array([], dtype=int))

    def test_n_per_subject_not_integers(self):
        """Counts of raters are integers: 2.5 is refused, not truncated."""
        with pytest.raises(TypeError, match="must hold integers"):
            _balanced_profile(n_per_subject=np.array([2.5, 2.5]))

    def test_n_per_subject_not_1d(self):
        """One entry per subject."""
        with pytest.raises(ValueError, match="1-dimensional"):
            _balanced_profile(n_per_subject=np.array([[3, 3], [3, 3]]))

    def test_n_per_subject_has_zero(self):
        """Every subject must have at least one rater."""
        with pytest.raises(ValueError, match="must be > 0"):
            _balanced_profile(n_per_subject=np.array([3, 0, 3, 3]))

    def test_error_prefix(self):
        """Every error starts with [BalanceProfile] Error."""
        with pytest.raises(ValueError, match=r"\[BalanceProfile\] Error"):
            _balanced_profile(n_per_subject=np.array([3, 0, 3, 3]))


class TestBalanceProfileDerived:
    """
    is_balanced, subject_counts and raters_per_subject are worked out from
    n_per_subject, so they cannot be passed and cannot disagree with it.
    They used to be fields, and two contradictions were accepted:
    is_balanced=False on constant counts, and a balanced profile with any
    subject_counts at all.
    """

    @pytest.mark.parametrize(
        "field", ["is_balanced", "subject_counts", "raters_per_subject"]
    )
    def test_cannot_be_passed(self, field):
        with pytest.raises(TypeError, match=f"unexpected keyword argument '{field}'"):
            _balanced_profile(**{field: None})

    def test_constant_counts_are_balanced(self):
        """The first contradiction can no longer be built."""
        assert BalanceProfile(n_per_subject=np.array([2, 2, 2])).is_balanced is True

    def test_subject_counts_balanced(self):
        """The second: a balanced profile's subject_counts are its counts."""
        assert _balanced_profile().subject_counts == {3: 4}

    def test_subject_counts_unbalanced(self):
        assert _unbalanced_profile().subject_counts == {2: 2, 3: 1, 4: 1}


class TestBalanceProfileProperties:
    """Computed properties of BalanceProfile."""

    def test_n_subjects(self):
        """n_subjects is the length of n_per_subject."""
        bp = _balanced_profile()
        assert bp.n_subjects == 4

    def test_max_raters_per_subject(self):
        """max_raters_per_subject is max of n_per_subject."""
        bp = _unbalanced_profile()
        assert bp.max_raters_per_subject == 4  # max of [3, 2, 4, 2]

    def test_max_raters_per_subject_balanced(self):
        """For balanced data, it equals raters_per_subject."""
        bp = _balanced_profile()
        assert bp.max_raters_per_subject == 3



class TestBalanceProfileSummary:
    """BalanceProfile.summary() produces plain-type dicts."""

    def test_balanced_summary(self):
        """Balanced summary includes raters_per_subject, not subject_counts."""
        bp = _balanced_profile()
        s = bp.summary()
        assert s["is_balanced"] is True
        assert s["n_subjects"] == 4
        assert s["max_raters_per_subject"] == 3
        assert s["raters_per_subject"] == 3
        assert "subject_counts" not in s

    def test_unbalanced_summary(self):
        """Unbalanced summary includes subject_counts, not raters_per_subject."""
        bp = _unbalanced_profile()
        s = bp.summary()
        assert s["is_balanced"] is False
        assert s["max_raters_per_subject"] == 4
        assert s["subject_counts"] == {2: 2, 3: 1, 4: 1}
        assert "raters_per_subject" not in s

    def test_summary_has_no_rater_fields(self, balanced_nij):
        """The subject side only; who rated what is RaterProfile's."""
        s = BalanceProfile.build_from_ratings(ratings_from_counts(balanced_nij.matrix)).summary()
        assert set(s) == {"is_balanced", "n_subjects", "max_raters_per_subject", "raters_per_subject"}


class TestBalanceProfileEquality:
    """== compares the counts; repr groups them instead of one per subject."""

    def test_equal(self):
        """Built apart, so equal by value, not identity."""
        assert _balanced_profile() == _balanced_profile()

    def test_not_equal(self):
        assert _balanced_profile() != _unbalanced_profile()

    def test_not_equal_to_other_type(self):
        assert _balanced_profile() != "not a profile"

    def test_not_hashable(self):
        with pytest.raises(TypeError):
            hash(_balanced_profile())

    def test_repr_groups_the_counts(self):
        bp = BalanceProfile(n_per_subject=np.full(1000, 2))
        assert repr(bp) == "BalanceProfile(n_subjects=1000, subject_counts={2: 1000})"


# ============================================================================ #
#                           RaterSharedMatrix                                  #
# ============================================================================ #


class TestRaterSharedMatrixConstruction:
    """How RaterSharedMatrix validates and stores its matrix."""

    def test_valid(self):
        """A valid symmetric integer matrix is accepted."""
        m = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        assert m.n_raters == 3

    def test_coerces_list_to_ndarray(self):
        """A nested list is coerced to ndarray via np.asarray."""
        m = RaterSharedMatrix(shared=[[10, 4], [4, 8]])
        assert isinstance(m.shared, np.ndarray)

    def test_frozen(self):
        """RaterSharedMatrix is immutable."""
        m = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        with pytest.raises(AttributeError):
            m.shared = np.eye(3, dtype=int)


class TestRaterSharedMatrixValidationRejects:
    """RaterSharedMatrix rejects invalid matrices."""

    def test_not_square(self):
        """Matrix must be square."""
        with pytest.raises(ValueError, match="square matrix"):
            RaterSharedMatrix(shared=np.array([[1, 2, 3], [3, 2, 1]], dtype=int))

    def test_too_small(self):
        """At least 2 raters required -- one rater has no pairs."""
        with pytest.raises(ValueError, match="at least 2 raters"):
            RaterSharedMatrix(shared=np.array([[5]], dtype=int))

    def test_float_dtype(self):
        """Counts must be integers, not floats."""
        with pytest.raises(TypeError, match="integers"):
            RaterSharedMatrix(shared=np.array([[10.0, 4.0], [4.0, 8.0]]))

    def test_not_symmetric(self):
        """How many subjects two raters share cannot depend on order."""
        with pytest.raises(ValueError, match="symmetric"):
            RaterSharedMatrix(shared=np.array([[10, 4], [5, 8]], dtype=int))

    def test_negative_count(self):
        """Counts of subjects cannot be negative."""
        with pytest.raises(ValueError, match="negative count"):
            RaterSharedMatrix(shared=np.array([[10, -1], [-1, 8]], dtype=int))

    def test_off_diag_exceeds_diagonal(self):
        """A pair cannot share more subjects than either member rated."""
        # rater 0 rated 5 subjects, but allegedly shares 6 with rater 1.
        with pytest.raises(ValueError, match="sharing"):
            RaterSharedMatrix(shared=np.array([[5, 6], [6, 8]], dtype=int))

    def test_error_prefix(self):
        """Every error starts with [RaterSharedMatrix] Error."""
        with pytest.raises(ValueError, match=r"\[RaterSharedMatrix\] Error"):
            RaterSharedMatrix(shared=np.array([[5]], dtype=int))


class TestRaterSharedMatrixProperties:
    """Computed properties of RaterSharedMatrix."""

    def test_n_raters(self, simple_shared):
        """n_raters is the side length of the matrix."""
        assert simple_shared.n_raters == 3

    def test_n_pairs(self, simple_shared):
        """n_pairs = n(n-1)/2 = 3."""
        assert simple_shared.n_pairs == 3

    def test_per_rater(self, simple_shared):
        """per_rater is the diagonal: each rater's own total."""
        np.testing.assert_array_equal(simple_shared.per_rater, [10, 8, 9])

    def test_per_rater_is_copy(self, simple_shared):
        """per_rater returns a copy, not a view into shared."""
        pr = simple_shared.per_rater
        pr[0] = 999
        np.testing.assert_array_equal(simple_shared.per_rater, [10, 8, 9])


class TestRaterSharedMatrixPublicAPI:
    """Public methods: value_for, sorted_pairs, thinnest_pair, below, summary."""

    def test_value_for(self, simple_shared):
        """value_for returns the shared count for a pair."""
        assert simple_shared.value_for(0, 1) == 4
        assert simple_shared.value_for(0, 2) == 1
        assert simple_shared.value_for(1, 2) == 2

    def test_value_for_self_raises(self, simple_shared):
        """Asking for a rater's overlap with itself is not a pair."""
        with pytest.raises(ValueError, match="not a pair with itself"):
            simple_shared.value_for(0, 0)

    def test_sorted_pairs(self, simple_shared):
        """Pairs sorted thinnest first, a < b within each pair."""
        pairs = simple_shared.sorted_pairs()
        assert len(pairs) == 3
        assert pairs[0] == (0, 2, 1)   # thinnest
        assert pairs[1] == (1, 2, 2)
        assert pairs[2] == (0, 1, 4)   # thickest

    def test_thinnest_pair(self, simple_shared):
        """Thinnest pair is (0, 2) with 1 shared subject."""
        assert simple_shared.thinnest_pair() == (0, 2, 1)

    def test_below_default_threshold(self, simple_shared):
        """below() with default threshold (MIN_OVERLAP_HARD=2)."""
        # Only pair with < 2 shared subjects: (0, 2, 1).
        result = simple_shared.below()
        assert result == [(0, 2, 1)]

    def test_below_nothing_below(self, simple_shared):
        """below(threshold=1) returns empty when no pair is below."""
        result = simple_shared.below(threshold=1)
        assert result == []

    def test_summary_keys(self, simple_shared):
        """summary() returns all expected plain-type keys."""
        s = simple_shared.summary()
        assert s["n_raters"] == 3
        assert s["n_pairs"] == 3
        assert s["per_rater"] == [10, 8, 9]
        assert len(s["pairs"]) == 3


class TestRaterSharedMatrixRender:
    """RaterSharedMatrix.render() display methods."""

    def test_render_grid(self, simple_shared):
        """Grid render contains header and rater count."""
        text = simple_shared.render(style="grid")
        assert "RaterSharedMatrix" in text
        assert "3 rater(s)" in text

    def test_render_with_names(self, simple_shared):
        """Rater names appear in rendered output."""
        text = simple_shared.render(rater_names=["ann", "bob", "cara"])
        assert "ann" in text
        assert "bob" in text

    def test_render_invalid_style_raises(self, simple_shared):
        """Unknown style is rejected."""
        with pytest.raises(ValueError, match="style must be one of"):
            simple_shared.render(style="sparkline")

    def test_render_wrong_name_count_raises(self, simple_shared):
        """Name count must match rater count."""
        with pytest.raises(ValueError, match="rater name"):
            simple_shared.render(rater_names=["ann", "bob"])


class TestRaterSharedMatrixEquality:
    """Equality and hashing for RaterSharedMatrix."""

    def test_equal(self):
        """Two matrices with the same data are equal."""
        a = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        b = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        assert a == b

    def test_not_equal(self):
        """Different data produces not-equal."""
        a = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        other = SIMPLE_SHARED.copy()
        other[0, 1] = 3
        other[1, 0] = 3
        b = RaterSharedMatrix(shared=other)
        assert a != b

    def test_not_hashable(self):
        """__hash__ is None, so hash() raises TypeError."""
        m = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        with pytest.raises(TypeError):
            hash(m)

    def test_not_equal_to_other_type(self):
        """Comparison with a non-RaterSharedMatrix returns NotImplemented."""
        m = RaterSharedMatrix(shared=SIMPLE_SHARED.copy())
        assert m != "not a matrix"


class TestRaterSharedMatrixBuildFromRatings:
    """Built from Ratings, and kept as my own copy."""

    def test_counts_match_hand_counts(self, gappy_ratings):
        m = RaterSharedMatrix.build_from_ratings(gappy_ratings)
        present = gappy_ratings.category_index != EMPTY
        for a in range(m.n_raters):
            for b in range(m.n_raters):
                assert m.shared[a, b] == int((present[:, a] & present[:, b]).sum())

    def test_edit_to_callers_array_does_not_reach_it(self):
        arr = SIMPLE_SHARED.copy()
        m = RaterSharedMatrix(shared=arr)
        arr[0, 0] = 99
        assert m.shared[0, 0] == SIMPLE_SHARED[0, 0]


# ============================================================================ #
#                               RaterProfile                                   #
# ============================================================================ #


def _rater_profile(**overrides):
    """A valid RaterProfile: 3 raters, 4 subjects, rater c missed one."""
    per = np.array([4, 4, 3])
    defaults = dict(
        rater_names=("a", "b", "c"),
        n_subjects=4,
        n_per_rater=per,
        rater_overlap=RaterSharedMatrix(shared=np.minimum.outer(per, per)),
    )
    defaults.update(overrides)
    return RaterProfile(**defaults)


class TestRaterProfile:
    """The raters: names, counts and overlap, checked against each other."""

    def test_valid(self):
        p = _rater_profile()
        assert p.n_raters == 3
        assert p.fill_rate == pytest.approx(11 / 12)

    def test_fill_rate_is_derived(self):
        """Computed from the counts, so it cannot disagree with them."""
        with pytest.raises(TypeError, match="unexpected keyword argument 'fill_rate'"):
            _rater_profile(fill_rate=0.5)

    def test_names_must_be_a_tuple_of_text(self):
        with pytest.raises(TypeError, match="rater_names must be a tuple of str"):
            _rater_profile(rater_names=["a", "b", "c"])
        with pytest.raises(TypeError, match="rater_names must be a tuple of str"):
            _rater_profile(rater_names=("a", 1, "c"))

    def test_names_must_not_repeat(self):
        with pytest.raises(ValueError, match="rater_names must not repeat"):
            _rater_profile(rater_names=("a", "a", "c"))

    def test_one_count_per_rater(self):
        with pytest.raises(ValueError, match=r"n_per_rater has shape \(3,\) but there are 2 raters"):
            _rater_profile(rater_names=("a", "b"))

    def test_counts_must_be_integers(self):
        """Counts of subjects are integers: 3.5 is refused, not truncated."""
        with pytest.raises(TypeError, match="n_per_rater must hold integers"):
            _rater_profile(n_per_rater=np.array([4.0, 4.0, 3.5]))

    def test_counts_within_the_subjects(self):
        per = np.array([5, 4, 3])
        with pytest.raises(ValueError, match="between 0 and the 4 subjects"):
            _rater_profile(n_per_rater=per, rater_overlap=RaterSharedMatrix(shared=np.minimum.outer(per, per)))

    def test_overlap_diagonal_matches_the_counts(self):
        with pytest.raises(ValueError, match="rater_overlap says the raters rated"):
            _rater_profile(rater_overlap=RaterSharedMatrix(shared=np.full((3, 3), 3)))

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[RaterProfile\] Error"):
            _rater_profile(rater_names=("a", "a", "c"))

    def test_edit_to_callers_counts_does_not_reach_it(self):
        per = np.array([4, 4, 3])
        p = _rater_profile(n_per_rater=per)
        per[0] = 0
        assert p.n_per_rater[0] == 4

    def test_build_from_ratings(self, gappy_ratings):
        p = RaterProfile.build_from_ratings(gappy_ratings)
        present = gappy_ratings.category_index != EMPTY
        assert p.rater_names == tuple(gappy_ratings.semantics.raters)
        assert p.n_subjects == gappy_ratings.n_subjects
        np.testing.assert_array_equal(p.n_per_rater, present.sum(axis=0))
        assert p.fill_rate == pytest.approx(present.mean())
        np.testing.assert_array_equal(p.rater_overlap.shared, present.T.astype(int) @ present.astype(int))

    def test_summary(self):
        s = _rater_profile().summary()
        assert s == {
            "rater_names": ["a", "b", "c"],
            "n_raters": 3,
            "n_subjects": 4,
            "n_per_rater": [4, 4, 3],
            "fill_rate": round(11 / 12, 4),
            "rater_overlap": [[4, 4, 3], [4, 4, 3], [3, 3, 3]],
        }

    def test_equal(self):
        """Built apart, so equal by value, not identity."""
        assert _rater_profile() == _rater_profile()

    def test_not_equal(self):
        assert _rater_profile() != _rater_profile(rater_names=("a", "b", "d"))

    def test_not_hashable(self):
        with pytest.raises(TypeError):
            hash(_rater_profile())
