
import copy
from typing import MutableSequence, NewType

import pytest
from Bio.SeqFeature import SeqFeature, FeatureLocation

from src.dedupl_features import dedupl_features, merge_overlapping_features


FeatureList = NewType('FeatureList', MutableSequence[SeqFeature])


@pytest.fixture
def empty_feature_list() -> FeatureList:
    return []


@pytest.fixture
def extant_feature_list_1() -> FeatureList:
    return [
        SeqFeature(FeatureLocation(5, 10)),
        SeqFeature(FeatureLocation(25, 60))
    ]


@pytest.fixture
def new_feature_list_1() -> FeatureList:
    return [
        SeqFeature(FeatureLocation(6, 11)),
        SeqFeature(FeatureLocation(38, 90))
    ]


@pytest.fixture
def new_feature_list_2() -> FeatureList:
    return [
        SeqFeature(FeatureLocation(6, 10)),
        SeqFeature(FeatureLocation(38, 90))
    ]


@pytest.fixture
def new_feature_list_3() -> FeatureList:
    return [
        SeqFeature(FeatureLocation(5, 10)),
        SeqFeature(FeatureLocation(38, 90))
    ]


@pytest.fixture
def new_feature_list_4() -> FeatureList:
    return [
        SeqFeature(FeatureLocation(5, 10)),
        SeqFeature(FeatureLocation(25, 60))
    ]


class TestDeduplFeatures:
    # Class for testing function `src.dedupl_features.dedupl_features`

    def test_both_empty(self, empty_feature_list) -> None:
        # Test how the function hadles both empty lists
        new_feature_list: FeatureList = copy.deepcopy(empty_feature_list)
        extant_feature_list: FeatureList = copy.deepcopy(empty_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == 0

    def test_new_empty(self, empty_feature_list, extant_feature_list_1) -> None:
        # Test how the function hadles case when `new_features` is empty
        new_feature_list: FeatureList = copy.deepcopy(empty_feature_list)
        extant_feature_list: FeatureList = copy.deepcopy(extant_feature_list_1)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == 0

    def test_extant_empty(self, new_feature_list_1, empty_feature_list) -> None:
        # Test how the function hadles case when `extant_features` is empty
        new_feature_list: FeatureList = copy.deepcopy(new_feature_list_1)
        extant_feature_list: FeatureList = copy.deepcopy(empty_feature_list)
        int_len_new: int = len(new_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == int_len_new

    def test_all_new_unique(self, new_feature_list_1, extant_feature_list_1) -> None:
        # Test how the function hadles case when all `new_features` are unique
        new_feature_list: FeatureList = copy.deepcopy(new_feature_list_1)
        extant_feature_list: FeatureList = copy.deepcopy(extant_feature_list_1)
        int_len_new: int = len(new_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == int_len_new

    def test_one_new_half_unique(self, new_feature_list_2, extant_feature_list_1) -> None:
        # Test how the function hadles case when one of `new_features` has only start
        #   occuring somewhere in `extant_features`
        new_feature_list: FeatureList = copy.deepcopy(new_feature_list_2)
        extant_feature_list: FeatureList = copy.deepcopy(extant_feature_list_1)
        int_len_new: int = len(new_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == int_len_new

    def test_one_new_dupl(self, new_feature_list_3, extant_feature_list_1) -> None:
        # Test how the function hadles case when one of `new_features` is duplicated
        new_feature_list: FeatureList = copy.deepcopy(new_feature_list_3)
        extant_feature_list: FeatureList = copy.deepcopy(extant_feature_list_1)
        int_len_new: int = len(new_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == int_len_new - 1

    def test_both_new_dupl(self, new_feature_list_4, extant_feature_list_1) -> None:
        # Test how the function hadles case when two of `new_features` are duplicated
        new_feature_list: FeatureList = copy.deepcopy(new_feature_list_4)
        extant_feature_list: FeatureList = copy.deepcopy(extant_feature_list_1)
        int_len_new: int = len(new_feature_list)

        deduplicated_features: FeatureList = dedupl_features(
            new_feature_list,
            extant_feature_list
        )

        assert len(deduplicated_features) == int_len_new - 2


class TestMergeOverlappingFeatures:
    # Class for testing function `src.dedupl_features.merge_overlapping_features`

    def test_empty(self) -> None:
        merged = merge_overlapping_features([])
        assert len(merged) == 0

    def test_single(self) -> None:
        features = [
            SeqFeature(
                FeatureLocation(1, 3),
                type='misc_feature',
                qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}
            )
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 1
        assert merged[0].location.start == 1
        assert merged[0].location.end == 3

    def test_overlapping_same_label_merged(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 6), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(1, 7), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 1
        assert merged[0].location.start == 0
        assert merged[0].location.end == 7
        assert merged[0].qualifiers['label'] == 'coverage jump > 50'
        assert merged[0].qualifiers['inference'] == 'n'

    def test_touching_same_label_not_merged(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 2), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(2, 4), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(4, 6), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 3
        assert [(int(f.location.start), int(f.location.end)) for f in merged] == [(0, 2), (2, 4), (4, 6)]

    def test_overlapping_different_labels_not_merged(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 6), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(1, 7), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 75', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 2
        assert merged[0].qualifiers['label'] == 'coverage jump > 50'
        assert merged[1].qualifiers['label'] == 'coverage jump > 75'

    def test_contained_interval_merged(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 10), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(2, 5), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 1
        assert merged[0].location.start == 0
        assert merged[0].location.end == 10

    def test_chain_overlapping_merged_into_one(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 3), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(1, 4), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(2, 5), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 1
        assert merged[0].location.start == 0
        assert merged[0].location.end == 5

    def test_multiple_nonoverlapping(self) -> None:
        features = [
            SeqFeature(FeatureLocation(0, 6), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
            SeqFeature(FeatureLocation(12, 16), type='misc_feature',
                       qualifiers={'label': 'coverage jump > 50', 'inference': 'n'}),
        ]
        merged = merge_overlapping_features(features)
        assert len(merged) == 2
