
from typing import List

import pytest
from Bio.SeqFeature import SeqFeature

import src.obtain_coverage as oc
import src.highlight_features as hlft
from src.coverage_array import CoverageArray
from src.coverage_thresholds.lower_coverage_threshold import LowerCoverageThreshold

from tests.fixtures import test_bam_fpath, test_outfpath, \
                           test_outdir_path, test_coverage_fpath, \
                           first_test_seq_id, second_test_seq_id, third_test_seq_id, \
                           coverage_array_inner, coverage_array_edge, \
                           coverage_array_inner_upper, \
                           nonzero_cov_threshold, \
                           upper_cov_threshold, \
                           upper_median_cov_threshold


@pytest.fixture
def zero_cov_threshold() -> LowerCoverageThreshold:
    return LowerCoverageThreshold(0)
# end def


class TestHighlightCoverageFeatures:
    # Class for testing fuction `src.highlight_features.highlight_coverage_features`

    def test_highlight_inner_region(self, coverage_array_inner, nonzero_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single inner low-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner,
            nonzero_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]

        # Test feature location(s)
        expected_start_pos: int = 23 - 1 # to 0-based (1-based position is 23)
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 49
        assert ftr.location.end   == expected_end_pos

        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = nonzero_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_inner_zerocov_region(self, coverage_array_inner, zero_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single inner zero-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner,
            zero_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]

        # Test feature location(s)
        expected_start_pos: int = 27 - 1 # to 0-based (1-based position is 23)
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 40
        assert ftr.location.end   == expected_end_pos

        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = zero_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_edge_region(self, coverage_array_edge, nonzero_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single edge low-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_edge,
            nonzero_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]

        # Test feature location(s)
        expected_start_pos: int = 35 - 1 # to 0-based (1-based position is 23)
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 70
        assert ftr.location.end   == expected_end_pos

        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = nonzero_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_upper_inner_region(self,
                                          coverage_array_inner_upper,
                                          upper_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single inner high-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner_upper,
            upper_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]
        # Test feature location(s)
        expected_start_pos: int = 13 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 52
        assert ftr.location.end   == expected_end_pos


        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = upper_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_upper_edge_region(self,
                                         coverage_array_inner,
                                         upper_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single edge high-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner,
            upper_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 2
        assert len(feature_list) == expected_feature_num

        # Test feature location(s)
        # Feature #1
        ftr: SeqFeature = feature_list[0]

        expected_start_pos: int = 1 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 22
        assert ftr.location.end   == expected_end_pos

        # Feature #2
        ftr: SeqFeature = feature_list[1]

        expected_start_pos: int = 50 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 70
        assert ftr.location.end   == expected_end_pos

        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = upper_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_upper_median_inner_region(self,
                                                 coverage_array_inner_upper,
                                                 upper_median_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single inner high-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner_upper,
            upper_median_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]
        # Test feature location(s)
        expected_start_pos: int = 13 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 52
        assert ftr.location.end   == expected_end_pos


        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = upper_median_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def


    def test_highlight_upper_median_edge_region(self,
                                                coverage_array_inner,
                                                upper_median_cov_threshold) -> None:
        # Function tests how `highlight_coverage_features` deals
        #   with single edge high-coverage region

        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_coverage_features(
            coverage_array_inner,
            upper_median_cov_threshold,
            note
        )

        # Test number of features
        expected_feature_num: int = 2
        assert len(feature_list) == expected_feature_num

        # Test feature location(s)
        # Feature #1
        ftr: SeqFeature = feature_list[0]

        expected_start_pos: int = 1 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 22
        assert ftr.location.end   == expected_end_pos

        # Feature #2
        ftr: SeqFeature = feature_list[1]

        expected_start_pos: int = 50 - 1 # to 0-based position
        assert ftr.location.start == expected_start_pos
        expected_end_pos: int = 70
        assert ftr.location.end   == expected_end_pos

        # Test feature type
        expected_feature_type: str = 'misc_feature'
        assert ftr.type == expected_feature_type

        # Test feature label
        expected_label: str = upper_median_cov_threshold.get_label()
        assert ftr.qualifiers['label'] == expected_label

        # Test feature note
        expected_note: str = note
        assert ftr.qualifiers['note'] == expected_note
    # end def
# end class


class TestHighlightJumpFeatures:
    # Class for testing function `src.highlight_features.highlight_jump_features`

    def test_no_jumps(self) -> None:
        # Function tests that no features are produced when adjacent coverages are close

        cov_array: CoverageArray = CoverageArray([10, 12, 11, 14, 13])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            1,
            note
        )

        assert len(feature_list) == 0
    # end def

    def test_single_jump(self) -> None:
        # Function tests detection of a single coverage jump with default step

        cov_array: CoverageArray = CoverageArray([10, 10, 100, 100, 100])
        note: str = 'some note whatever'

        threshold: int = 50

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            threshold,
            1,
            note
        )

        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num

        ftr: SeqFeature = feature_list[0]

        # Jump is between positions 1 and 2 (0-based) > feature `2..2`
        assert ftr.location.start == 2
        assert ftr.location.end == 3
        assert ftr.type == 'misc_feature'
        assert ftr.qualifiers['label'] == f'coverage jump > {threshold}'
        assert ftr.qualifiers['note'] == note
    # end def

    def test_jump_down(self) -> None:
        # Function tests detection of a downward coverage jump

        cov_array: CoverageArray = CoverageArray([100, 100, 10, 10])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            1,
            note
        )

        expected_feature_num: int = 1
        assert len(feature_list) == expected_feature_num
        assert feature_list[0].location.start == 2
        assert feature_list[0].location.end == 3
    # end def

    def test_multiple_jumps(self) -> None:
        # Function tests detection of multiple coverage jumps

        cov_array: CoverageArray = CoverageArray([10, 100, 100, 10, 10, 100])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            1,
            note
        )

        expected_feature_num: int = 3
        assert len(feature_list) == expected_feature_num
        assert [f.location.start for f in feature_list] == [1, 3, 5]
        assert [f.location.end for f in feature_list]   == [2, 4, 6]
    # end def

    def test_threshold_strictly_greater(self) -> None:
        # Function tests that jump equal to threshold is not annotated

        cov_array: CoverageArray = CoverageArray([10, 60])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            1,
            note
        )

        assert len(feature_list) == 0
    # end def

    def test_different_thresholds_same_jump(self) -> None:
        # Function tests that different thresholds yield different labels

        cov_array: CoverageArray = CoverageArray([10, 100])
        note: str = 'some note whatever'

        features_50: List[SeqFeature] = hlft.highlight_jump_features(cov_array, 50, 1, note)
        features_75: List[SeqFeature] = hlft.highlight_jump_features(cov_array, 75, 1, note)

        assert len(features_50) == 1
        assert len(features_75) == 1
        assert features_50[0].qualifiers['label'] == 'coverage jump > 50'
        assert features_75[0].qualifiers['label'] == 'coverage jump > 75'
    # end def

    def test_step_detects_jump(self) -> None:
        # Function tests detection of a jump using a step greater than 1

        cov_array: CoverageArray = CoverageArray([10, 10, 10, 10, 10, 100, 100])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            5,
            note
        )

        # i=0: cov[0]=10 vs cov[5]=100 -> feature 1..6 (0-based start 1, end 6)
        # i=1: cov[1]=10 vs cov[6]=100 -> feature 2..7 (0-based start 2, end 7)
        assert len(feature_list) == 2
        assert [f.location.start for f in feature_list] == [1, 2]
        assert [f.location.end for f in feature_list]   == [6, 7]
        assert all(f.qualifiers['label'] == 'coverage jump > 50' for f in feature_list)
    # end def

    def test_step_larger_than_sequence(self) -> None:
        # Function tests that a step exceeding sequence length yields no features

        cov_array: CoverageArray = CoverageArray([10, 100])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            5,
            note
        )

        assert len(feature_list) == 0
    # end def

    def test_step_boundary(self) -> None:
        # Function tests a step that reaches the last position exactly

        cov_array: CoverageArray = CoverageArray([10, 10, 10, 100])
        note: str = 'some note whatever'

        feature_list: List[SeqFeature] = hlft.highlight_jump_features(
            cov_array,
            50,
            3,
            note
        )

        assert len(feature_list) == 1
        assert feature_list[0].location.start == 1
        assert feature_list[0].location.end == 4
    # end def
# end class
