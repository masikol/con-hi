
import pytest

from src.coverage_thresholds.lower_coverage_threshold import LowerCoverageThreshold, \
                                                             LowerMedianCoverageThreshold

from tests.fixtures import coverage_array_inner
from tests.fixtures import test_bam_fpath, test_coverage_fpath, test_outdir_path
from tests.fixtures import first_test_seq_id


class TestLowerCoverageThreshold:
    # Class for testing class
    #   `src.coverage_thresholds.lower_coverage_threshold.LowerCoverageThreshold`

    def test_invalid_coverage(self) -> None:
        # Test if proper exception is raised on invalid coverage value passed to constructor
        with pytest.raises(ValueError):
            LowerCoverageThreshold(-9)
        # end with
    # end def

    def test_valid_coverage(self) -> None:
        thr_value: int = 7
        cov_threshold: LowerCoverageThreshold = LowerCoverageThreshold(thr_value)

        assert cov_threshold.get_coverage() == thr_value
        assert cov_threshold.get_label() == f'coverage < {thr_value}'
        assert cov_threshold.test_coverage(thr_value - 1) == True
        assert cov_threshold.test_coverage(thr_value) == False
        assert cov_threshold.test_coverage(thr_value + 1) == False
    # end def


    def test_zero_coverage(self) -> None:
        thr_value: int = 0
        cov_threshold: LowerCoverageThreshold = LowerCoverageThreshold(thr_value)

        assert cov_threshold.get_coverage() == thr_value
        assert cov_threshold.get_label() == 'zero coverage'
        assert cov_threshold.test_coverage(thr_value) == True
        assert cov_threshold.test_coverage(thr_value + 1) == False
    # end def
# end class


class TestLowerMedianCoverageThreshold:
    # Class for testing class
    #   `src.coverage_thresholds.lower_coverage_threshold.LowerMedianCoverageThreshold`

    times_sign = b'\xc3\x97'.decode('utf-8')

    def test_invalid_coverage(self, coverage_array_inner) -> None:
        # Test if proper exception is raised on invalid coefficient passed to constructor
        with pytest.raises(ValueError):
            LowerMedianCoverageThreshold(-9, coverage_array_inner.median_coverage)
        # end with
    # end def

    def test_valid_coverage(self, coverage_array_inner) -> None:
        thr_coef: float = 0.5
        cov_threshold: LowerMedianCoverageThreshold = LowerMedianCoverageThreshold(
            thr_coef,
            coverage_array_inner.median_coverage
        )

        median_coverage: float = 2.0
        final_thr_value: int = int(median_coverage * thr_coef)

        assert cov_threshold.get_coverage() == final_thr_value
        assert cov_threshold.get_label() == 'coverage < ({}{}median) = {}'.format(
            thr_coef, self.times_sign, final_thr_value
        )
        assert cov_threshold.test_coverage(final_thr_value - 1) == True
        assert cov_threshold.test_coverage(final_thr_value) == False
        assert cov_threshold.test_coverage(final_thr_value + 1) == False
    # end def
# end class
