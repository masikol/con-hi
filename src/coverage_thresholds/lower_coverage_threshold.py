
from src.coverage_thresholds.coverage_threshold import CoverageThreshold


class LowerCoverageThreshold(CoverageThreshold):
    # Class represents coverage thresholds for annotating low-coverage regions.

    def __init__(self, cov_threshold_value: int) -> None:
        if cov_threshold_value < 0:
            raise ValueError(
                'Negative value passed to constructor of class '
                f'`{self.__class__}`: `{cov_threshold_value}`'
            )

        self._value: int = cov_threshold_value

        # Zero coverage requires different label
        self._label: str
        if self._value == 0:
            self._label = 'zero coverage'
        else:
            self._label = f'coverage < {self._value}'

    def test_coverage(self, cov: int) -> bool:
        # Function checks if current coverage `cov` is below our threshold
        if cov is None:
            return False

        # Zero coverage requires different behaviour
        if self._value != 0:
            return cov < self._value
        else:
            return cov == 0

    def __repr__(self):
        return f'<LowerCoverageThreshold: {self._value}, label:`{self._label}`>'


class LowerMedianCoverageThreshold(CoverageThreshold):
    # Class represents coverage thresholds for annotating low-coverage regions.

    def __init__(self, cov_threshold_coef: float, median_coverage: float) -> None:
        if cov_threshold_coef < 0:
            raise ValueError(
                'Negative value passed to constructor of class '
                f'`{self.__class__}`: `{cov_threshold_coef}`'
            )

        # Floor product
        self._value: int = int(median_coverage * cov_threshold_coef)

        times_sign: str = b'\xc3\x97'.decode('utf-8')
        self._label: str = 'coverage < ({}{}median) = {}'.format(
            cov_threshold_coef,
            times_sign,
            self._value
        )

    def test_coverage(self, cov: int) -> bool:
        # Function checks if current coverage `cov` is below our threshold
        if cov is None:
            return False

        return cov < self._value

    def __repr__(self):
        return f'<LowerMedianCoverageThreshold: {self._value}, label:`{self._label}`>'
