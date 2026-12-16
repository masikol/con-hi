
import os
import sys
from typing import List, Sequence

import pytest

import src.arguments as args

from tests.fixtures import test_outdir_path
from tests.fixtures import test_fasta_fpath, \
                           test_bam_fpath, \
                           test_coverage_fpath, \
                           test_outfpath


@pytest.fixture
def some_args() -> args.HighlighterArgs:
    return args.HighlighterArgs(
        target_fasta_fpath=None,
        target_seq_ids=set(),
        bam_fpath=None,
        outfpath=os.path.join(os.getcwd(), 'highlighted_sequence.gbk'),
        lower_coverage_thresholds=(10, 15, 20),
        upper_coverage_thresholds=(50, 100),
        upper_coverage_coefficients=(1.5, 2.0),
        lower_coverage_coefficients=(0.5, 0.7),
        jump_thresholds=(50,),
        jump_step=1,
        disable_zero_cov_output=False,
        min_feature_len=5,
        topology='linear',
        organism='.',
        keep_tmp_cov_file=False,
        output_format='genbank',
        threads=1,
        tmpdir=None
    )
# end def


# === Fixtures for function `src.arguments._parse_options` ===

@pytest.fixture
def opts_all_is_ok_short_options(test_fasta_fpath,
                                 test_bam_fpath,
                                 test_outfpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-o', test_outfpath],
        ['-c', '10,20'],
        ['-C', '50,100'],
        ['-X', '1.5,2.0'],
        ['-n', ''],
        ['-x', '0.5,0.7'],
        ['-j', '50,75'],
        ['-s', '5'],
    ]
# end def

@pytest.fixture
def opts_all_is_ok_long_options(test_fasta_fpath, test_bam_fpath, test_outfpath) -> List[List[str]]:
    return [
        ['--target-fasta', test_fasta_fpath],
        ['--bam', test_bam_fpath],
        ['--outfile', test_outfpath],
        ['--lower-coverage-thresholds', '10,20'],
        ['--upper-coverage-thresholds', '50,100'],
        ['--upper-coverage-coefficients', '1.5,2.0'],
        ['--no-zero-output', ''],
        ['--circular', ''],
        ['--organism', 'Czort lysy'],
        ['--lower-coverage-coefficients', '0.5,0.7'],
        ['--jump-thresholds', '50,75'],
        ['--jump-step', '5'],
    ]
# end def

@pytest.fixture
def opts_invalid_fasta(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', 'TRASH' + test_fasta_fpath], # <- non-extant file
        ['-b', test_bam_fpath],
        ['-c', '10,20'],
    ]
# end def

@pytest.fixture
def opts_fasta_not_fasta(test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_bam_fpath], # <- path to bam, not fasta
        ['-b', test_bam_fpath],
        ['-c', '10,20'],
    ]
# end def

@pytest.fixture
def opts_invalid_bam(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', 'TRASH' + test_bam_fpath], # <- non-extant file
        ['-c', '10,20'],
    ]
# end def

@pytest.fixture
def opts_bam_not_bam(test_fasta_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath], # <- path to fasta, not bam
        ['-b', test_fasta_fpath],
        ['-c', '10,20'],
    ]
# end def

@pytest.fixture
def opts_NAN_threshold(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', '10,2X'], # <- non-numeric threshold
    ]
# end def

@pytest.fixture
def opts_zero_threshold(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', '0,20'], # <- zero threshold
    ]
# end def

@pytest.fixture
def opts_negative_threshold(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', '-1,20'], # <- negative threshold
    ]
# end def

@pytest.fixture
def opts_keep_zero_threshold(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', '10,20'],
    ]
# end def

@pytest.fixture
def opts_disable_zero_threshold(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', '10,20'],
        ['-n', '']
    ]
# end def

@pytest.fixture
def opts_thresholds_off(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-c', 'off']
    ]
# end def

@pytest.fixture
def opts_coefficients_off(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-X', 'off']
    ]
# end def

@pytest.fixture
def opts_lower_coefficients_off(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-x', 'off']
    ]
# end def

@pytest.fixture
def opts_jump_thresholds_off(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-j', 'off']
    ]
# end def

@pytest.fixture
def opts_jump_thresholds_invalid(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-j', '50,zhopa']
    ]
# end def

@pytest.fixture
def opts_jump_step_ok(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-j', '50,75'],
        ['-s', '5']
    ]
# end def

@pytest.fixture
def opts_jump_step_zero(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-s', '0']
    ]
# end def

@pytest.fixture
def opts_jump_step_negative(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-s', '-1']
    ]
# end def

@pytest.fixture
def opts_jump_step_invalid(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-s', 'zhopa']
    ]
# end def

@pytest.fixture
def threads_acceptable() -> str:
    # Function returns a thread count that is valid on any machine
    available_threads: int = args._get_available_threads()
    return str(min(2, available_threads))
# end def

@pytest.fixture
def opts_threads_ok(test_fasta_fpath, test_bam_fpath, threads_acceptable) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-t', threads_acceptable]
    ]
# end def

@pytest.fixture
def opts_threads_long_ok(test_fasta_fpath, test_bam_fpath, threads_acceptable) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['--threads', threads_acceptable]
    ]
# end def

@pytest.fixture
def opts_threads_NAN(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-t', '2X'] # <- non-numeric number of threads
    ]
# end def

@pytest.fixture
def opts_threads_zero(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-t', '0'] # <- zero threads
    ]
# end def

@pytest.fixture
def opts_threads_negative(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['-t', '-1'] # <- negative number of threads
    ]
# end def

@pytest.fixture
def opts_threads_too_many(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        # ~~~ more threads than the machine has
        ['-t', str(args._get_available_threads() + 1)]
    ]
# end def

@pytest.fixture
def opts_tmpdir_ok(test_fasta_fpath, test_bam_fpath) -> List[List[str]]:
    return [
        ['-f', test_fasta_fpath],
        ['-b', test_bam_fpath],
        ['--tmpdir', 'some/relative/tmp/dir']
    ]
# end def


# === Fixtures for function `src.arguments.parse_arguments` ===

@pytest.fixture
def cmd_all_ok_short_options(test_fasta_fpath, test_bam_fpath, test_outfpath, threads_acceptable) -> Sequence[str]:
    return [
        'con-hi',
        '-f', test_fasta_fpath,
        '-b', test_bam_fpath,
        '-o', test_outfpath,
        '-c', '10,20',
        '-X', '1.5,2.0',
        '-n',
        '-t', threads_acceptable,
    ]
# end def

@pytest.fixture
def cmd_all_ok_long_options(test_fasta_fpath, test_bam_fpath, test_outfpath) -> Sequence[str]:
    return [
        'con-hi',
        '--target-fasta', test_fasta_fpath,
        '--bam', test_bam_fpath,
        '--outfile', test_outfpath,
        '--lower-coverage-thresholds', '10,20',
        '--upper-coverage-thresholds', '50,100',
        '--upper-coverage-coefficients', '1.5,2.0',
        '--no-zero-output',
        '--circular',
        '--organism', 'Czort lysy'
    ]
# end def

@pytest.fixture
def cmd_positional_args(test_fasta_fpath, test_bam_fpath) -> Sequence[str]:
    return [
        'con-hi',
        '-f', test_fasta_fpath,
        '-b', test_bam_fpath,
        '-c', '10,', '20',
        #          ~~~
        #          imitates space between threshold values
    ]
# end def

@pytest.fixture
def cmd_fasta_missing(test_bam_fpath) -> Sequence[str]:
    return [
        'con-hi',
        '-b', test_bam_fpath,
    ]
# end def

@pytest.fixture
def cmd_bam_missing(test_fasta_fpath) -> Sequence[str]:
    return [
        'con-hi',
        '-f', test_fasta_fpath,
    ]
# end def


def test_is_fasta(test_fasta_fpath, test_bam_fpath, test_coverage_fpath) -> None:
    # Function for testing function `src.arguments._is_fasta`
    assert args._is_fasta(test_fasta_fpath)
    assert not args._is_fasta(test_bam_fpath)
    assert not args._is_fasta(test_coverage_fpath)
# end def


def test_is_bam(test_fasta_fpath, test_bam_fpath, test_coverage_fpath) -> None:
    # Function for testing function `src.arguments._is_bam`
    assert args._is_bam(test_bam_fpath)
    assert not args._is_bam(test_fasta_fpath)
    assert not args._is_bam(test_coverage_fpath)
# end def


def test_coverage_not_parsable() -> None:
    # Function for testing function `src.arguments._coverage_not_parsable`
    assert args._coverage_not_parsable('-1')
    assert args._coverage_not_parsable('0')
    assert args._coverage_not_parsable('0.8')
    assert args._coverage_not_parsable('ass')
    assert not args._coverage_not_parsable('1')
    assert not args._coverage_not_parsable('12')
# end def


def test_coefficient_not_parsable() -> None:
    # Function for testing function `src.arguments._coefficient_not_parsable`
    assert args._coefficient_not_parsable('-1.2')
    assert args._coefficient_not_parsable('-0.2')
    assert not args._coefficient_not_parsable('0')
    assert args._coefficient_not_parsable('ass')
    assert not args._coefficient_not_parsable('0.2')
    assert not args._coefficient_not_parsable('1.8')
    assert not args._coefficient_not_parsable('12.5')
# end def


def test_add_zero_theshold(some_args) -> None:
    # Function for testing function `src.arguments._add_zero_theshold`
    args._add_zero_theshold(some_args)

    expected_zero_coverage: int = 0
    assert some_args.lower_coverage_thresholds[0] == expected_zero_coverage
# end def


def test_get_available_threads() -> None:
    # Function for testing function `src.arguments._get_available_threads`
    available_threads: int = args._get_available_threads()

    assert isinstance(available_threads, int)
    assert available_threads >= 1
# end def


class TestParseOptions:
    # Class for testing function `src.arguments._parse_options`

    def test_opts_all_is_ok_short_options(self, opts_all_is_ok_short_options) -> None:
        # Function tests how `_parse_options` parses correct short options

        test_args: args.HighlighterArgs = args._parse_options(opts_all_is_ok_short_options)

        assert test_args.target_fasta_fpath == opts_all_is_ok_short_options[0][1]
        assert test_args.bam_fpath == opts_all_is_ok_short_options[1][1]
        assert test_args.outfpath == opts_all_is_ok_short_options[2][1]
        assert test_args.disable_zero_cov_output == True
        assert test_args.topology == 'linear'
        assert test_args.organism == '.'

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.lower_coverage_thresholds)
        )
        expected_threshold_repr: str = opts_all_is_ok_short_options[3][1]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.upper_coverage_thresholds)
        )
        expected_threshold_repr: str = opts_all_is_ok_short_options[4][1]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.upper_coverage_coefficients)
        )
        expected_coef_repr: str = opts_all_is_ok_short_options[5][1]
        assert obtained_coef_repr == expected_coef_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.lower_coverage_coefficients)
        )
        expected_coef_repr: str = opts_all_is_ok_short_options[7][1]
        assert obtained_coef_repr == expected_coef_repr

        obtained_jump_repr: str = ','.join(
            map(str, test_args.jump_thresholds)
        )
        expected_jump_repr: str = opts_all_is_ok_short_options[8][1]
        assert obtained_jump_repr == expected_jump_repr

        expected_jump_step: int = int(opts_all_is_ok_short_options[9][1])
        assert test_args.jump_step == expected_jump_step
    # end def


    def test_opts_all_is_ok_long_options(self, opts_all_is_ok_long_options) -> None:
        # Function tests how `_parse_options` parses correct long options

        test_args: args.HighlighterArgs = args._parse_options(opts_all_is_ok_long_options)

        assert test_args.target_fasta_fpath == opts_all_is_ok_long_options[0][1]
        assert test_args.bam_fpath == opts_all_is_ok_long_options[1][1]
        assert test_args.outfpath == opts_all_is_ok_long_options[2][1]
        assert test_args.disable_zero_cov_output == True
        assert test_args.topology == 'circular'
        assert test_args.organism == opts_all_is_ok_long_options[8][1]

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.lower_coverage_thresholds)
        )
        expected_threshold_repr: str = opts_all_is_ok_long_options[3][1]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.upper_coverage_thresholds)
        )
        expected_threshold_repr: str = opts_all_is_ok_long_options[4][1]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.upper_coverage_coefficients)
        )
        expected_coef_repr: str = opts_all_is_ok_long_options[5][1]
        assert obtained_coef_repr == expected_coef_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.lower_coverage_coefficients)
        )
        expected_coef_repr: str = opts_all_is_ok_long_options[9][1]
        assert obtained_coef_repr == expected_coef_repr

        obtained_jump_repr: str = ','.join(
            map(str, test_args.jump_thresholds)
        )
        expected_jump_repr: str = opts_all_is_ok_long_options[10][1]
        assert obtained_jump_repr == expected_jump_repr

        expected_jump_step: int = int(opts_all_is_ok_long_options[11][1])
        assert test_args.jump_step == expected_jump_step
    # end def

    def test_opts_invalid_fasta(self, opts_invalid_fasta) -> None:
        # Function tests how `_parse_options` parses options
        #   where target fasta file does not exist

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_invalid_fasta)
        # end with
    # end def

    def test_opts_fasta_not_fasta(self, opts_fasta_not_fasta) -> None:
        # Function tests how `_parse_options` parses options
        #   where non-fasta file is specified as target fasta file

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_fasta_not_fasta)
        # end with
    # end def

    def test_opts_invalid_bam(self, opts_invalid_bam) -> None:
        # Function tests how `_parse_options` parses options
        #   where bam file does not exist

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_invalid_bam)
        # end with
    # end def

    def test_opts_bam_not_bam(self, opts_bam_not_bam) -> None:
        # Function tests how `_parse_options` parses options
        #   where non-bam file is specified as bam file

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_bam_not_bam)
        # end with
    # end def

    def test_opts_NAN_threshold(self, opts_NAN_threshold) -> None:
        # Function tests how `_parse_options` parses options
        #   where non-numeric threshold is specified

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_NAN_threshold)
        # end with
    # end def

    def test_opts_zero_threshold(self, opts_zero_threshold) -> None:
        # Function tests how `_parse_options` parses options
        #   where zero threshold is specified

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_zero_threshold)
        # end with
    # end def

    def test_opts_negative_threshold(self, opts_negative_threshold) -> None:
        # Function tests how `_parse_options` parses options
        #   where negative threshold is specified

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_negative_threshold)
        # end with
    # end def

    def test_opts_keep_zero_threshold(self, opts_keep_zero_threshold) -> None:
        # Function tests how `_parse_options` adds zero threshold

        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)

        assert test_args.disable_zero_cov_output == False

        zero_coverage: int = 0
        # Zero threshold should be first
        first_coverage_value: int = test_args.lower_coverage_thresholds[0]

        assert zero_coverage == first_coverage_value
    # end def

    def test_opts_disable_zero_threshold(self, opts_disable_zero_threshold) -> None:
        # Function tests how `_parse_options` disables zero threshold

        test_args: args.HighlighterArgs = args._parse_options(opts_disable_zero_threshold)

        assert test_args.disable_zero_cov_output == True

        zero_coverage: int = 0
        assert not zero_coverage in test_args.lower_coverage_thresholds
    # end def

    def test_opts_thresholds_off(self, opts_thresholds_off):
        # Function tests how `_parse_options` turns lower_coverage_thresholds off
        test_args: args.HighlighterArgs = args._parse_options(opts_thresholds_off)
        assert len(test_args.lower_coverage_thresholds) == 0
    # end def

    def test_opts_coefficients_off(self, opts_coefficients_off):
        # Function tests how `_parse_options` turns upper_coverage_coefficients off
        test_args: args.HighlighterArgs = args._parse_options(opts_coefficients_off)
        assert len(test_args.upper_coverage_coefficients) == 0
    # end def

    def test_opts_lower_coefficients_default(self, opts_keep_zero_threshold) -> None:
        # Function tests that `_parse_options` defaults to a coefficient of 0.2
        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)
        assert test_args.lower_coverage_coefficients == (0.2,)
    # end def

    def test_opts_lower_coefficients_off(self, opts_lower_coefficients_off):
        # Function tests how `_parse_options` turns lower_coverage_coefficients off
        test_args: args.HighlighterArgs = args._parse_options(opts_lower_coefficients_off)
        assert len(test_args.lower_coverage_coefficients) == 0
    # end def

    def test_opts_jump_thresholds_default(self, opts_keep_zero_threshold) -> None:
        # Function tests that `_parse_options` defaults jump thresholds to a single value

        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)

        assert test_args.jump_thresholds == (50,)
    # end def

    def test_opts_jump_thresholds_off(self, opts_jump_thresholds_off):
        # Function tests how `_parse_options` turns jump thresholds off

        test_args: args.HighlighterArgs = args._parse_options(opts_jump_thresholds_off)
        assert len(test_args.jump_thresholds) == 0
    # end def

    def test_opts_jump_thresholds_invalid(self, opts_jump_thresholds_invalid):
        # Function tests how `_parse_options` handles invalid jump thresholds

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_jump_thresholds_invalid)
        # end with
    # end def

    def test_opts_jump_step_default(self, opts_keep_zero_threshold) -> None:
        # Function tests that `_parse_options` defaults jump step to 1

        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)

        assert test_args.jump_step == 1
    # end def

    def test_opts_jump_step_ok(self, opts_jump_step_ok) -> None:
        # Function tests how `_parse_options` parses jump step

        test_args: args.HighlighterArgs = args._parse_options(opts_jump_step_ok)

        assert test_args.jump_step == 5
        assert test_args.jump_thresholds == (50, 75)
    # end def

    def test_opts_jump_step_zero(self, opts_jump_step_zero) -> None:
        # Function tests how `_parse_options` handles zero jump step

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_jump_step_zero)
        # end with
    # end def

    def test_opts_jump_step_negative(self, opts_jump_step_negative) -> None:
        # Function tests how `_parse_options` handles negative jump step

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_jump_step_negative)
        # end with
    # end def

    def test_opts_jump_step_invalid(self, opts_jump_step_invalid) -> None:
        # Function tests how `_parse_options` handles non-numeric jump step

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_jump_step_invalid)
        # end with
    # end def

    def test_opts_threads_default(self, opts_keep_zero_threshold) -> None:
        # Function tests that `_parse_options` defaults to a single thread

        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)

        default_threads: int = 1
        assert test_args.threads == default_threads
    # end def

    def test_opts_threads_ok(self, opts_threads_ok, threads_acceptable) -> None:
        # Function tests how `_parse_options` parses number of threads

        test_args: args.HighlighterArgs = args._parse_options(opts_threads_ok)

        assert test_args.threads == int(threads_acceptable)
    # end def

    def test_opts_threads_long_ok(self, opts_threads_long_ok, threads_acceptable) -> None:
        # Function tests how `_parse_options` parses long form of threads option

        test_args: args.HighlighterArgs = args._parse_options(opts_threads_long_ok)

        assert test_args.threads == int(threads_acceptable)
    # end def

    def test_opts_threads_NAN(self, opts_threads_NAN) -> None:
        # Function tests how `_parse_options` handles non-numeric number of threads

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_threads_NAN)
        # end with
    # end def

    def test_opts_threads_zero(self, opts_threads_zero) -> None:
        # Function tests how `_parse_options` handles zero number of threads

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_threads_zero)
        # end with
    # end def

    def test_opts_threads_negative(self, opts_threads_negative) -> None:
        # Function tests how `_parse_options` handles negative number of threads

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_threads_negative)
        # end with
    # end def

    def test_opts_threads_too_many(self, opts_threads_too_many) -> None:
        # Function tests how `_parse_options` handles number of threads
        #   exceeding the number of threads available on the machine

        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args._parse_options(opts_threads_too_many)
        # end with
    # end def

    def test_opts_tmpdir_default(self, opts_keep_zero_threshold) -> None:
        # Function tests that `_parse_options` defaults to no temporary directory

        test_args: args.HighlighterArgs = args._parse_options(opts_keep_zero_threshold)

        assert test_args.tmpdir is None
    # end def

    def test_opts_tmpdir_ok(self, opts_tmpdir_ok) -> None:
        # Function tests how `_parse_options` parses temporary directory

        test_args: args.HighlighterArgs = args._parse_options(opts_tmpdir_ok)

        expected: str = os.path.abspath(opts_tmpdir_ok[2][1])
        assert test_args.tmpdir == expected
    # end def
# end class


class TestParseArguments:
    # Class for testing function `src.arguments.parse_arguments`

    def test_cmd_all_ok_short_options(self, cmd_all_ok_short_options, threads_acceptable) -> None:
        # Function tests how `parse_arguments` parses correct short options

        # Backup argv
        buff_argv: List[str] = sys.argv
        # Set test argv
        sys.argv = cmd_all_ok_short_options

        # Parse arguments
        test_args: args.HighlighterArgs = args.parse_arguments()

        # Restore argv
        argv = buff_argv

        assert test_args.target_fasta_fpath == cmd_all_ok_short_options[2]
        assert test_args.bam_fpath == cmd_all_ok_short_options[4]
        assert test_args.outfpath == cmd_all_ok_short_options[6]
        assert test_args.disable_zero_cov_output == True
        assert test_args.topology == 'linear'
        assert test_args.organism == '.'
        assert test_args.threads == int(threads_acceptable)

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.lower_coverage_thresholds)
        )
        expected_threshold_repr: str = cmd_all_ok_short_options[8]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.upper_coverage_coefficients)
        )
        expected_coef_repr: str = cmd_all_ok_short_options[10]
        assert obtained_coef_repr == expected_coef_repr
    # end def

    def test_cmd_all_ok_long_options(self, cmd_all_ok_long_options) -> None:
        # Function tests how `parse_arguments` parses correct long options

        # Backup argv
        buff_argv: List[str] = sys.argv
        # Set test argv
        sys.argv = cmd_all_ok_long_options

        # Parse arguments
        test_args: args.HighlighterArgs = args.parse_arguments()

        # Restore argv
        argv = buff_argv

        assert test_args.target_fasta_fpath == cmd_all_ok_long_options[2]
        assert test_args.bam_fpath == cmd_all_ok_long_options[4]
        assert test_args.outfpath == cmd_all_ok_long_options[6]
        assert test_args.disable_zero_cov_output == True
        assert test_args.topology == 'circular'
        assert test_args.organism == cmd_all_ok_long_options[16]

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.lower_coverage_thresholds)
        )
        expected_threshold_repr: str = cmd_all_ok_long_options[8]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_threshold_repr: str = ','.join(
            map(str, test_args.upper_coverage_thresholds)
        )
        expected_threshold_repr: str = cmd_all_ok_long_options[10]
        assert obtained_threshold_repr == expected_threshold_repr

        obtained_coef_repr: str = ','.join(
            map(str, test_args.upper_coverage_coefficients)
        )
        expected_coef_repr: str = cmd_all_ok_long_options[12]
        assert obtained_coef_repr == expected_coef_repr
    # end def

    def test_cmd_positional_args(self, cmd_positional_args) -> None:
        # Function tests how `parse_arguments` parses command line
        #    with positional arguments

        # Backup argv
        buff_argv: List[str] = sys.argv
        # Set test argv
        sys.argv = cmd_positional_args

        # Parse arguments
        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args.parse_arguments()
        # end with

        # Restore argv
        argv = buff_argv
    # end def

    def test_cmd_fasta_missing(self, cmd_fasta_missing) -> None:
        # Function tests how `parse_arguments` parses command line
        #    with positional arguments

        # Backup argv
        buff_argv: List[str] = sys.argv
        # Set test argv
        sys.argv = cmd_fasta_missing

        # Parse arguments
        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args.parse_arguments()
        # end with

        # Restore argv
        argv = buff_argv
    # end def

    def test_cmd_bam_missing(self, cmd_bam_missing) -> None:
        # Function tests how `parse_arguments` parses command line
        #    with positional arguments

        # Backup argv
        buff_argv: List[str] = sys.argv
        # Set test argv
        sys.argv = cmd_bam_missing

        # Parse arguments
        with pytest.raises(SystemExit):
            test_args: args.HighlighterArgs = args.parse_arguments()
        # end with

        # Restore argv
        argv = buff_argv
    # end def
# end class
