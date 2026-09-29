
import logging
import subprocess as sp
from typing import List, Tuple, Iterator

from src.platform import platf_depend_exit
from src.coverage_array import CoverageArray


def count_coverage(bam_fpath: str,
                   target_seq_id: str,
                   coverage_fpath: str,
                   threads: int) -> str:
    # Function counts coverages for all sequences from input fasta file.
    # :param bam_fpath: path to bam file;
    # :param target_seq_id: target sequence id to count coverage for;
    # :param coverage_fpath: path to coverage file;
    # :param threads: total number of threads that samtools may use;
    # Returns path to file that contains coverage:
    #   first column -- sequence id, second column -- position, third column -- coverage.

    # Obtain command to run
    samtools_depth_cmd: str = _conf_samtools_depth_cmd(
        bam_fpath,
        target_seq_id,
        coverage_fpath,
        threads,
    )

    # Run the command
    pipe: sp.Popen = sp.Popen(samtools_depth_cmd, shell=True, stdout=sp.PIPE, stderr=sp.PIPE)
    stdout_stderr: Tuple[bytes, bytes] = pipe.communicate()

    # Print error if it occures
    if pipe.returncode != 0:
        logging.error('An error occured while running `samtools depth`')
        logging.error(stdout_stderr[1].decode('utf-8'))
        platf_depend_exit(pipe.returncode)
    # end if

    return coverage_fpath
# end def


def get_coverage_for_reference(coverage_fpath: str) -> CoverageArray:
    # Function retrieves coverage array for a single sequence from input fasta file.
    # :param coverage_fpath: path to coverage file;

    coverages: Iterator[int]

    # Read the coverage file
    with open(coverage_fpath, 'r') as cov_file:
        lines: Iterator[str] = tuple(
            map(
                lambda line: line.strip(),
                cov_file.readlines()
            )
        )
    # end with

    if len(lines) == 0:
        raise MissingCoveragesError()
    # end if

    # Parse coverage
    coverages = map(
        lambda x: int(x.strip().split('\t')[2]),
        lines
    )

    # Convert `coverages` to CoverageArray
    cov_array: CoverageArray = CoverageArray(coverages)

    return cov_array
# end def


def _conf_samtools_depth_cmd(bam_fpath: str,
                             target_seq_id: str,
                             coverage_fpath: str,
                             threads: int) -> str:
    # Function configures command to count coverages.
    # :param bam_fpath: path to bam file;
    # :param target_seq_id: target sequence id to count coverage for;
    # :param coverage_fpath: path to coverage file;
    # :param threads: total number of threads that samtools may use;

    # Samtools option `-@` accepts number of *additional* threads.
    #   With a single thread, no option is passed at all thus letting
    #   samtools use its own default value.
    threads_options: List[str] = list()
    if threads > 1:
        threads_options.append(f'-@ {threads - 1}')
    # end if

    return ' '.join(
        [
            'samtools',
            'depth',
            f'-r {target_seq_id}',
            '-a',
            '-J',
            '-g 256',
        ] + threads_options + [
            f'-o {coverage_fpath}',
            bam_fpath,
        ]
    )
# end def


class MissingCoveragesError(Exception):
    pass
# end class
