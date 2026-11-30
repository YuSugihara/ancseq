import argparse
import sys
from ancseq import __version__


class Params:
    """Parameter handler for ancseq command-line interface."""

    def __init__(self, program_name: str):
        self.program_name = program_name

    def set_options(self, argv=None):
        """Parse and validate command-line arguments."""
        if self.program_name == "ancseq":
            parser: argparse.ArgumentParser = self.ancseq_options()
        else:
            raise ValueError(f"Unsupported program_name: {self.program_name}")

        # Show help when no arguments are provided on the CLI.
        if argv is None and len(sys.argv) == 1:
            parser.print_help()
            parser.exit()

        args = parser.parse_args(argv)
        self._validate_args(parser, args)
        return args

    @staticmethod
    def _validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        if args.threads < 1:
            parser.error("--threads must be >= 1.")
        if not args.asr_only and args.bootstrap < 1000:
            parser.error("--bootstrap must be >= 1000 for IQ-TREE UFBoot / SH-aLRT.")
        if args.max_report < 1:
            parser.error("--max-report must be >= 1.")
        if not (0.0 <= args.min_prob <= 1.0):
            parser.error("--min-prob must be between 0.0 and 1.0.")
        if not (0.0 <= args.min_gap_prob <= 1.0):
            parser.error("--min-gap-prob must be between 0.0 and 1.0.")

    def ancseq_options(self):
        """Build and return the ArgumentParser for ancseq."""
        parser = argparse.ArgumentParser(
            description=f"ancseq version {__version__}",
            formatter_class=argparse.RawTextHelpFormatter,
        )
        parser.usage = "ancseq -s <ALIGNED_FASTA> -m <MODE> -o <OUT_DIR> [-t <INT>]"

        # set options
        parser.add_argument(
            "-s",
            "--seq",
            action="store",
            required=True,
            type=str,
            help="Sequence alignment in FASTA format.",
            metavar="",
        )

        parser.add_argument(
            "-m",
            "--mode",
            required=True,
            type=str,
            help="Sequence type. [DNA/AA/CODON]",
            choices=["DNA", "AA", "CODON"],
            metavar="",
        )

        parser.add_argument(
            "-o",
            "--out",
            action="store",
            required=True,
            type=str,
            help="Output directory. The given name must not exist.",
            metavar="",
        )

        parser.add_argument(
            "-t",
            "--threads",
            action="store",
            default=4,
            type=int,
            help="Number of threads. [4]",
            metavar="",
        )

        parser.add_argument(
            "-b",
            "--bootstrap",
            action="store",
            default=1000,
            type=int,
            help="Replicate for bootstrap (>= 1000). [1000]",
            metavar="",
        )

        parser.add_argument(
            "--max-report",
            action="store",
            default=5,
            type=int,
            help="Maximum number of candidate states to report at the same position. [5]",
            metavar="",
        )

        parser.add_argument(
            "--min-prob",
            action="store",
            default=0.05,
            type=float,
            help="Minimum probability of being reported as an ambiguous site. [0.05]",
            metavar="",
        )

        parser.add_argument(
            "--min-gap-prob",
            action="store",
            default=0.5,
            type=float,
            help="Minimum probability of replacing the ancestral state with a gap. [0.5]",
            metavar="",
        )

        parser.add_argument(
            "--fast",
            action="store_true",
            help="Use -fast option in IQ-TREE [FALSE]",
        )

        parser.add_argument(
            "--model",
            action="store",
            default="MFP",
            type=str,
            help=(
                "Specify substitution model for IQ-TREE. IQ-TREE searches the best substitution\n"
                "model using ModelFinder by default [MFP]"
            ),
            metavar="",
        )

        parser.add_argument(
            "--indel-model",
            action="store",
            default="JC2",
            type=str,
            help="Binary substitution model for IQ-TREE INDEL reconstruction [JC2]",
            metavar="",
        )

        parser.add_argument(
            "--outgroup",
            action="store",
            default=None,
            type=str,
            help="Specify outgroup for IQ-TREE (single ID or comma-separated list). [None]",
            metavar="",
        )

        parser.add_argument(
            "--seed",
            action="store",
            default=None,
            type=int,
            help="Random seed passed to IQ-TREE (-seed) for reproducibility. [None]",
            metavar="",
        )

        parser.add_argument(
            "--stop-codon-prob",
            action="store_true",
            help="Skip calculation of codon probabilities in DNA mode [FALSE]",
        )

        parser.add_argument(
            "--asr-only",
            action="store_true",
            help=(
                "Skip building tree and reconstruct ancestral states only\n"
                "(requires <seq>.treefile alongside input FASTA) [FALSE]"
            ),
        )

        # set version
        parser.add_argument(
            "-v",
            "--version",
            action="version",
            version="%(prog)s {}".format(__version__),
        )
        return parser
