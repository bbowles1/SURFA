#!/usr/bin/env python3
"""
Annotate: intersect a VCF with a pre-built uORF database.
"""

import argparse
import logging

from surfa.vcf_utils import annotate_vcf

logger = logging.getLogger(__name__)

############
# ANNOTATE #
############


def register(subparsers, parents=None) -> None:
    """Attach the `annotate` subcommand to *subparsers*.

    :param subparsers: Argument sub-parser collection.
    :type subparsers: argparse._SubParsersAction
    """

    parser = subparsers.add_parser(
        "annotate",
        parents=parents or [],
        help="Annotate VCF records that overlap uORFs.",
        description=(
            "Write a VCF containing only records whose REF span overlaps a uORF, "
            "with SURFA uORF annotations added to INFO."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--db",
        required=True,
        help="Path to uorfs.db (created using surfa build command).",
    )

    parser.add_argument(
        "--vcf",
        required=True,
        help="Path to the input VCF (plain text or gzipped).",
    )

    parser.add_argument(
        "--output",
        default="annotated.vcf",
        help="Output VCF file name.",
    )

    parser.add_argument(
        "--split-multiallelic",
        action="store_true",
        help=(
            "Decompose multi-allelic records into one biallelic output record per ALT. "
            "By default, multi-allelic records stay intact and SURFA INFO fields are "
            "written as per-ALT (Number=A) arrays."
        ),
    )

    parser.set_defaults(func=run)


def run(args: argparse.Namespace) -> int:
    """Execute the annotate command.

    :param args: Parsed command line args.
    :type args: argparse.Namespace
    :return: Exit status.
    :rtype: int
    """

    logger.info("Starting annotate: output=%r", args.output)
    logger.debug("Full args: %s", args)

    annotate_vcf(
        args.vcf,
        args.db,
        args.output,
        split_multiallelic=args.split_multiallelic,
    )

    return 0
