"""Utilities for intersecting a VCF with a built SURFA uORF database.

The SURFA database stores uORF coordinates relative to the concatenated transcript
FASTA sequence. This module reconstructs the genomic footprint of each uORF from the
``utr`` table, then reports VCF records whose REF span overlaps that footprint.

Coordinates follow the repository conventions:

* VCF ``POS`` and database genomic ``start``/``end`` are 1-based, inclusive.
* ``uorfs.rel_start_pos``/``rel_stop_pos`` are 0-based, half-open offsets into the
  transcript FASTA.
"""

from __future__ import annotations

import bisect
import gzip
import logging
import os
import shutil
import sqlite3
import tempfile
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass

import pysam
import pysam.bcftools
from pysam.utils import SamtoolsError

logger = logging.getLogger(__name__)

__all__ = [
    "annotate_vcf",
    "collect_uorf_hits",
    "ensure_tabix_vcf",
    "interpret_variant",
    "load_uorf_segments",
]


@dataclass(frozen=True)
class UorfSegment:
    """A genomic interval occupied by part of a uORF.

    :param chrom: Chromosome/contig name as stored in the SURFA database.
    :param start: 1-based inclusive genomic start.
    :param end: 1-based inclusive genomic end.
    :param uorf_id: SURFA uORF identifier.
    :param transcript: Parent transcript identifier.
    :param gene_id: Parent gene identifier.
    :param gene_name: Parent gene symbol.
    :param strand: Transcript strand (``+`` or ``-``).
    :param start_codon: uORF start codon.
    :param stop_codon: uORF stop codon, or ``NO_UTR_STOP``.
    :param frame: uORF reading frame (0, 1, or 2).
    :param uorf_location: ``UTR_only`` or ``CDS_overlap``.
    :param cds_frame_status: ``in-frame`` or ``out-frame`` relative to the CDS.
    :param uorf_length: uORF length in nucleotides.
    :param uorf_fasta: RNA sequence of the whole uORF in transcript 5'->3'
        orientation, identical for every segment of the same uORF.
    :param uorf_offset: Offset within *uorf_fasta* of this segment's 5'-most base
        in transcript orientation. On the ``-`` strand that base is ``end``.
    """

    chrom: str
    start: int
    end: int
    uorf_id: str
    transcript: str
    gene_id: str
    gene_name: str
    strand: str
    start_codon: str
    stop_codon: str
    frame: str
    uorf_location: str
    cds_frame_status: str
    uorf_length: int
    uorf_fasta: str
    uorf_offset: int


class _ChromIntervalIndex:
    """Simple sorted-interval index for one chromosome."""

    def __init__(self, segments: list[UorfSegment]):
        self.segments = sorted(segments, key=lambda segment: segment.start)
        self.starts = [segment.start for segment in self.segments]
        self.max_length = max(
            (segment.end - segment.start + 1 for segment in self.segments),
            default=0,
        )

    def overlaps(self, start: int, end: int) -> list[UorfSegment]:
        """Return segments overlapping the 1-based inclusive interval *start*-*end*."""
        right = bisect.bisect_right(self.starts, end)
        lower_bound = start - self.max_length
        left = bisect.bisect_left(self.starts, lower_bound, 0, right)
        return [
            segment for segment in self.segments[left:right] if segment.end >= start
        ]


def ensure_tabix_vcf(vcf_path: str) -> str:
    """Return a bgzipped, tabix-indexed VCF path, creating one when needed.

    A plain VCF or a regular-gzip VCF is converted to bgzip and indexed with
    ``pysam.tabix_index``. If the input is already bgzipped but lacks an index, only
    the index is created.

    :param vcf_path: Path to a VCF file (plain text, gzip, or bgzip).
    :type vcf_path: str
    :raises FileNotFoundError: If *vcf_path* does not exist.
    :return: Path to a bgzipped, tabix-indexed VCF.
    :rtype: str
    """

    if not os.path.exists(vcf_path):
        raise FileNotFoundError(f"VCF file not found: {vcf_path}")

    # Already bgzipped and indexed.
    if vcf_path.endswith((".gz", ".bgz")) and os.path.exists(vcf_path + ".tbi"):
        return vcf_path

    # Try indexing an existing .gz/.bgz first; this succeeds for bgzip inputs.
    if vcf_path.endswith((".gz", ".bgz")):
        try:
            pysam.tabix_index(vcf_path, preset="vcf", force=True)
            return vcf_path
        except (OSError, ValueError, SamtoolsError):
            logger.warning(
                "Could not tabix-index %s directly; assuming it is regular gzip "
                "and recompressing with bgzip.",
                vcf_path,
            )

        plain_path = vcf_path[:-3]
        if not os.path.exists(plain_path):
            with gzip.open(vcf_path, "rb") as f_in, open(plain_path, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
        src = plain_path
        out_path = src + ".gz"
    else:
        src = vcf_path
        out_path = src + ".gz"

    pysam.tabix_compress(src, out_path, force=True)
    pysam.tabix_index(out_path, preset="vcf", force=True)

    return out_path


def _as_int(value) -> int:
    """Coerce a SQLite TEXT/REAL/INTEGER value to an integer."""
    return int(float(value))


def _transcript_interval_to_concat_interval(
    start: int, stop: int, strand: str, total_length: int
) -> tuple[int, int] | None:
    """Convert a transcript-FASTA interval into a concatenated-exon interval.

    The database transcript FASTA is the concatenation of UTR exon sequences, followed
    by reverse-complementing the whole string for negative-strand transcripts. The
    ``utr.rel_start``/``rel_stop`` columns, however, describe the pre-reverse-complement
    concatenation. This helper converts between the two coordinate systems.

    :param start: 0-based inclusive uORF start in the transcript FASTA.
    :param stop: 0-based exclusive uORF stop in the transcript FASTA.
    :param strand: Transcript strand.
    :param total_length: Transcript FASTA length.
    :return: Half-open interval in concatenation order, or ``None`` if empty.
    :rtype: tuple[int, int] | None
    """

    start = max(0, start)
    stop = min(total_length, stop)
    if stop <= start:
        return None

    if strand == "-":
        return total_length - stop, total_length - start
    return start, stop


def _segments_for_uorf(
    uorf: sqlite3.Row,
    transcript: sqlite3.Row,
    utr_rows: list[sqlite3.Row],
) -> list[UorfSegment]:
    """Build the genomic segments occupied by one uORF."""

    total_length = _as_int(transcript["length"])
    start = _as_int(uorf["rel_start_pos"])
    stop = _as_int(uorf["rel_stop_pos"])
    concat_interval = _transcript_interval_to_concat_interval(
        start, stop, transcript["strand"], total_length
    )
    if concat_interval is None:
        return []

    concat_start, concat_stop = concat_interval
    segments: list[UorfSegment] = []
    rel_start = _as_int(uorf["rel_start_pos"])
    uorf_fasta = uorf["uORF_FASTA"]

    for exon in utr_rows:
        exon_rel_start = _as_int(exon["rel_start"])
        exon_rel_stop = _as_int(exon["rel_stop"])
        overlap_start = max(concat_start, exon_rel_start)
        overlap_stop = min(concat_stop, exon_rel_stop)
        if overlap_start >= overlap_stop:
            continue

        # Concatenated exon sequence is always in the forward genomic orientation.
        genomic_start = _as_int(exon["start"]) + (overlap_start - exon_rel_start)
        genomic_end = _as_int(exon["start"]) + (overlap_stop - exon_rel_start) - 1

        # Offset of this segment's 5'-most transcript base within the uORF FASTA.
        # On the negative strand transcript order runs opposite to the genome, so
        # that base is `genomic_end` and its transcript index is mirrored.
        if transcript["strand"] == "+":
            uorf_offset = overlap_start - rel_start
        else:
            uorf_offset = (total_length - overlap_stop) - rel_start

        segments.append(
            UorfSegment(
                chrom=transcript["chrom"],
                start=genomic_start,
                end=genomic_end,
                uorf_id=uorf["uorf_id"],
                transcript=uorf["transcript"],
                gene_id=transcript["gene_id"],
                gene_name=transcript["gene_name"],
                strand=transcript["strand"],
                start_codon=uorf["start_codon"],
                stop_codon=uorf["stop_codon"],
                frame=str(uorf["frame"]),
                uorf_location=uorf["uorf_location"],
                cds_frame_status=uorf["CDS_frame_status"],
                uorf_length=_as_int(uorf["uorf_length"]),
                uorf_fasta=uorf_fasta,
                uorf_offset=uorf_offset,
            )
        )

    return segments


def load_uorf_segments(db_path: str) -> dict[str, list[UorfSegment]]:
    """Load genomic footprints for every uORF in a SURFA database into Python dicts.

    :param db_path: Path to a SURFA ``uorfs.db``.
    :type db_path: str
    :return: Mapping of chromosome name to genomic uORF segments.
    :rtype: dict[str, list[UorfSegment]]
    """

    conn = sqlite3.connect(db_path)
    logger.debug(f"Opened connection to sqlite db at {db_path}.")
    conn.row_factory = sqlite3.Row
    try:
        transcripts = {
            row["transcript"]: row
            for row in conn.execute(
                """
                SELECT transcript, strand, chrom, gene_id, gene_name, length
                FROM transcripts
                """
            )
        }
        logger.debug("Collected all transcripts from input db `transcripts` table.")

        utr_by_transcript: dict[str, list[sqlite3.Row]] = defaultdict(list)
        for row in conn.execute(
            """
            SELECT transcript, exon, start, end, rel_start, rel_stop
            FROM utr
            ORDER BY transcript, exon
            """
        ):
            utr_by_transcript[row["transcript"]].append(row)
        logger.debug("Collected all UTR regions from input db `utr` table.")

        segments_by_chrom: dict[str, list[UorfSegment]] = defaultdict(list)
        for uorf in conn.execute(
            """
            SELECT uorf_id, transcript, rel_start_pos, rel_stop_pos, start_codon,
                   stop_codon, frame, uorf_location, CDS_frame_status, uorf_length,
                   uORF_FASTA
            FROM uorfs
            """
        ):
            transcript = transcripts.get(uorf["transcript"])
            if transcript is None:
                logger.warning(
                    "Skipping uORF %s because transcript %s is missing.",
                    uorf["uorf_id"],
                    uorf["transcript"],
                )
                continue

            for segment in _segments_for_uorf(
                uorf, transcript, utr_by_transcript[uorf["transcript"]]
            ):
                segments_by_chrom[segment.chrom].append(segment)

        segments_dict = dict(segments_by_chrom)
        logger.debug(f"Created chrom-indexed list of uORFs with length {len(segments_dict)}.")

        return segments_dict
    finally:
        conn.close()


def _build_interval_index(
    segments_by_chrom: dict[str, list[UorfSegment]],
) -> dict[str, _ChromIntervalIndex]:
    """Build per-chromosome interval indexes from loaded uORF segments.

    :param segments_by_chrom: List of all uORF regions by chromosome
    :type segments_by_chrom: dict[str, list[UorfSegment]]
    :return: _description_
    :rtype: dict[str, _ChromIntervalIndex]
    """

    interval_index = {
        chrom: _ChromIntervalIndex(segments)
        for chrom, segments in segments_by_chrom.items()
    }

    return interval_index


def _build_chrom_aliases(chroms) -> dict[str, str]:
    """Map common VCF/database contig naming differences.

    Supports exact names plus ``chr1``/``1`` style aliases, including integer
    contig names. The database spelling wins when both forms are present.
    """
    chroms = list(chroms)
    logger.debug(f"Mapping chromosome aliases for input list: {chroms}.")

    # convert int values to strings
    aliases: dict[str, str] = {}
    for chrom in chroms:
        aliases.setdefault(str(chrom), chrom)
    logger.debug(f"Mapping chromosome aliases with the following dict: {aliases}.")

    for chrom in chroms:
        name = str(chrom)
        if name.startswith("chr"):
            aliases.setdefault(name[3:], chrom)
        else:
            aliases.setdefault(f"chr{name}", chrom)

    # handle common mitochondrial aliases.
    mito_names = {"M", "MT", "chrM", "chrMT"}
    for chrom in chroms:
        if str(chrom) in mito_names:
            for alias in mito_names:
                aliases.setdefault(alias, chrom)

    logger.debug(f"Using {aliases} to map chromosome aliases.")

    return aliases


def _record_span(record: pysam.VariantRecord) -> tuple[int, int]:
    """Return a VCF record's REF span as 1-based inclusive coordinates."""

    start = record.start + 1
    end = record.stop

    # Symbolic alleles often carry their true span in INFO/END.
    info_end = record.info.get("END")
    if info_end is not None:
        end = max(end, int(info_end))

    end = max(end, start)
    return start, end


def _uorf_offset_for_pos(segment: UorfSegment, pos: int) -> int:
    """Return the offset within ``uorf_fasta`` for 1-based genomic position *pos*.

    The uORF FASTA is in transcript 5'->3' orientation, so on the negative strand
    transcript order runs from ``segment.end`` towards ``segment.start``.

    :param segment: uORF segment containing *pos*.
    :type segment: UorfSegment
    :param pos: 1-based inclusive genomic position.
    :type pos: int
    :return: 0-based offset into ``segment.uorf_fasta``.
    :rtype: int
    """

    if segment.strand == "+":
        return segment.uorf_offset + (pos - segment.start)
    return segment.uorf_offset + (segment.end - pos)


def interpret_variant(
    record: pysam.VariantRecord,
    alt: str,
    segments: list[UorfSegment],
    uorf_fasta: str,
) -> str | None:
    """Interpret the effect of one ALT allele on one overlapping uORF.

    This is the integration point for consequence prediction. It is called from
    :func:`_find_uorf_hits` once per ALT allele/uORF pair, after the REF-span overlap
    has been established, so *segments* contains every genomic segment of that uORF.

    Coordinate notes for implementations:

    * ``uorf_fasta`` is RNA (``U``) in transcript 5'->3' orientation, while
      ``record.ref``/``alt`` are DNA (``T``) in forward genomic orientation.
    * Use :func:`_uorf_offset_for_pos` to map a genomic position into
      ``uorf_fasta``.
    * On the negative strand, reverse-complement allele strings before comparing
      them with ``uorf_fasta``.
    * VCF indels include an anchor base; trim the shared prefix/suffix per ALT
      before applying the edit.
    * Return ``None`` to omit the consequence from ``SURFA_CONSEQUENCE`` for this
      hit.

    TODO: Implement the consequence logic. The current stub returns ``None`` so
    that existing ``annotate`` output is unchanged until prediction is added.

    :param record: Variant record being annotated.
    :type record: pysam.VariantRecord
    :param alt: ALT allele string for this hit.
    :type alt: str
    :param segments: Genomic segments occupied by the uORF.
    :type segments: list[UorfSegment]
    :param uorf_fasta: RNA sequence of the uORF.
    :type uorf_fasta: str
    :return: Consequence string, or ``None`` for no prediction.
    :rtype: str | None
    """

    return None


def _find_uorf_hits(
    record: pysam.VariantRecord,
    index: dict[str, _ChromIntervalIndex],
    chrom_aliases: dict[str, str],
) -> list[dict]:
    """Return one hit record per ALT allele/uORF pair overlapping *record*.

    REF-span overlap itself does not depend on ALT, so the same uORF set is currently
    reported for every ALT. Keeping ALT index in each hit ensures annotations remain
    allele-specific and lets consequence prediction diverge per ALT later.

    :param record: variant record from the input VCF
    :type record: pysam.VariantRecord
    :param index: List of intervals from the uORF database
    :type index: dict[str, _ChromIntervalIndex]
    :param chrom_aliases: aliases for the chrom fields (ie chr1 = 1)
    :type chrom_aliases: dict[str, str]
    :return: uORF segments intersecting the VCF record
    :rtype: list[dict]
    """

    chrom = chrom_aliases.get(record.chrom)
    if chrom is None:
        logger.debug("No database contig matches VCF contig %s.", record.chrom)
        return []

    variant_start, variant_end = _record_span(record)
    hits_by_uorf: dict[str, dict] = {}

    for segment in index[chrom].overlaps(variant_start, variant_end):
        overlap_bp = (
            min(variant_end, segment.end) - max(variant_start, segment.start) + 1
        )
        hit = hits_by_uorf.setdefault(
            segment.uorf_id,
            {
                "chrom": record.chrom,
                "pos": variant_start,
                "id": record.id or "",
                "ref": record.ref or "",
                "qual": record.qual,
                "filter": ";".join(record.filter.keys()),
                "uorf_id": segment.uorf_id,
                "transcript": segment.transcript,
                "gene_id": segment.gene_id,
                "gene_name": segment.gene_name,
                "strand": segment.strand,
                "start_codon": segment.start_codon,
                "stop_codon": segment.stop_codon,
                "frame": segment.frame,
                "uorf_location": segment.uorf_location,
                "CDS_frame_status": segment.cds_frame_status,
                "uorf_length": segment.uorf_length,
                "overlap_bp": 0,
                "overlap_segments": [],
                "segments": [],
            },
        )
        hit["overlap_bp"] += overlap_bp
        hit["overlap_segments"].append(
            f"{segment.chrom}:{max(variant_start, segment.start)}-"
            f"{min(variant_end, segment.end)}"
        )
        hit["segments"].append(segment)

    base_hits = sorted(hits_by_uorf.values(), key=lambda hit: hit["uorf_id"])
    for hit in base_hits:
        hit["overlap_segments"] = ";".join(hit["overlap_segments"])

    # A record with no ALT (ALT=".") is represented as a single pseudo-allele.
    alt_alleles = list(record.alts) if record.alts else ["."]

    hits: list[dict] = []
    for alt_index, alt in enumerate(alt_alleles, start=1):
        for base_hit in base_hits:
            hit = dict(base_hit)
            hit["alt_index"] = alt_index
            hit["alt"] = alt
            hit["consequence"] = interpret_variant(
                record,
                alt,
                hit["segments"],
                hit["segments"][0].uorf_fasta,
            )
            hits.append(hit)

    return hits


def _iter_record_hits(
    vcf: pysam.VariantFile,
    index: dict[str, _ChromIntervalIndex],
    chrom_aliases: dict[str, str],
) -> Iterator[tuple[pysam.VariantRecord, list[dict]]]:
    """Yield ``(record, hits)`` for open VCF records overlapping a uORF."""

    for record in vcf:
        hits = _find_uorf_hits(record, index, chrom_aliases)
        if hits:
            yield record, hits


def _iter_vcf_hits(
    vcf_path: str,
    index: dict[str, _ChromIntervalIndex],
    chrom_aliases: dict[str, str],
) -> Iterator[tuple[pysam.VariantRecord, list[dict]]]:
    """Yield ``(record, hits)`` for VCF records that overlap at least one uORF."""

    vcf = pysam.VariantFile(vcf_path)
    try:
        yield from _iter_record_hits(vcf, index, chrom_aliases)
    finally:
        vcf.close()


def collect_uorf_hits(vcf_path: str, db_path: str) -> list[dict]:
    """Return a flat, per-variant/per-uORF table of overlaps.

    This is the "exploded" representation that can later be written as TSV/CSV or
    inserted into another SQLite table. ``annotate_vcf`` folds the same hit records
    back into VCF INFO fields.

    :param vcf_path: Path to the input VCF.
    :type vcf_path: str
    :param db_path: Path to a SURFA ``uorfs.db``.
    :type db_path: str
    :return: One dictionary per variant/uORF overlap.
    :rtype: list[dict]
    """

    index = _build_interval_index(load_uorf_segments(db_path))
    chrom_aliases = _build_chrom_aliases(index.keys())

    hits: list[dict] = []
    for _, record_hits in _iter_vcf_hits(vcf_path, index, chrom_aliases):
        hits.extend(record_hits)
    return hits


def _format_hit_detail(hit: dict) -> str:
    """Format one uORF hit for the ``SURFA_UORF_DETAIL`` INFO field."""
    return "|".join(
        [
            hit["uorf_id"],
            hit["start_codon"],
            hit["stop_codon"],
            hit["frame"],
            hit["uorf_location"],
            hit["CDS_frame_status"],
            str(hit["overlap_bp"]),
            hit["overlap_segments"].replace(";", "&"),
        ]
    )


def _per_alt_values(record: pysam.VariantRecord, hits: list[dict], key: str) -> tuple:
    """Build a Number=A INFO value tuple, one entry per ALT allele.

    Multiple uORFs for one ALT are separated with ``&``. For the detail field, whole
    per-uORF details are separated with ``~`` so the inner ``&`` segment separator
    stays unambiguous.
    """

    n_alts = len(record.alts) if record.alts else 1
    hits_by_alt: dict[int, list[dict]] = defaultdict(list)
    for hit in hits:
        hits_by_alt[hit["alt_index"]].append(hit)

    values = []
    for alt_index in range(1, n_alts + 1):
        alt_hits = hits_by_alt.get(alt_index, [])
        if not alt_hits:
            values.append(".")
        elif key == "detail":
            values.append("~".join(_format_hit_detail(hit) for hit in alt_hits))
        else:
            values.append(
                "&".join(
                    "." if hit.get(key) is None else str(hit[key])
                    for hit in alt_hits
                )
            )
    return tuple(values)


def _split_multiallelic_vcf(vcf_path: str) -> str:
    """Use bundled bcftools to split multi-allelic records into biallelic records.

    bcftools handles genotype and FORMAT allele-index remapping, which is safer than
    trying to rewrite those fields manually. The caller is responsible for deleting
    the returned temporary path.
    """

    file_descriptor, split_path = tempfile.mkstemp(prefix="surfa_split_", suffix=".vcf")
    os.close(file_descriptor)

    try:
        # The pysam bcftools wrapper returns stdout as a string; it does not honor
        # `-o` for this call in all pysam versions, so write the captured VCF here.
        split_vcf = pysam.bcftools.norm(
            "-m-any",
            "--no-version",
            "-Ov",
            vcf_path,
        )
        with open(split_path, "w", encoding="utf-8") as f_out:
            f_out.write(split_vcf)
    except (OSError, ValueError, SamtoolsError):
        if os.path.exists(split_path):
            os.remove(split_path)
        raise

    return split_path


def _annotate_vcf_records(vcf_path: str, db_path: str, output_path: str) -> int:
    """Annotate a VCF, writing per-ALT INFO arrays for any multi-allelic records."""

    index = _build_interval_index(load_uorf_segments(db_path))
    chrom_aliases = _build_chrom_aliases(index.keys())

    vcf_in = pysam.VariantFile(vcf_path)
    logger.debug("Annotating input variant file %s.", vcf_path)
    # Records keep a reference to the input header, so new INFO fields must be added
    # there (rather than to a detached copy) before setting record.info below.
    header = vcf_in.header
    header.add_line(
        "##INFO=<ID=SURFA_UORF_ID,Number=A,Type=String,"
        'Description="SURFA uORF IDs overlapping each ALT allele">'
    )
    header.add_line(
        "##INFO=<ID=SURFA_TRANSCRIPT,Number=A,Type=String,"
        'Description="Transcript IDs for uORFs overlapping each ALT allele">'
    )
    header.add_line(
        "##INFO=<ID=SURFA_GENE,Number=A,Type=String,"
        'Description="Gene names for uORFs overlapping each ALT allele">'
    )
    header.add_line(
        "##INFO=<ID=SURFA_UORF_DETAIL,Number=A,Type=String,"
        'Description="Per-ALT uORF detail: id|start_codon|stop_codon|frame|'
        'location|CDS_frame_status|overlap_bp|genomic_segments">'
    )
    header.add_line(
        "##INFO=<ID=SURFA_CONSEQUENCE,Number=A,Type=String,"
        'Description="Per-ALT predicted consequence for each overlapping uORF">'
    )

    output_path = os.fspath(output_path)
    vcf_out = pysam.VariantFile(output_path, "w", header=header)
    written = 0
    try:
        for record, hits in _iter_record_hits(vcf_in, index, chrom_aliases):
            record.info["SURFA_UORF_ID"] = _per_alt_values(record, hits, "uorf_id")
            record.info["SURFA_TRANSCRIPT"] = _per_alt_values(
                record, hits, "transcript"
            )
            record.info["SURFA_GENE"] = _per_alt_values(record, hits, "gene_name")
            record.info["SURFA_UORF_DETAIL"] = _per_alt_values(record, hits, "detail")
            consequence_values = _per_alt_values(record, hits, "consequence")
            if any(value != "." for value in consequence_values):
                record.info["SURFA_CONSEQUENCE"] = consequence_values
            vcf_out.write(record)
            written += 1
    finally:
        vcf_out.close()
        vcf_in.close()

    if output_path.endswith((".gz", ".bgz")):
        try:
            pysam.tabix_index(output_path, preset="vcf", force=True)
        except (OSError, ValueError, SamtoolsError):
            logger.warning("Could not tabix-index output VCF %s.", output_path)

    logger.info("Wrote %s uORF-overlapping VCF record(s) to %s.", written, output_path)
    return written


def annotate_vcf(
    vcf_path: str,
    db_path: str,
    output_path: str,
    split_multiallelic: bool = False,
) -> int:
    """Write an annotated VCF containing only records that overlap a uORF.

    By default, multi-allelic records stay as one VCF record and each SURFA INFO
    field is written as a ``Number=A`` array with one value per ALT allele. In this
    mode genotypes and FORMAT fields are preserved unchanged.

    With *split_multiallelic* enabled, the input is first decomposed into biallelic
    records using bundled bcftools before annotation, producing one output record per
    ALT allele. bcftools also remaps genotype/FORMAT allele indices.

    Each retained record gains these INFO fields:

    * ``SURFA_UORF_ID``: overlapping uORF identifiers.
    * ``SURFA_TRANSCRIPT``: parent transcript identifiers.
    * ``SURFA_GENE``: parent gene symbols.
    * ``SURFA_UORF_DETAIL``: compact per-uORF details, with ``|`` separating fields
      and ``&`` separating genomic overlap segments.
    * ``SURFA_CONSEQUENCE``: per-ALT predicted consequence (written only when
      :func:`interpret_variant` returns a value).

    :param vcf_path: Path to the input VCF.
    :type vcf_path: str
    :param db_path: Path to a SURFA ``uorfs.db``.
    :type db_path: str
    :param output_path: Desired output VCF path.
    :type output_path: str
    :param split_multiallelic: Decompose multi-allelic records before annotation,
        defaults to False.
    :type split_multiallelic: bool, optional
    :return: Number of VCF records written.
    :rtype: int
    """

    if os.path.abspath(os.fspath(output_path)) == os.path.abspath(vcf_path):
        logger.error("Output path is equal to input path!")
        raise ValueError("Output VCF path must differ from the input VCF path.")

    if not split_multiallelic:
        return _annotate_vcf_records(vcf_path, db_path, output_path)

    split_path = _split_multiallelic_vcf(vcf_path)
    try:
        return _annotate_vcf_records(split_path, db_path, output_path)
    finally:
        if os.path.exists(split_path):
            os.remove(split_path)
