"""CLI for active-only and CenSat-guided annotation."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
import sys
import tempfile
from . import __version__
from .core import (
    active_arrays,
    censat_category,
    censat_regions,
    convert,
    dominant_hor,
    read_bed,
)
from .report import CATEGORY_NAMES, REPORT_NAMES, write_category_reports, write_reports


def parser():
    result = argparse.ArgumentParser(
        prog="stv",
        description="Predict HOR structural variants from sorted monomer BED annotations.",
        epilog="Default: most frequent L HOR per contig. With CenSat: active_hor, hor, dhor and mixedAlpha regions.",
    )
    result.add_argument(
        "monomers", type=Path, help="sorted BED6+ monomers (.bed or .bed.gz)"
    )
    result.add_argument(
        "censat_positional",
        nargs="?",
        type=Path,
        metavar="censat_bed",
        help="legacy positional CenSat annotation",
    )
    result.add_argument(
        "-c", "--censat", type=Path, help="CenSat BED4+; enable all-HOR mode"
    )
    result.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path("."),
        help="output directory (default: current directory)",
    )
    result.add_argument(
        "--max-gap",
        type=int,
        default=160,
        help="maximum within-variant gap (default: 160 bp)",
    )
    result.add_argument(
        "--no-category-dirs",
        action="store_true",
        help="write only top-level CenSat reports; do not create or update category directories",
    )
    colors = result.add_mutually_exclusive_group()
    colors.add_argument(
        "--highlight-common",
        "--highlight_common",
        action="store_true",
        help="highlight common variants",
    )
    colors.add_argument(
        "--highlight-rare",
        "--highlight_rare",
        action="store_true",
        help="highlight rare variants (default)",
    )
    result.add_argument("--seed", type=int, default=0, help="color seed (default: 0)")
    result.add_argument("--version", action="version", version=f"stv {__version__}")
    return result


def run(args):
    monomers = list(read_bed(args.monomers, monomers=True))
    annotation = args.censat or args.censat_positional
    regions, rows = [], []
    row_categories = {}
    row_color_groups = {}
    if annotation:
        regions = list(censat_regions(read_bed(annotation)))
        by_chrom = defaultdict(list)
        for mon in monomers:
            by_chrom[mon.chrom].append(mon)
        starts = {c: [m.start for m in records] for c, records in by_chrom.items()}
        for region, hor in regions:
            chrom, start, end, _ = region
            positions = starts.get(chrom, [])
            lo, hi = bisect_left(positions, int(start)), bisect_left(
                positions, int(end)
            )
            selected = [m for m in by_chrom[chrom][lo:hi] if m.end <= int(end)]
            category = censat_category(region[3])
            array_name = hor
            if category == "mixedAlpha" or "," in hor:
                hor = dominant_hor(selected)
            if hor is None:
                continue
            variants = convert(selected, hor, args.max_gap)
            rows.extend(variants)
            row_categories.update((id(row), category) for row in variants)
            row_color_groups.update((id(row), array_name) for row in variants)
    else:
        for hor, records in active_arrays(monomers):
            rows.extend(convert(records, hor, args.max_gap))
    rows.sort(key=lambda r: (r[0], int(r[1]), int(r[2])))
    output = args.output_dir
    names = list(REPORT_NAMES)
    if annotation:
        names.append("HOR_coords.bed")
        if not args.no_category_dirs:
            names.extend(
                f"{category}/{name}"
                for category in CATEGORY_NAMES
                for name in (*REPORT_NAMES, "HOR_coords.bed")
            )
    inputs = {args.monomers.resolve()}
    if annotation:
        inputs.add(annotation.resolve())
    if any((output / name).resolve() in inputs for name in names):
        raise ValueError(
            "output would overwrite an input; choose another output directory"
        )
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".stv-", dir=output) as temporary:
        staging = Path(temporary)
        (staging / "stv_raw.bed").write_text("".join("\t".join(r) + "\n" for r in rows))
        write_reports(
            rows,
            staging,
            args.highlight_common,
            args.seed,
            color_groups=[row_color_groups[id(row)] for row in rows]
            if annotation
            else None,
        )
        if annotation:
            if not args.no_category_dirs:
                write_category_reports(
                    rows, [row_categories[id(row)] for row in rows], regions, staging
                )
            (staging / "HOR_coords.bed").write_text(
                "".join("\t".join(r) + "\n" for r, _ in regions)
            )
        for name in names:
            (output / name).parent.mkdir(parents=True, exist_ok=True)
            (staging / name).replace(output / name)
    print(f'Wrote {len(rows)} variants to {output / "stv.bed"}', file=sys.stderr)


def main(argv=None):
    ap = parser()
    args = ap.parse_intermixed_args(argv)
    if args.censat and args.censat_positional:
        ap.error("supply CenSat either positionally or with --censat, not both")
    if args.max_gap < 0:
        ap.error("--max-gap must be nonnegative")
    try:
        run(args)
    except (OSError, ValueError) as exc:
        print(f"stv: error: {exc}", file=sys.stderr)
        return 1
    return 0
