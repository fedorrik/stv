"""Compatibility entry points for the original single-stage scripts."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import tempfile

from .core import active_arrays, convert, read_bed
from .report import write_reports


def main(stage):
    parser = argparse.ArgumentParser(description=f"StV compatibility stage: {stage}")
    parser.add_argument("input", type=Path)
    if stage == "mon2stv":
        parser.add_argument(
            "hor", nargs="?", help="target HOR for a preselected CenSat region"
        )
    if stage == "coloring":
        group = parser.add_mutually_exclusive_group()
        group.add_argument(
            "--highlight_common", "--highlight-common", action="store_true"
        )
        group.add_argument("--highlight_rare", "--highlight-rare", action="store_true")
    args = parser.parse_args()
    try:
        if stage in {"live_HORs_filter", "mon2stv"}:
            monomers = list(read_bed(args.input, monomers=True))
            if stage == "live_HORs_filter":
                for _, records in active_arrays(monomers):
                    for m in records:
                        print(m.chrom, m.start, m.end, m.name, 0, m.strand, sep="\t")
            else:
                groups = defaultdict(list)
                for m in monomers:
                    groups[m.chrom].append(m)
                arrays = [
                    (args.hor or records[0].hor, records) for records in groups.values()
                ]
                for hor, records in arrays:
                    for row in convert(records, hor):
                        print("\t".join(row))
            return
        if stage == "stats2table":
            counts = {}
            for line in args.input.read_text().splitlines():
                if not line:
                    continue
                if "\t" not in line:
                    chrom = line.rsplit(":", 1)[0]
                    counts.setdefault(chrom, Counter())
                else:
                    name, count = line.split("\t")
                    if name != "total":
                        counts[chrom][name] += int(count)
            totals = sum(counts.values(), Counter())
            with Path("stv_stats.table").open("w") as handle:
                handle.write("\t".join(["stv", *counts]) + "\n")
                for name, _ in totals.most_common():
                    handle.write(
                        "\t".join([name, *(str(c[name]) for c in counts.values())])
                        + "\n"
                    )
            return
        rows = []
        for line in args.input.read_text().splitlines():
            fields = line.split()
            if (
                not fields
                or fields[0] in {"track", "browser"}
                or fields[0].startswith("#")
            ):
                continue
            if len(fields) < 9:
                raise ValueError("expected BED9 StV records")
            rows.append(fields)
        if stage == "numbering":
            counts = Counter()
            for row in rows:
                counts[row[0]] += 1
                row[3] = f"#{counts[row[0]]}:{row[3]}"
                print("\t".join(row))
        else:
            with tempfile.TemporaryDirectory() as directory:
                path = Path(directory)
                write_reports(rows, path, getattr(args, "highlight_common", False))
                if stage == "bed2stat":
                    print((path / "stv_stats.tsv").read_text(), end="")
                else:
                    for line in (path / "stv.bed").read_text().splitlines():
                        fields = line.split("\t")
                        fields[3] = fields[3].split(":", 1)[1]
                        print("\t".join(fields))
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{stage}: error: {exc}\n")
