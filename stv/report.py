"""Statistics, deterministic colors and numbering."""
from collections import Counter, defaultdict
import csv
import random
import re

from .core import censat_category


def normalized_name(row):
    name = re.sub(r"\{\d+\}", "{n}", row[3])
    if row[5] == "-":
        hor, suffix = name.split(".", 1)
        suffix = suffix.replace("(5_6/4_){n}", "@")
        # Foreign HOR names can contain hyphens; do not reverse their identifiers.
        foreign = []

        def protect(match):
            foreign.append(match[0])
            return f"~{len(foreign) - 1}~"

        suffix = re.sub(r"S[^_(){}]+", protect, suffix)
        name = (
            hor
            + "."
            + "".join(reversed(re.split(r"([_-]|@)", suffix))).replace(
                "@", "(_6/4_5){n}"
            )
        )
        for index, token in enumerate(foreign):
            name = name.replace(f"~{index}~", token)
    return name


def write_statistics(rows, directory, suffix=""):
    """Write counts for the supplied variants and return groups and totals."""
    groups = defaultdict(list)
    for row in rows:
        groups[row[0]].append(row)
    counts = {
        c: Counter(normalized_name(r) for r in group) for c, group in groups.items()
    }
    total = Counter()
    with (directory / f"stv_stats{suffix}.tsv").open("w") as handle:
        for chrom, group in groups.items():
            total.update(counts[chrom])
            handle.write(
                f"{chrom}:{group[0][1]}-{max(int(r[2]) for r in group)}\ntotal\t{len(group)}\n"
            )
            for name, count in counts[chrom].most_common():
                handle.write(f"{name}\t{count}\n")
    with (directory / f"stv_stats{suffix}.table").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["stv", *groups])
        for name, _ in total.most_common():
            writer.writerow([name, *(counts[c][name] for c in groups)])
    return groups, total


def write_reports(rows, directory, highlight_common=False, seed=0, color_groups=None):
    """Color within pooled CenSat array names, or file-wide without group labels."""
    if color_groups is None:
        color_groups = [None] * len(rows)
    if len(color_groups) != len(rows):
        raise ValueError("color groups and BED records must have matching lengths")
    group_sizes = Counter(color_groups)
    variant_counts = Counter(
        (group, normalized_name(row)) for row, group in zip(rows, color_groups)
    )
    row_groups = {id(row): group for row, group in zip(rows, color_groups)}
    groups, total = write_statistics(rows, directory)
    rng = random.Random(seed)
    bright = [
        "255,0,0",
        "0,255,0",
        "0,0,255",
        "255,255,0",
        "0,255,255",
        "255,0,255",
        "130,255,0",
        "0,130,255",
        "130,0,255",
        "255,130,0",
        "0,255,130",
        "255,0,130",
        "0,0,0",
    ]
    colors = {
        (group, name): rng.choice(bright)
        if (count > group_sizes[group] / 10) == highlight_common
        else ",".join(str(rng.randint(150, 220)) for _ in range(3))
        for (group, name), count in variant_counts.items()
    }
    with (directory / "stv.bed").open("w") as handle:
        for group in groups.values():
            for number, row in enumerate(group, 1):
                colored = row.copy()
                colored[8] = colors[(row_groups[id(row)], normalized_name(row))]
                colored[3] = f"#{number}:{row[3]}"
                handle.write("\t".join(colored) + "\n")


REPORT_NAMES = ("stv.bed", "stv_raw.bed", "stv_stats.tsv", "stv_stats.table")
CATEGORY_NAMES = ("active_hor", "hor", "dhor", "mixedAlpha")


def write_category_reports(rows, categories, regions, directory):
    """Filter already-called variants by source region, retaining colors and IDs."""
    colored = (directory / "stv.bed").read_text().splitlines(keepends=True)
    if len(rows) != len(categories) or len(rows) != len(colored):
        raise ValueError(
            "variant categories and BED records must have matching lengths"
        )
    for category in CATEGORY_NAMES:
        output = directory / category
        output.mkdir()
        indices = [i for i, source in enumerate(categories) if source == category]
        subset = [rows[i] for i in indices]
        (output / "stv_raw.bed").write_text(
            "".join("\t".join(row) + "\n" for row in subset)
        )
        (output / "stv.bed").write_text("".join(colored[i] for i in indices))
        write_statistics(subset, output)
        (output / "HOR_coords.bed").write_text(
            "".join(
                "\t".join(region) + "\n"
                for region, _ in regions
                if censat_category(region[3]) == category
            )
        )
