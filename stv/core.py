"""Input validation and HOR-to-variant conversion."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
import re

from .compression import cen1_5_19_compressor


@dataclass(frozen=True)
class Monomer:
    chrom: str
    start: int
    end: int
    name: str
    strand: str

    @property
    def hor(self):
        return self.name.split(".", 1)[0]


def read_bed(path, monomers=False):
    """Read BED, ignoring browser directives; reject invalid or unsorted data."""
    opener = gzip.open if str(path).endswith(".gz") else open
    previous = {}
    with opener(path, "rt") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if (
                not fields
                or fields[0] in {"track", "browser"}
                or line.lstrip().startswith("#")
            ):
                continue
            try:
                if len(fields) < (6 if monomers else 4):
                    raise ValueError("too few BED columns")
                start, end = map(int, fields[1:3])
                if start < 0 or end <= start:
                    raise ValueError("expected 0 <= start < end")
                if start < previous.get(fields[0], -1):
                    raise ValueError(
                        "records must be sorted by start within each contig"
                    )
                previous[fields[0]] = start
                if monomers and fields[5] not in {"+", "-"}:
                    raise ValueError("monomer strand must be + or -")
            except ValueError as exc:
                raise ValueError(f"{path}:{number}: {exc}") from exc
            yield Monomer(
                fields[0], start, end, fields[3], fields[5]
            ) if monomers else fields[:4]


def active_arrays(monomers):
    by_chrom = defaultdict(list)
    for monomer in monomers:
        by_chrom[monomer.chrom].append(monomer)
    for records in by_chrom.values():
        counts = Counter(m.hor for m in records if m.hor.endswith("L"))
        if counts:
            hor = counts.most_common(1)[0][0]
            yield hor, [m for m in records if m.hor == hor]


def censat_category(label):
    """Classify by the CenSat region label, independently of the chosen HOR."""
    match = re.match(r"^(active_hor|hor|dhor|mixedAlpha)(?:_|\()", label)
    return match.group(1) if match else None


def censat_regions(rows):
    """Select HOR, divergent HOR and mixed-alpha regions, including sister-HOR mixtures."""
    for row in rows:
        label = row[3]
        if censat_category(label) is None:
            continue
        match = re.search(r"\(([^()]+)\)$", label)
        if not match:
            raise ValueError(f"cannot extract HOR name from CenSat label {label!r}")
        yield row, match.group(1)


def dominant_hor(records):
    """Count HOR monomers, excluding SF-only names; ties use first appearance."""
    counts = Counter(m.hor for m in records if "." in m.name)
    return counts.most_common(1)[0][0] if counts else None


def maximum_monomer(records, hor):
    numbers = []
    for mon in records:
        if mon.hor != hor or "." not in mon.name:
            continue
        token = mon.name.split(".", 1)[1]
        # Preserve the historical special cases for 6/7s and x/2.
        if "s" in token or "x" in token:
            numbers.append(7)
        else:
            try:
                numbers.extend(int(n) for n in token.split("/"))
            except ValueError as exc:
                raise ValueError(f"unsupported monomer name: {mon.name}") from exc
    return str(max(numbers)) if numbers else None


def variant_name(hor, tokens, strand):
    """Collapse consecutive numeric monomers, retaining hybrids and foreign names."""
    parts = []
    i = 0
    step = 1 if strand == "+" else -1
    while i < len(tokens):
        j = i
        while (
            j + 1 < len(tokens)
            and tokens[j].isdigit()
            and tokens[j + 1].isdigit()
            and int(tokens[j + 1]) == int(tokens[j]) + step
        ):
            j += 1
        parts.append(tokens[i] if i == j else f"{tokens[i]}-{tokens[j]}")
        i = j + 1
    return hor + "." + "_".join(parts)


def convert(records, hor, max_gap=160):
    """Cut at array boundaries, gaps, strand changes and canonical HOR ends."""
    maximum = maximum_monomer(records, hor)
    if maximum is None:
        return []
    output, pending, tokens = [], [], []

    def flush():
        if pending:
            first, last = pending[0], pending[-1]
            start, end = str(first.start), str(last.end)
            output.append(
                [
                    first.chrom,
                    start,
                    end,
                    variant_name(hor, tokens, first.strand),
                    "0",
                    first.strand,
                    start,
                    end,
                    "0,0,0",
                ]
            )
            pending.clear()
            tokens.clear()

    for mon in records:
        target = mon.hor == hor and "." in mon.name
        token = mon.name.split(".", 1)[1] if target else mon.name
        if pending and (
            mon.start - pending[-1].end > max_gap or mon.strand != pending[-1].strand
        ):
            flush()
        first_number, last_number = token.split("/")[0], token.split("/")[-1]
        starts = first_number == ("1" if mon.strand == "+" else maximum)
        ends = last_number == (maximum if mon.strand == "+" else "1")
        if target and starts:
            flush()
        pending.append(mon)
        tokens.append(token)
        if target and ends:
            flush()
    flush()
    return cen1_5_19_compressor(output)
