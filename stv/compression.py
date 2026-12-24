"""Compact cen1/5/19 dimer repeats using the historical StV notation."""
import re


def cen1_5_19_compressor(rows):
    for row in rows:
        if row[0] == "chr1" and row[5] == "-":
            row[3] = re.sub(
                r"([-_])((?:5_6/4_)+)",
                lambda m: m[1] + "(5_6/4_){" + str(len(m[2]) // 6) + "}",
                row[3],
            )
        else:
            row[3] = re.sub(
                r"((?:_6/4_5)+)([-_])",
                lambda m: "(_6/4_5){" + str(len(m[1]) // 6) + "}" + m[2],
                row[3],
            )
    return rows
