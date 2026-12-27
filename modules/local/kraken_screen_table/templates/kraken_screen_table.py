#!/usr/bin/env python3
# MAGIC_KRAKEN_SCREEN_TABLE_TEMPLATE
#
# KRAKEN_SCREEN_TABLE: the contaminant screen of all libraries as shares of the library, in one task.
# The screened reads of a library are a random subsample of its cDNA read, drawn from all its
# lanes together (POOLED_SUBSAMPLE). Inputs per library (file names in the `samples` list,
# staged under kraken2/, bracken/, subsample/): the Kraken2 report (absent when the subsample
# held no read, so Kraken2 did not run), the Bracken abundance table (when Bracken ran) and the
# subsample's counts (required).
#
#   sample               the canonical sample of the library
#   lanes                the lane files the subsample was drawn from
#   reads_screened       classified + unclassified reads of the Kraken2 report: what Kraken2 was
#                        given (0 without a Kraken2 report)
#   classified_pct       classified / reads_screened x 100, from the Kraken2 report
#   unclassified_pct     unclassified / reads_screened x 100, from the Kraken2 report (also when
#                        Bracken ran: Bracken reports have no unclassified count)
#   screened_pool_reads  the pool the screened reads were drawn from: the reads of the cDNA read
#                        over all lanes (the sum of the lanes' counts of the subsample)
#   library_reads        the library the share refers to: the pool itself (the reads are not
#                        trimmed), so pct_library equals pct_screened
#   top<i>_name, top<i>_reads, top<i>_pct_screened, top<i>_pct_library  (i = 1..5)
#                        the top taxa at `rank`: Bracken's new_est_reads when Bracken ran, else
#                        the Kraken2 clade count at exactly that rank code;
#                        pct_screened = reads / reads_screened x 100;
#                        pct_library = pct_screened x screened_pool_reads / library_reads
#                        (absent when either count is missing)
#
# task.ext.args takes no option.
#
# Outputs, both MultiQC custom content: <prefix>_screening_mqc.json (the table, its own section)
# and <prefix>_library_mqc.json (General Statistics: the top taxon as a share of the library, and
# its name). Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded. Elsewhere the code uses no dollar sign and no backslash.

import argparse
import json
import math
import platform
import shlex
import sys
from pathlib import Path

ARGS = bytes.fromhex("${args.toString().bytes.encodeHex()}").decode("utf-8")
PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
SAMPLES = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson(samples).bytes.encodeHex()}").decode("utf-8"))
RANK = bytes.fromhex("${rank.toString().bytes.encodeHex()}").decode("utf-8")
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)
QUOTE = chr(34)
TOP_N = 5
RANK_WORDS = {"S": "species", "G": "genus", "F": "family", "O": "order", "C": "class", "P": "phylum",
              "K": "kingdom", "D": "domain"}


def fail(message):
    sys.stderr.write("KRAKEN_SCREEN_TABLE input error: " + message + NL)
    sys.exit(1)


def to_int(text):
    try:
        value = float(text.strip())
    except (ValueError, AttributeError):
        return None
    if not math.isfinite(value) or value < 0 or value != int(value):
        return None
    return int(value)


def read_kraken2(path):
    """(unclassified, classified, [(name, clade count) at RANK]) from a Kraken2 report.

    Columns are tab-separated: percentage, clade reads, direct reads, [two minimizer columns],
    rank code, taxid, name; the rank code is the third column from the end.
    """
    unclassified = 0
    classified = 0
    taxa = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) < 6:
                continue
            clade = to_int(fields[1])
            if clade is None:
                continue
            code = fields[-3].strip()
            taxid = fields[-2].strip()
            name = fields[-1].strip()
            if code == "U":
                unclassified += clade
            elif code == "R" and taxid == "1":
                classified += clade
            elif code == RANK and clade > 0:
                taxa.append((name, clade))
    return unclassified, classified, taxa


def read_bracken(path):
    """[(name, new_est_reads)] of a Bracken abundance table at RANK."""
    taxa = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip(NL).split(TAB)
        if "name" not in header or "new_est_reads" not in header:
            fail("Bracken table " + path.name + " has no name or new_est_reads column")
        name_col = header.index("name")
        reads_col = header.index("new_est_reads")
        level_col = header.index("taxonomy_lvl") if "taxonomy_lvl" in header else None
        for line in handle:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) <= max(name_col, reads_col):
                continue
            if level_col is not None and fields[level_col].strip() != RANK:
                continue
            reads = to_int(fields[reads_col])
            if reads:
                taxa.append((fields[name_col].strip(), reads))
    return taxa


class OptionParser(argparse.ArgumentParser):
    def error(self, message):
        fail("ext.args: " + message)


def parse_options(text):
    parser = OptionParser(prog="KRAKEN_SCREEN_TABLE", add_help=False, allow_abbrev=False)
    try:
        tokens = shlex.split(text)
    except ValueError as err:
        fail("ext.args cannot be parsed: " + str(err))
    return parser.parse_args(tokens)


def read_subsample(path):
    """(lane files, reads of all lanes) from the subsample's counts, or (None, None)."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, UnicodeDecodeError):
        return None, None
    lanes = data.get("lanes") if isinstance(data, dict) else None
    if not isinstance(lanes, list) or not lanes:
        return None, None
    counts = [lane.get("reads") if isinstance(lane, dict) else None for lane in lanes]
    if not all(isinstance(n, int) and not isinstance(n, bool) and n >= 0 for n in counts):
        return None, None
    if data.get("pool_reads") != sum(counts):
        fail("subsample counts " + path.name + ": pool_reads is not the sum of the lanes' reads")
    return len(counts), sum(counts)


def staged(folder, name):
    if not name:
        return None
    path = Path(folder) / name
    if not path.is_file():
        fail(folder + "/" + name + " was not staged")
    return path


def pct(part, whole):
    return round(100.0 * part / whole, 4)


def main():
    parse_options(ARGS)
    if RANK not in RANK_WORDS:
        fail("rank must be one of " + ", ".join(RANK_WORDS) + ", got " + RANK)
    word = RANK_WORDS[RANK]

    table = {}
    library = {}
    for sample in sorted(SAMPLES, key=lambda s: s["id"]):
        sid = sample["id"]
        # No Kraken2 report: the subsample held no read, so nothing was screened
        kraken_path = staged("kraken2", sample.get("kraken2"))
        unclassified, classified, kraken_taxa = read_kraken2(kraken_path) if kraken_path else (0, 0, [])
        screened = unclassified + classified
        bracken_path = staged("bracken", sample.get("bracken"))
        taxa = read_bracken(bracken_path) if bracken_path else kraken_taxa
        taxa.sort(key=lambda item: (-item[1], item[0]))

        # The subsample is drawn from the cDNA reads of all lanes, which are also the library here
        subsample_path = staged("subsample", sample.get("subsample"))
        lanes, pool = read_subsample(subsample_path) if subsample_path else (None, None)
        library_reads = pool

        row = {"sample": sample.get("sample") or sid}
        if lanes is not None:
            row["lanes"] = lanes
        row["reads_screened"] = screened
        if screened > 0:
            row["classified_pct"] = pct(classified, screened)
            row["unclassified_pct"] = pct(unclassified, screened)
        if pool is not None:
            row["screened_pool_reads"] = pool
        if library_reads is not None:
            row["library_reads"] = library_reads
        row["counts_from"] = "Bracken" if bracken_path else ("Kraken2" if kraken_path else "none")
        row["rank"] = RANK
        for i, (name, reads) in enumerate(taxa[:TOP_N], start=1):
            key = "top" + str(i) + "_"
            row[key + "name"] = name
            row[key + "reads"] = reads
            if screened > 0:
                share = 100.0 * reads / screened
                row[key + "pct_screened"] = round(share, 4)
                if pool is not None and library_reads:
                    row[key + "pct_library"] = round(share * pool / library_reads, 4)
        table[sid] = row
        if taxa:
            library[sid] = {"top_taxon_name": taxa[0][0]}
            if "top1_pct_library" in row:
                library[sid]["top_taxon_pct_library"] = row["top1_pct_library"]

    unit = "Counts are reads of the cDNA read."
    screened_text = ("The screened reads of a library are a random subsample (--kraken_subsample_n, seeded with "
                     "--seed) of its cDNA read (read 2 of 10x libraries, read 1 of Parse libraries), drawn from "
                     "all its lanes together; surface-protein, hashtag and V(D)J libraries are not screened. The "
                     "screened pool and the library reads are both the reads of the cDNA read over all lanes (the "
                     "reads are not trimmed), so % library equals % screened. A library with no more reads than "
                     "the subsample size is screened whole; a library without reads has 0 reads screened and no "
                     "taxa.")
    description = (screened_text + " % screened = taxon reads / reads screened. % library = % screened x "
                   "screened pool / library reads. Taxa at rank " + RANK + " (" + word + "): Bracken's estimate "
                   "where Bracken ran, else the Kraken2 clade count. % classified and % unclassified are taken from "
                   "the Kraken2 report. " + unit)

    headers = {
        "sample": {"title": "Sample", "description": "The sample the library belongs to", "scale": False},
        "lanes": {"title": "Lanes", "description": "Lane files the subsample was drawn from", "format": "{:,.0f}",
                  "min": 0, "scale": False},
        "reads_screened": {"title": "Reads screened", "description": "Reads given to Kraken2: classified plus unclassified in the Kraken2 report. " + unit,
                           "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "classified_pct": {"title": "% Classified", "description": "Share of the screened reads that Kraken2 classified (Kraken2 report)",
                           "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "OrRd"},
        "unclassified_pct": {"title": "% Unclassified", "description": "Share of the screened reads that Kraken2 left unclassified (Kraken2 report)",
                             "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "OrRd"},
        "screened_pool_reads": {"title": "Screened pool", "description": "Reads the screened reads were drawn from (see the section description). " + unit,
                                "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "library_reads": {"title": "Library reads",
                          "description": ("Reads the share of the library refers to: the reads of the cDNA read over "
                                          "all lanes, the same as the screened pool. " + unit),
                          "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "counts_from": {"title": "Counts from", "description": "Bracken where Bracken ran for the library, else Kraken2; none where no read was screened", "scale": False},
        "rank": {"title": "Rank", "description": "Rank code of the taxa in this table", "scale": False, "hidden": True},
    }
    for i in range(1, TOP_N + 1):
        key = "top" + str(i) + "_"
        label = "Top " + word + " " + str(i)
        headers[key + "name"] = {"title": label, "description": label + " of the library at rank " + RANK, "scale": False}
        headers[key + "reads"] = {"title": label + " reads", "description": "Reads assigned to " + label.lower() + ". " + unit,
                                  "format": "{:,.0f}", "min": 0, "scale": "Greys", "hidden": True}
        headers[key + "pct_screened"] = {"title": label + ", % screened", "description": "Reads of " + label.lower() + " in percent of the reads screened",
                                         "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Blues"}
        headers[key + "pct_library"] = {"title": label + ", % library", "description": "% screened x screened pool / library reads",
                                        "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Reds"}

    screening = {
        "id": "kraken_screening",
        "section_name": "Kraken screening, share of the library",
        "description": description,
        "plot_type": "table",
        "pconfig": {"id": "kraken_screening_table", "title": "Kraken screening, share of the library",
                    "col1_header": "Library"},
        "headers": headers,
        "data": table,
    }
    general = {
        "id": "kraken_library",
        "section_name": "Kraken, share of the library",
        "plot_type": "generalstats",
        "pconfig": [
            {"top_taxon_pct_library": {
                "title": "Top " + word + ", % library",
                "description": ("Top screened " + word + " of the contaminant screen in percent of the library: % of "
                                "the screened reads x screened pool / library reads (see the Kraken screening table)"),
                "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Reds"}},
            {"top_taxon_name": {
                "title": "Top " + word,
                "description": "Name of the top screened " + word + " (Bracken's estimate where Bracken ran, else Kraken2)",
                "scale": False}},
        ],
        "data": library,
    }
    for name, content in ((PREFIX + "_screening_mqc.json", screening), (PREFIX + "_library_mqc.json", general)):
        Path(name).write_text(json.dumps(content, indent=2, ensure_ascii=True, allow_nan=False) + NL, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(QUOTE + PROCESS_NAME + QUOTE + ":" + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("KRAKEN_SCREEN_TABLE: " + str(len(table)) + " libraries screened" + NL)


if __name__ == "__main__":
    main()
