#!/usr/bin/env python3
# MAGIC_SUMMARY_JSON_TEMPLATE
#
# SUMMARY_JSON: write the sanitized magic_summary.json (machine-readable format:
# assets/summary.schema.json) from
#   qc_summaries/*.qc_summary.json   one per sample: cells, medians, captures (SC_QC)
#   secondary/                       optional; the result folders of the analysis. A folder with a dot in
#                                    its name is a bundle, of which the manifest is read (and of the
#                                    qc_doublets bundle the table capture_metrics). A folder without one is a
#                                    group of bundles (pseudobulk, subsets): it has no manifest of its own and
#                                    the bundles in it are read
#   groups/<n>/<bundle>              optional; bundles of a group given one by one with the name of their group
#   sample_status.tsv                optional; failed_samples.tsv (columns sample and reason, by name)
#   screen.json                      optional; the contaminant screen's table of all libraries
# Python standard library only.
#
# Every figure of the run (qc, notice_metrics, cohort_summary) is computed from all samples, before the list
# of samples is cut to what the file may hold. The same inputs give the same bytes.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded so that no quote, backslash or newline in them can break the Python source.
# Elsewhere the code uses no dollar sign and no backslash (chr(9) and chr(10) stand for tab and
# newline).

import argparse
import json
import math
import platform
import re
import shlex
import statistics
import sys
from pathlib import Path

ARGS = bytes.fromhex("${args.toString().bytes.encodeHex()}").decode("utf-8")
PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
META_ID = bytes.fromhex("${(meta.id ?: '').toString().bytes.encodeHex()}").decode("utf-8")
GROUP_NAMES = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson([ group_names ].flatten()).bytes.encodeHex()}").decode("utf-8"))
SETTINGS = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson(settings).bytes.encodeHex()}").decode("utf-8"))
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)

# ------------------------------------------------------------------------------------------
# Fixed vocabularies and patterns
# ------------------------------------------------------------------------------------------
ID_RE = re.compile("[A-Za-z0-9_.-]{1,64}")
NAME_RE = re.compile("[]A-Za-z0-9 _.:()[/+-]{1,120}")
TEXT_RE = re.compile("[A-Za-z0-9 _.,;:()/+%'-]{1,200}")
VERSION_RE = re.compile("[0-9A-Za-z._+-]{1,32}")
KEY_RE = re.compile("[a-z][a-z0-9_]{0,39}")
FLAG_ORDER = ["fail", "warn", "na", "pass"]
MANIFEST_STATUSES = ["ok", "empty", "skipped"]
ENTRY_MODES = ["fastq", "matrices", "h5ad"]
ASSAY_TYPES = ["scrna", "snrna"]
UNITS = ["cells", "genes", "umis", "reads", "percent", "score", None]
UNIT_WORDS = {"cells": "cells", "genes": "genes", "umis": "UMIs", "reads": "reads"}
# The words of a sample that a step dropped: reason in failed_samples.tsv, pipeline_status and flag
DROPPED = {"too_few_cells": "dropped_too_few_cells"}
MODULES = ["qc_doublets", "integration", "annotation", "composition", "programs_tfs", "communication",
           "trajectory_velocity", "cnv", "vdj"]
GROUPS = ["pseudobulk", "subsets"]
SCREEN_TAXA = 3
CAP_SAMPLES = 1000
CAP_METRICS = 40
CAP_FLAGS = 12
CAP_NOTICE = 10
CAP_REPORTS = 10
CAP_NAME = 120
CAP_TEXT = 200
CAP_LABEL = 40
CAP_DISPLAY = 32
SIZE_LIMIT = 2 * 1024 * 1024  # the file is smaller than this


def fail(message):
    sys.stderr.write("SUMMARY_JSON input error: " + message + NL)
    sys.exit(1)


def is_id(value):
    return isinstance(value, str) and ID_RE.fullmatch(value) is not None


def is_name(value):
    # Character pattern, then the path guard: no leading '/', '.' or '~', no '..', '//' or ':/'.
    if not isinstance(value, str) or NAME_RE.fullmatch(value) is None:
        return False
    if value.startswith("/") or value.startswith(".") or value.startswith("~"):
        return False
    return ".." not in value and "//" not in value and ":/" not in value


def finite_number(value):
    """An int or float (never bool, never a string) that is finite; otherwise None."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def non_negative_int(value):
    value = finite_number(value)
    if value is None or value < 0 or value != int(value):
        return None
    return int(value)


def flag_for(value, pass_value, warn_value, direction):
    if value is None or pass_value is None or warn_value is None:
        return "na"
    if direction == "max":
        value, pass_value, warn_value = -value, -pass_value, -warn_value
    if value >= pass_value:
        return "pass"
    if value >= warn_value:
        return "warn"
    return "fail"


def worst(flags):
    for flag in FLAG_ORDER:
        if flag in flags:
            return flag
    return "na"


class Names:
    """Replaces failing taxon names by name_<n>, n counting from 1 in output order."""

    def __init__(self):
        self.replaced = 0

    def clean(self, value):
        value = value[:CAP_NAME].strip()
        if is_name(value):
            return value
        self.replaced += 1
        return "name_" + str(self.replaced)


def tidy(value):
    """A number as it is written: two decimals at most, a whole number without a point."""
    value = finite_number(value)
    if value is None or isinstance(value, int):
        return value
    value = round(value, 2)
    return int(value) if value == int(value) else value


# ------------------------------------------------------------------------------------------
# Options and settings
# ------------------------------------------------------------------------------------------
class OptionParser(argparse.ArgumentParser):
    def error(self, message):
        fail("ext.args: " + message)


def parse_options(text):
    parser = OptionParser(prog="SUMMARY_JSON", add_help=False, allow_abbrev=False)
    parser.add_argument("--pipeline_name", default="magic-scrnaseq")
    parser.add_argument("--pipeline_version", default=None)
    try:
        tokens = shlex.split(text)
    except ValueError as err:
        fail("ext.args cannot be parsed: " + str(err))
    return parser.parse_args(tokens)


# ------------------------------------------------------------------------------------------
# Inputs
# ------------------------------------------------------------------------------------------
def non_finite_to_none(token):
    return None


def read_json(path, label, constants=non_finite_to_none):
    try:
        data = json.loads(path.read_text(encoding="utf-8"), parse_constant=constants)
    except (ValueError, UnicodeDecodeError) as err:
        fail(label + " is not valid JSON (" + type(err).__name__ + ")")
    if not isinstance(data, dict):
        fail(label + " does not hold a JSON object")
    return data


def read_table(path, label, needed):
    """The rows of a tab-separated table as dicts; its columns are found by their names."""
    try:
        lines = path.read_text(encoding="utf-8").split(NL)
    except UnicodeDecodeError:
        fail(label + " is not UTF-8 text")
    lines = [line[:-1] if line.endswith(chr(13)) else line for line in lines]
    while lines and lines[-1] == "":
        lines.pop()
    header = lines[0].split(TAB) if lines else []
    if any(column not in header for column in needed):
        fail(label + " lacks one of the columns " + ", ".join(needed))
    rows = []
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split(TAB)
        if len(fields) != len(header):
            fail(label + " line " + str(number) + " does not have " + str(len(header)) + " tab-separated fields")
        rows.append(dict(zip(header, fields)))
    return rows


def read_qc_summaries():
    """{sample: summary} of the valid sample IDs, and the set of the failing ones."""
    found, bad = {}, set()
    root = Path("qc_summaries")
    for path in sorted(root.iterdir(), key=lambda p: p.name) if root.is_dir() else []:
        summary = read_json(path, "a QC summary")
        sample = summary.get("sample")
        if not is_id(sample):
            bad.add(str(sample))
            continue
        if sample in found:
            fail("two QC summaries belong to the sample " + sample)
        found[sample] = summary
    return found, bad


def read_sample_status():
    """{sample: reason} of the dropped samples with a valid ID, and the set of the failing IDs."""
    path = Path("sample_status.tsv")
    if not path.exists():
        return {}, set()
    dropped, bad = {}, set()
    for row in read_table(path, "sample_status", ["sample", "reason"]):
        if row["reason"] not in DROPPED:
            fail("sample_status: reason must be one of " + ", ".join(DROPPED))
        if is_id(row["sample"]):
            dropped.setdefault(row["sample"], row["reason"])
        else:
            bad.add(row["sample"])
    return dropped, bad


def reject_constant(token):
    raise ValueError("non-finite number " + token)


def read_manifest(bundle):
    label = "bundle " + bundle.name
    path = bundle / "manifest.json"
    if not path.is_file():
        fail(label + ": manifest.json not found")
    manifest = read_json(path, label + ": manifest.json", reject_constant)
    version = manifest.get("schema_version")
    if not isinstance(version, str) or not version.startswith("1."):
        fail(label + ": schema_version must start with 1.")
    module = manifest.get("module")
    if not isinstance(module, str) or not module:
        fail(label + ": manifest has no module")
    if "status" not in manifest:
        fail(label + ": manifest has no status")
    if manifest["status"] not in MANIFEST_STATUSES:
        fail(label + ": status must be one of ok, empty, skipped")
    return manifest


def folders(root):
    return sorted((p for p in root.iterdir() if p.is_dir()), key=lambda p: p.name) if root.is_dir() else []


def read_bundles():
    """{module: (folder, manifest)} of the bundles of the analysis, and {group: [manifest, ...]}."""
    bundles, groups = {}, {}

    def add_group(name, bundle):
        groups.setdefault(name, {})
        if bundle.name in groups[name]:
            fail("group " + name + ": the bundle " + bundle.name + " was given twice")
        groups[name][bundle.name] = read_manifest(bundle)

    for folder in folders(Path("secondary")):
        if "." not in folder.name:
            if (folder / "manifest.json").exists():
                fail("group " + folder.name + ": a group of bundles has no manifest.json of its own")
            for bundle in folders(folder):
                add_group(folder.name, bundle)
            continue
        manifest = read_manifest(folder)
        module = manifest["module"]
        if module in bundles:
            fail("bundle " + folder.name + ": a second bundle for module " + (module if is_id(module) else "?")
                 + " was staged; each module may appear once")
        bundles[module] = (folder, manifest)
    numbered = sorted(folders(Path("groups")), key=lambda p: int(p.name))
    if len(numbered) != len(GROUP_NAMES):
        fail(str(len(GROUP_NAMES)) + " group names were given for " + str(len(numbered)) + " bundles")
    for name, place in zip(GROUP_NAMES, numbered):
        for bundle in folders(place):
            add_group(str(name), bundle)
    return bundles, {name: list(found.values()) for name, found in groups.items()}


def read_capture_metrics(bundles):
    """{capture: {figure: number}} of the aligner and the cell calling, from the qc_doublets bundle."""
    figures = {}
    folder, manifest = bundles.get("qc_doublets", (None, {}))
    artifacts = manifest.get("artifacts")
    for artifact in artifacts if isinstance(artifacts, list) else []:
        if artifact.get("kind") != "capture_metrics":
            continue
        for row in read_table(folder / artifact["path"], "capture_metrics", ["capture_id", "figure", "value"]):
            try:
                value = finite_number(float(row["value"]))
            except ValueError:
                value = None
            figures.setdefault(row["capture_id"], {})[row["figure"]] = value
    return figures


def read_screen():
    """{sample: row} of the contaminant screen; None when it did not run. A sample of several screened
    libraries gets the one with most reads screened."""
    path = Path("screen.json")
    if not path.exists():
        return None
    table = read_json(path, "the table of the contaminant screen").get("data")
    chosen = {}
    for library, row in sorted(table.items()) if isinstance(table, dict) else []:
        if not isinstance(row, dict):
            continue
        sample = row.get("sample") or library
        if sample not in chosen or (non_negative_int(row.get("reads_screened")) or 0) > (non_negative_int(chosen[sample].get("reads_screened")) or 0):
            chosen[sample] = row
    return chosen


# ------------------------------------------------------------------------------------------
# Figures of a sample
# ------------------------------------------------------------------------------------------
def field(summary, path):
    """The number at a dotted path of a QC summary, or None."""
    value = summary
    for part in path.split("."):
        value = value.get(part) if isinstance(value, dict) else None
    return finite_number(value)


def captures_of(summary):
    captures = summary.get("captures")
    return [c for c in captures if isinstance(c, dict)] if isinstance(captures, list) else []


def has_consensus(summary):
    """Whether two callers or more gave calls in every capture of the sample."""
    ran = [(c.get("doublets") or {}).get("callers_that_ran") for c in captures_of(summary)]
    return bool(ran) and all((non_negative_int(n) or 0) >= 2 for n in ran)


def aligner_figure(definition, captures):
    """The figure of one capture; over several the sum of the reads, and the mean of a share weighted by reads."""
    found = []
    for figures in captures:
        value = next((figures[name] for name in definition["field"] if figures.get(name) is not None), None)
        found.append((value, figures.get("number_of_reads")))
    if not found or any(value is None for value, _reads in found):
        return None
    if definition["unit"] == "reads":
        return sum(value for value, _reads in found)
    if len(found) == 1:
        return found[0][0]
    total = sum(reads or 0 for _value, reads in found)
    return sum(value * (reads or 0) for value, reads in found) / total if total else None


def parts_of(definition, summary, captures):
    """(part, whole) of a figure; whole is None for one that is no quotient."""
    if definition.get("needs") == "doublet_consensus" and not has_consensus(summary):
        return None, None
    if definition["source"] == "capture_metrics":
        return aligner_figure(definition, captures), None
    if definition["source"] == "ambient":
        steps = [c.get("ambient") or {} for c in captures_of(summary)]
        steps = [s for s in steps if s.get("skipped") is False]
        before, after = ([finite_number(s.get(key)) for s in steps] for key in ("counts_before", "counts_after"))
        if not steps or None in before or None in after:
            return None, None
        return sum(before) - sum(after), sum(before)
    part = field(summary, definition["field"])
    return part, field(summary, definition["over"]) if definition.get("over") else None


def quotient(definition, part, whole):
    if part is None:
        return None
    if definition.get("over") or definition["source"] == "ambient":
        if not whole:
            return None
        part = part / whole
    return part * definition.get("scale", 1)


def sample_figures(summary, capture_metrics):
    """{key: (value, part, whole)} of the metrics of the definitions file."""
    captures = [capture_metrics.get(c.get("capture_id"), {}) for c in captures_of(summary)]
    figures = {}
    for definition in SETTINGS["sample_metrics"]:
        part, whole = parts_of(definition, summary, captures)
        figures[definition["key"]] = (quotient(definition, part, whole), part, whole)
    return figures


def screen_metrics(row, names):
    """The seven figures of the contaminant screen, each percentage a share of the screened reads."""
    def entry(key, value, unit):
        return {"key": key, "value": value, "unit": unit, "flag": "na"}

    row = row or {}
    metrics = [entry("kraken_classified_pct", tidy(row.get("classified_pct")), "percent")]
    for i in range(1, SCREEN_TAXA + 1):
        name = row.get("top" + str(i) + "_name")
        found = isinstance(name, str) and name != ""
        metrics.append(entry("kraken_top" + str(i) + "_taxon", names.clean(name) if found else None, None))
        metrics.append(entry("kraken_top" + str(i) + "_pct", tidy(row.get("top" + str(i) + "_pct_screened")) if found else None, "percent"))
    return metrics


# ------------------------------------------------------------------------------------------
# Flags of a sample
# ------------------------------------------------------------------------------------------
def warning_flags(manifest, samples):
    """{sample: [flag key, ...]} of the warnings <code>:<capture or sample>[:<detail>] whose code the
    conventions file counts among the warnings, and the codes it does not know at all.

    The key is <code>, or <code>_<detail> where the detail is a word and the key is not too long. A capture stands
    for every sample that has cells in it.
    """
    flagged, unknown = {}, []
    owners = {}
    for sample, summary in samples.items():
        for capture in captures_of(summary):
            owners.setdefault(capture.get("capture_id"), []).append(sample)
    warnings = manifest.get("warnings")
    for warning in warnings if isinstance(warnings, list) else []:
        code, where, detail = (str(warning).split(":", 2) + ["", ""])[:3]
        if code not in SETTINGS["warning_codes"]:
            if code not in SETTINGS["note_codes"] and code not in unknown:
                unknown.append(code)
            continue
        key = code + "_" + detail if detail and KEY_RE.fullmatch(code + "_" + detail) else code
        if KEY_RE.fullmatch(key) is None:
            continue
        for sample in [where] if where in samples else owners.get(where, []):
            if key not in flagged.setdefault(sample, []):
                flagged[sample].append(key)
    return flagged, unknown


def capped_flags(flags, omitted):
    """At most twelve, in their order; the mildest are left out first, so the worst one stays."""
    if len(flags) <= CAP_FLAGS:
        return flags
    kept = sorted(flags, key=lambda key: FLAG_ORDER.index(flags[key]))[:CAP_FLAGS]
    omitted["flags"] += len(flags) - CAP_FLAGS
    return {key: flag for key, flag in flags.items() if key in kept}


# ------------------------------------------------------------------------------------------
# Figures of the run
# ------------------------------------------------------------------------------------------
def display(value, unit):
    """The value as text that is complete on its own."""
    if unit == "percent":
        return format(value, ",.1f") + "%"
    if unit in UNIT_WORDS:
        return format(value, ",.0f") + " " + UNIT_WORDS[unit]
    return format(value, ".2f")


def cohort_value(definition, figures, dropped):
    """A figure of the run from those of all its samples, whatever part of them the file lists."""
    chosen = [f[definition["source"]] for sample, f in figures.items()
              if f and (definition["samples"] == "all" or sample not in dropped)]
    if definition["summary"] == "pooled":
        chosen = [(part, whole) for _value, part, whole in chosen if part is not None and whole]
        scale = next(d for d in SETTINGS["sample_metrics"] if d["key"] == definition["source"]).get("scale", 1)
        return scale * sum(p for p, _w in chosen) / sum(w for _p, w in chosen) if chosen else None
    values = [value for value, _part, _whole in chosen if value is not None]
    if definition["summary"] == "sum":
        # No cell left is a result; no sample at all is none
        return sum(values) if any(figures.values()) else None
    return statistics.median(values) if values else None


def notice_entry(definition, figures, dropped, called):
    value = None
    if definition["source"] is None:
        text = "not run"
    else:
        value = tidy(cohort_value(definition, figures, dropped))
        text = "no data" if value is None else display(value, definition["unit"])
        if value is not None and definition["key"] == "total_retained_singlets" and called:
            longer = text + " (" + format(100 * value / called, ".1f") + "% kept)"
            text = longer if len(longer) <= CAP_DISPLAY else text
    limits = definition.get("thresholds") or {}
    return {
        "key": definition["key"],
        "label": definition["label"],
        "value": value,
        "unit": definition["unit"],
        "flag": flag_for(value, limits.get("pass"), limits.get("warn"), definition["direction"]),
        "display": text,
    }


def cohort_summary(samples, retained_total):
    def total(path):
        values = [field(summary, path) for summary in samples.values()]
        return sum(v for v in values if v is not None) if values else None

    called, passing = total("cells.called"), total("cells.qc_pass")
    consensus = [s for s in samples.values() if has_consensus(s)]
    doublets, scored = (sum(field(s, path) or 0 for s in consensus) for path in ("cells.consensus_doublets", "cells.called"))
    return {
        "total_cells_raw": called,
        "total_cells_retained": retained_total,
        "pct_doublets": tidy(100 * doublets / scored) if scored else None,
        "pct_low_qc": tidy(100 * (called - passing) / called) if called else None,
        # Figures of steps that this version does not have
        "integration_primary": None,
        "scib_total_score": None,
        "n_clusters": None,
        "n_cell_types": None,
        "top_cell_types": None,
        "composition_shifts": None,
        "pseudobulk_contrasts": None,
        "vdj_summary": None,
    }


# ------------------------------------------------------------------------------------------
# Modules
# ------------------------------------------------------------------------------------------
def reason_text(module, manifest):
    """The words of a manifest's reason; a reason without words stays as its code."""
    code = manifest.get("status_reason")
    if not isinstance(code, str):
        return None
    words = SETTINGS["module_reasons"].get(module, {}).get(code) or SETTINGS["reasons"].get(code) or code
    words = words[:CAP_TEXT].strip()
    return words if TEXT_RE.fullmatch(words) else None


def module_entries(bundles, groups):
    entries = {}
    for module in MODULES:
        if module in bundles:
            manifest = bundles[module][1]
            status = manifest["status"]
            entries[module] = {"status": status, "reason": None if status == "ok" else reason_text(module, manifest)}
        else:
            entries[module] = {"status": "not_run", "reason": SETTINGS["not_run"].get(module, "no result folder in this run")}
    for group in GROUPS:
        statuses = [manifest["status"] for manifest in groups.get(group, [])]
        if not statuses:
            entries[group] = {"status": "not_run", "reason": SETTINGS["not_run"].get(group, "no result folder in this run")}
            continue
        status = next(s for s in MANIFEST_STATUSES if s in statuses)
        counts = [str(statuses.count(s)) + " " + s for s in MANIFEST_STATUSES if s in statuses]
        entries[group] = {"status": status, "reason": None if status == "ok" else str(len(statuses)) + " result folders: " + ", ".join(counts)}
    return entries


# ------------------------------------------------------------------------------------------
# Self-check against the format (summary.schema.json)
# ------------------------------------------------------------------------------------------
TOP_KEYS = ["schema_version", "pipeline", "pipeline_version", "analysis_id", "entry_mode", "assay_type",
            "sample_count", "qc", "samples", "notice_metrics", "modules", "reports_expected", "cohort_summary",
            "omitted"]
QC_KEYS = ["n_pass", "n_warn", "n_fail", "n_na", "n_dropped"]
SAMPLE_FIELDS = ["id", "pipeline_status", "qc_status", "flags", "metrics"]
METRIC_KEYS = ["key", "value", "unit", "flag"]
NOTICE_KEYS = ["key", "label", "value", "unit", "flag", "display"]
COHORT_KEYS = ["total_cells_raw", "total_cells_retained", "pct_doublets", "pct_low_qc", "integration_primary",
               "scib_total_score", "n_clusters", "n_cell_types", "top_cell_types", "composition_shifts",
               "pseudobulk_contrasts", "vdj_summary"]
OMITTED_KEYS = ["samples", "sample_ids", "flags", "names_replaced"]


def check(summary):
    problems = []

    def keys(obj, expected, where):
        if not isinstance(obj, dict) or list(obj.keys()) != expected:
            problems.append(where + ": keys differ from the format")
            return False
        return True

    def count(value, where):
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            problems.append(where + ": not a non-negative integer")

    def metric(entry, expected, where, longest):
        if not keys(entry, expected, where):
            return
        value = entry["value"]
        if KEY_RE.fullmatch(entry["key"]) is None:
            problems.append(where + ".key")
        if isinstance(value, str):
            if len(value) > longest or not is_name(value):
                problems.append(where + ".value: text")
        elif value is not None and finite_number(value) is None:
            problems.append(where + ".value: not a finite number or null")
        if entry["unit"] not in UNITS or entry["flag"] not in FLAG_ORDER:
            problems.append(where + ": unit or flag")

    if not keys(summary, TOP_KEYS, "top level"):
        return problems
    if summary["schema_version"] != "2.0":
        problems.append("schema_version")
    for key in ("pipeline", "analysis_id"):
        if summary[key] is not None and not is_id(summary[key]):
            problems.append(key)
    if summary["pipeline_version"] is not None and not VERSION_RE.fullmatch(summary["pipeline_version"]):
        problems.append("pipeline_version")
    if summary["entry_mode"] not in ENTRY_MODES or summary["assay_type"] not in ASSAY_TYPES:
        problems.append("entry_mode or assay_type")
    count(summary["sample_count"], "sample_count")
    qc = summary["qc"]
    if keys(qc, QC_KEYS, "qc"):
        for key in QC_KEYS:
            count(qc[key], "qc." + key)
        if sum(qc[k] for k in QC_KEYS[:4]) != summary["sample_count"]:
            problems.append("qc counters do not sum to sample_count")
    if len(summary["samples"]) > CAP_SAMPLES:
        problems.append("samples: more than " + str(CAP_SAMPLES))
    if len(summary["samples"]) + summary["omitted"]["samples"] != summary["sample_count"]:
        problems.append("samples and omitted.samples do not sum to sample_count")
    for i, sample in enumerate(summary["samples"]):
        where = "samples[" + str(i) + "]"
        if not keys(sample, SAMPLE_FIELDS, where):
            continue
        if not is_id(sample["id"]):
            problems.append(where + ".id")
        if sample["pipeline_status"] not in ["ok"] + list(DROPPED.values()):
            problems.append(where + ".pipeline_status")
        flags = sample["flags"]
        if len(flags) > CAP_FLAGS or any(KEY_RE.fullmatch(k) is None or f not in FLAG_ORDER for k, f in flags.items()):
            problems.append(where + ".flags")
        if sample["qc_status"] != worst(flags.values()):
            problems.append(where + ".qc_status is not its worst flag")
        if len(sample["metrics"]) > CAP_METRICS or len({m["key"] for m in sample["metrics"]}) != len(sample["metrics"]):
            problems.append(where + ".metrics: too many, or a key twice")
        for entry in sample["metrics"]:
            metric(entry, METRIC_KEYS, where + ".metrics[]", CAP_NAME)
    notices = summary["notice_metrics"]
    if len(notices) > CAP_NOTICE or len({n["key"] for n in notices}) != len(notices):
        problems.append("notice_metrics: too many, or a key twice")
    for entry in notices:
        metric(entry, NOTICE_KEYS, "notice_metrics[]", CAP_LABEL)
        for key, longest in (("label", CAP_LABEL), ("display", CAP_DISPLAY)):
            if len(entry[key]) > longest or TEXT_RE.fullmatch(entry[key]) is None:
                problems.append("notice_metrics[]." + key)
    if keys(summary["modules"], MODULES + GROUPS, "modules"):
        for module, entry in summary["modules"].items():
            if keys(entry, ["status", "reason"], "modules." + module):
                if entry["status"] not in MANIFEST_STATUSES + ["not_run"]:
                    problems.append("modules." + module + ".status")
                if entry["reason"] is not None and TEXT_RE.fullmatch(entry["reason"]) is None:
                    problems.append("modules." + module + ".reason")
    reports = summary["reports_expected"]
    if len(reports) > CAP_REPORTS or len(set(reports)) != len(reports) or not all(is_name(r) for r in reports):
        problems.append("reports_expected")
    if keys(summary["cohort_summary"], COHORT_KEYS, "cohort_summary"):
        for key, value in summary["cohort_summary"].items():
            if value is not None and finite_number(value) is None:
                problems.append("cohort_summary." + key + ": not a finite number or null")
    if keys(summary["omitted"], OMITTED_KEYS, "omitted"):
        for key, value in summary["omitted"].items():
            count(value, "omitted." + key)
    return problems


# ------------------------------------------------------------------------------------------
# Size
# ------------------------------------------------------------------------------------------
def written(summary, compact):
    layout = {"separators": (",", ":")} if compact else {"indent": 2}
    return json.dumps(summary, ensure_ascii=True, allow_nan=False, **layout) + NL


def fitted(summary):
    """The text of the summary below the size limit: indented; else compact; else compact with fewer samples.

    The samples stay in the order of their IDs. Those that leave are the last by qc_status (fail, warn, na,
    pass) and then by ID, so the worst stay; omitted.samples counts them.
    """
    samples = summary["samples"]
    ranked = sorted(samples, key=lambda s: (FLAG_ORDER.index(s["qc_status"]), s["id"]))

    def keep(number):
        chosen = {s["id"] for s in ranked[:number]}
        summary["samples"] = [s for s in samples if s["id"] in chosen]
        summary["omitted"]["samples"] = summary["sample_count"] - len(summary["samples"])

    number = min(len(ranked), CAP_SAMPLES)
    keep(number)
    text = written(summary, compact=False)
    if len(text) >= SIZE_LIMIT:
        text = written(summary, compact=True)
    while len(text) >= SIZE_LIMIT and number:
        # A sample takes its own text and a comma; at least one more leaves in every round
        excess = len(text) - SIZE_LIMIT + 1
        while excess > 0 and number:
            number -= 1
            excess -= len(json.dumps(ranked[number], separators=(",", ":"))) + 1
        keep(number)
        text = written(summary, compact=True)
    return text


# ------------------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------------------
def main():
    opts = parse_options(ARGS)
    samples, bad_ids = read_qc_summaries()
    dropped, bad_status_ids = read_sample_status()
    dropped.update({s: "too_few_cells" for s, summary in samples.items() if summary.get("status") == "dropped" and s not in dropped})
    bundles, groups = read_bundles()
    capture_metrics = read_capture_metrics(bundles)
    screen = read_screen()

    omitted = {"samples": 0, "sample_ids": len(bad_ids | bad_status_ids), "flags": 0, "names_replaced": 0}
    names = Names()
    limits = {d["key"]: d for d in SETTINGS["cohort_metrics"]}
    flagged, unknown = warning_flags(bundles.get("qc_doublets", (None, {}))[1], samples)

    counters = {"pass": 0, "warn": 0, "fail": 0, "na": 0}
    figures, entries = {}, []
    for sample in sorted(set(samples) | set(dropped)):
        figures[sample] = sample_figures(samples[sample], capture_metrics) if sample in samples else {}
        metrics, flags = [], {}
        for definition in SETTINGS["sample_metrics"]:
            value = tidy(figures[sample][definition["key"]][0]) if figures[sample] else None
            flag = "na"
            if definition.get("judged_by"):
                judge = limits[definition["judged_by"]]
                values = judge.get("thresholds") or {}
                flag = flag_for(value, values.get("pass"), values.get("warn"), judge["direction"])
                flags[definition["key"]] = flag
            metrics.append({"key": definition["key"], "value": value, "unit": definition["unit"], "flag": flag})
        if screen is not None:
            metrics += screen_metrics(screen.get(sample), names)
        if sample in dropped:
            flags[dropped[sample]] = "fail"
        flags.update({key: "warn" for key in flagged.get(sample, [])})
        flags = capped_flags(flags, omitted)
        qc_status = worst(flags.values())
        counters[qc_status] += 1
        entries.append({
            "id": sample,
            "pipeline_status": DROPPED[dropped[sample]] if sample in dropped else "ok",
            "qc_status": qc_status,
            "flags": flags,
            "metrics": metrics,
        })
    omitted["names_replaced"] = names.replaced

    called = sum(field(summary, "cells.called") or 0 for summary in samples.values())
    retained = [field(summary, "cells.kept") or 0 for sample, summary in samples.items() if sample not in dropped]
    pipeline = opts.pipeline_name if is_id(opts.pipeline_name) else None
    version = opts.pipeline_version
    if version is None or not VERSION_RE.fullmatch(version):
        version = None

    summary = {
        "schema_version": "2.0",
        "pipeline": pipeline,
        "pipeline_version": version,
        "analysis_id": META_ID if is_id(META_ID) else None,
        "entry_mode": SETTINGS["entry_mode"],
        "assay_type": SETTINGS["assay_type"],
        "sample_count": len(entries),
        "qc": {
            "n_pass": counters["pass"],
            "n_warn": counters["warn"],
            "n_fail": counters["fail"],
            "n_na": counters["na"],
            "n_dropped": len(dropped),
        },
        "samples": entries,
        "notice_metrics": [notice_entry(d, figures, dropped, called) for d in SETTINGS["cohort_metrics"] if d["in_notice"]],
        "modules": module_entries(bundles, groups),
        "reports_expected": SETTINGS["reports_expected"],
        "cohort_summary": cohort_summary(samples, sum(retained) if samples else None),
        "omitted": omitted,
    }
    text = fitted(summary)

    problems = check(summary)
    if len(text) >= SIZE_LIMIT:
        problems.append("the file is not below 2 MiB")
    if problems:
        sys.stderr.write("SUMMARY_JSON internal error: the summary breaks its format: "
                         + "; ".join(problems[:20]) + NL)
        sys.exit(1)
    Path(PREFIX + ".json").write_text(text, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write('"' + PROCESS_NAME + '":' + NL)
        handle.write("    python: " + platform.python_version() + NL)

    if unknown:
        sys.stdout.write("SUMMARY_JSON: warning codes that the conventions file does not class, so that no flag is made of them: "
                         + ", ".join(c if is_id(c) else "?" for c in unknown) + NL)
    left_out = [g for g in groups if g not in GROUPS] + [m for m in bundles if m not in MODULES]
    if left_out:
        sys.stdout.write("SUMMARY_JSON: result folders without an entry of their own: " + ", ".join(n if is_id(n) else "?" for n in left_out) + NL)
    sys.stdout.write("SUMMARY_JSON: " + str(len(entries)) + " samples, " + str(len(summary["samples"])) + " listed; "
                     + str(len(text)) + " bytes" + NL)


if __name__ == "__main__":
    main()
