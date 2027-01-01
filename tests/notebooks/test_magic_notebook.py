"""Tests of magic_notebook.py and magic_conventions.yml, run inside the magic-py-sc-core image.

    python3 test_magic_notebook.py <work dir> <stage_groups fixtures dir>

<work dir> holds a copy of fixtures/published_run/ with magic_notebook.py and
magic_conventions.yml beside the notebooks (run_tests.sh prepares it). One PASS/FAIL line per
check; exit status 0 when all pass. Besides its checks it writes, for compare_helpers.py:
  <work dir>/out/python_conventions.json   the conventions file as PyYAML reads it
  <work dir>/out/python_groups.json        what the group opener returns for the fixtures
  <work dir>/out/python_errors.json        the message of each refused group entry
  <work dir>/out/python_parity.json        the HTML of each page element for the same inputs
"""
import json
import os
import re
import subprocess
import sys

WORK = os.path.abspath(sys.argv[1])
GROUPS_FIXTURES = os.path.abspath(sys.argv[2])
NOTEBOOKS = os.path.join(WORK, "published_run", "secondary", "notebooks")
OUT = os.path.join(WORK, "out")
os.makedirs(OUT, exist_ok=True)
failures = []

# The status_reason values of manifest schema 1.2: those of 1.0 and 1.1, then the single-cell ones.
STATUS_REASONS = ["no_reference_data", "no_contrasts", "no_contrasts_testable", "too_few_samples", "too_few_genes",
                  "no_genes_pass_filter", "no_mapped_genes", "no_sets_tested", "no_enriched_sets", "no_degs", "no_edges",
                  "no_modules", "no_plots", "stub", "too_few_cells", "single_sample_cohort", "unsupported_chemistry",
                  "default_skipped_chemistry", "no_raw_matrix", "no_velocity_input", "no_matching_cells",
                  "too_few_cell_types", "modality_absent", "species_not_supported", "cell_limit_exceeded", "skip_flag_set"]
STAGES = ["00_summary", "10_qc_doublets", "20_integration", "30_annotation", "40_composition", "50_pseudobulk_de",
          "55_pseudobulk_pathways", "60_programs_tfs", "70_communication", "80_trajectory_velocity", "85_cnv", "90_vdj",
          "95_subsets"]


def report(name, ok, detail=""):
    print("%s %s%s" % ("PASS" if ok else "FAIL", name, (": " + str(detail)) if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def write(name, data):
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)


def child(mode):
    """Run this file again in a fresh interpreter: `render` and `parity` with Quarto's variable set,
    `plain` and `live_tabs` without."""
    env = dict(os.environ)
    env.pop("QUARTO_DOCUMENT_PATH", None)
    if mode in ("render", "parity", "render_changed"):
        env["QUARTO_DOCUMENT_PATH"] = NOTEBOOKS
    r = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), WORK, GROUPS_FIXTURES, mode], cwd=NOTEBOOKS, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return r.returncode, r.stdout


# --------------------------------------------------------------------------------------------
# Parts that run in a child interpreter (the module reads its environment at import)
# --------------------------------------------------------------------------------------------

def element_ids(changed=False):
    """The element IDs one plotly figure and one itables table get after magic_open; with
    changed=True, plotly no longer takes its IDs from the uuid module (as an upgrade might)."""
    sys.path.insert(0, NOTEBOOKS)
    if changed:
        import types
        import uuid
        import plotly.io._html
        plotly.io._html.uuid = types.SimpleNamespace(uuid4=uuid.uuid4)
    import itables
    import pandas as pd
    import plotly.graph_objects as go
    import plotly.io as pio
    import magic_notebook as mn
    mn.magic_open("display_test.params.yml")
    div = re.search(r'id="([0-9a-f-]{36})"', pio.to_html(go.Figure(), include_plotlyjs=False)).group(1)
    table = re.search(r'id="(itables_[0-9a-f_]+)"', itables.to_html_datatable(pd.DataFrame({"a": [1]}), connected=False)).group(1)
    gpu = sorted(m for m in sys.modules if m.split(".")[0] in ("cupy", "cudf", "cuml", "cugraph", "rmm", "rapids_singlecell", "torch", "jax"))
    print(json.dumps({"div": div, "table": table, "status": mn.magic_display_status(), "gpu_modules": gpu}))


def parity():
    """The HTML of every page element for the inputs of fixtures/published_run, as rendered."""
    sys.path.insert(0, NOTEBOOKS)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import plotly.graph_objects as go
    import plotly.io as pio
    import magic_notebook as mn
    pio.renderers.default = "notebook"  # what Quarto's Jupyter engine sets with plotly-connected: false
    tag = mn.tag
    out = {}

    def keep(name, x):
        out[name] = "" if x is None else (x.render() if hasattr(x, "render") else str(x))
    nb = mn.magic_open("display_test.params.yml")
    conv = nb.conv
    groups = mn.magic_groups(nb)
    members = groups["pseudobulk"]
    b_cell = mn.magic_member_nb(nb, members[1])
    nk_cell = mn.magic_member_nb(nb, members[0])
    ann = mn.magic_bundle(nb, "annotation")
    TEXT = {"intro": ["Analysis {analysis_id} with {n} cells.", "A second paragraph."]}
    keep("text", mn.magic_text(TEXT, "intro", {"analysis_id": "PRJ042", "n": 1234}))
    keep("callout", mn.magic_callout("code_x", "A title", ["First.", "", "Second."]))
    keep("deseq2_warnings_b_cell", mn.magic_deseq2_warnings(b_cell))
    keep("deseq2_warnings_nk_cell", mn.magic_deseq2_warnings(nk_cell))
    keep("status_notes", mn.TagList(*[mn.magic_status_note(nb, k) for k in ("annotation", "composition", "integration", "cnv")]))
    keep("status_icons", mn.TagList(*[mn.magic_status_icon(s, conv) for s in ("ok", "empty", "skipped", "failed")]))
    keep("module_warnings", mn.magic_module_warnings(nb, "annotation"))
    keep("tabs", mn.magic_tabs({"one": "First pane", "two": "Second pane"}, labels=["One", "Two"], nav="method", conv=conv,
                               muted=["two"], label="Method"))
    keep("subtabs", mn.magic_tabs({"x": "X"}, nav="database", conv=conv, sub=True))
    cs = mn.magic_contrasts(b_cell)
    keep("contrast_tabs_b_cell", mn.magic_contrast_tabs(b_cell, cs, lambda cid: tag("p", None, "pane " + cid)))
    keep("contrast_tabs_nk_cell", mn.magic_contrast_tabs(nk_cell, mn.magic_contrasts(nk_cell), lambda cid: tag("p", None, "pane " + cid)))
    keep("contrast_line", mn.magic_contrast_line(cs, "A_vs_B"))
    keep("table", mn.magic_artifact_table(ann, mn.magic_artifacts(ann, "cell_types")[0], conv))
    keep("table_cut", mn.magic_artifact_table(ann, mn.magic_artifacts(ann, "cell_types")[0], conv, max_rows=2))
    keep("listed", mn.magic_artifact_table(ann, mn.magic_artifacts(ann, "wide")[0], conv))
    keep("files", mn.magic_files(nb, ["annotation", "composition"]))
    keep("files_none", mn.magic_files(nb, ["composition"]))
    static = mn.magic_png(lambda: plt.plot([1, 2, 3], [3, 1, 2]), 4, 3, "A static figure", conv)
    keep("figure", mn.magic_figure(id="fig1", interactive=go.Figure(go.Scatter(x=[1, 2, 3], y=[3, 1, 2], mode="markers")),
                                   static=static, title="Figure title", caption="A caption.", static_label="Static version"))
    keep("figure_static", mn.magic_figure(id="fig2", static=static, title="Static only"))
    keep("module_figure", mn.magic_module_figure(nb, mn.magic_artifacts(ann, "umap"), static))
    keep("footer", mn.magic_footer(nb))
    keep("cell_type_contrast_tabs", mn.magic_cell_type_contrast_tabs(
        nb, members, lambda m, v, cid: mn.magic_contrast_line(mn.magic_contrasts(v), cid)))
    print(json.dumps(out))


def live_tabs():
    """magic_tabs outside a render: the panes one under the other."""
    sys.path.insert(0, NOTEBOOKS)
    import magic_notebook as mn
    nb = mn.magic_open("display_test.params.yml")
    print(json.dumps(mn.magic_tabs({"one": "First", "two": "Second"}, labels=["One", "Two"], nav="method", conv=nb.conv).render()))


if len(sys.argv) > 3:
    {"render": element_ids, "plain": element_ids, "render_changed": lambda: element_ids(changed=True), "parity": parity,
     "live_tabs": live_tabs}[sys.argv[3]]()
    sys.exit(0)

# --------------------------------------------------------------------------------------------
# The conventions file
# --------------------------------------------------------------------------------------------

import yaml  # noqa: E402

conv_path = os.path.join(NOTEBOOKS, "magic_conventions.yml")
with open(conv_path) as fh:
    conv = yaml.safe_load(fh)
write("python_conventions.json", conv)
lines = open(conv_path).read().splitlines()
bad = []
for i, line in enumerate(lines, 1):
    body = re.sub(r"\s+# placeholder$", "", line)
    if re.match(r'^\s*#|^\s*$', line):
        bad.append((i, "comment or blank line"))
        continue
    m = re.match(r'^(\s*)(- )?([A-Za-z0-9_]+:)?\s*(.*)$', body)
    value = m.group(4)
    if value and not (re.fullmatch(r'"[^"\\]*"', value) or re.fullmatch(r"-?[0-9]+(\.[0-9]+)?", value)
                      or value in ("true", "false", "[]")):
        bad.append((i, value[:40]))
report("conventions_block_yaml_strings_double_quoted", not bad, bad[:5])
report("conventions_every_status_reason_has_text", sorted(conv["text"]["status_reason"]) == sorted(STATUS_REASONS),
       sorted(set(STATUS_REASONS) ^ set(conv["text"]["status_reason"])))
report("conventions_page_map_thirteen_stages", [p["stage"] for p in conv["pages"]] == STAGES)
menu_stages = [s for m in conv["menus"] for s in m["stages"]]
report("conventions_menus_name_pages_once_and_not_the_landing_page",
       len(menu_stages) == len(set(menu_stages)) and set(menu_stages) <= set(STAGES) and "00_summary" not in menu_stages
       and all(m["stages"] for m in conv["menus"]), menu_stages)
report("conventions_menus_hold_both_pseudobulk_pages", {"50_pseudobulk_de", "55_pseudobulk_pathways"} <= set(menu_stages))
placeholders = sum(1 for line in lines if line.endswith(" # placeholder"))
report("conventions_placeholders_marked", placeholders > 0, "%d lines marked # placeholder" % placeholders)

# --------------------------------------------------------------------------------------------
# The group opener on the stage_groups fixtures
# --------------------------------------------------------------------------------------------

sys.path.insert(0, NOTEBOOKS)
os.chdir(NOTEBOOKS)
import magic_notebook as mn  # noqa: E402


def groups_nb(bundle_groups):
    nb = mn.magic_open("display_test.params.yml")
    nb.params = dict(nb.params, bundle_groups=bundle_groups)
    return nb


PB = os.path.join(GROUPS_FIXTURES, "pseudobulk")
SUB = os.path.join(GROUPS_FIXTURES, "subsets")
fixture_groups = {
    "pseudobulk": {k: [os.path.join(PB, "PRJ042__%s.%s" % (ct, k)) for ct in ("NK_cell", "b_cell", "t_cell")]
                   for k in ("de_plots", "deseq2", "pathway")},
    "subsets": {"annotation": [os.path.join(SUB, "PRJ042__%s.annotation" % s) for s in ("lymphoid", "myeloid")]}}
nb = groups_nb(fixture_groups)
groups = mn.magic_groups(nb)
summary = {g: [{"id": m.id, "prefix": m.prefix, "label": m.label,
                "bundles": {k: {"folder": b.folder, "status": b.status, "key": b.key, "n_artifacts": len(b.artifacts),
                                "n_significant": int(mn.magic_artifact_data(b, "summary")["n_significant"].iloc[0])}
                            for k, b in sorted(m.bundles.items())}} for m in members] for g, members in groups.items()}
write("python_groups.json", summary)
report("groups_members_in_c_locale_order", [m.id for m in groups["pseudobulk"]] == ["NK_cell", "b_cell", "t_cell"]
       and [m.id for m in groups["subsets"]] == ["lymphoid", "myeloid"])
report("groups_every_member_has_its_bundles", all(sorted(m.bundles) == ["de_plots", "deseq2", "pathway"] for m in groups["pseudobulk"]))
n_sig = {m.id: [int(mn.magic_artifact_data(m.bundles[k], "summary")["n_significant"].iloc[0]) for k in ("deseq2", "de_plots", "pathway")]
         for m in groups["pseudobulk"]}
report("groups_bundles_read_by_the_per_bundle_functions", n_sig == {"b_cell": [7, 14, 21], "NK_cell": [28, 35, 42], "t_cell": [49, 56, 63]}, n_sig)
view = mn.magic_member_nb(nb, groups["pseudobulk"][1])
files = mn.magic_files(view, ["deseq2"]).render().replace("<wbr>", "")
report("groups_member_page_object_accepted", mn.magic_bundle(view, "deseq2").folder == "PRJ042__b_cell.deseq2"
       and 'data-magic-files="deseq2"' in files and "tables/PRJ042__b_cell.summary.tsv" in files)
report("groups_absent_key_gives_no_group", mn.magic_groups(mn.magic_open("display_test.params.yml"))["pseudobulk"] != []
       and mn.magic_groups(groups_nb(None)) == {})

INV = os.path.join(GROUPS_FIXTURES, "invalid")
invalid = {
    "not_a_bundle": {"pseudobulk": {"deseq2": [os.path.join(INV, "not_a_bundle")]}},
    "no_manifest": {"pseudobulk": {"deseq2": [os.path.join(INV, "no_manifest", "PRJ042__x_cell.deseq2")]}},
    "duplicate": {"pseudobulk": {"deseq2": [os.path.join(PB, "PRJ042__b_cell.deseq2"), os.path.join(INV, "duplicate", "PRJ042__b_cell.deseq2")]}},
    "manifest_in_group": {"pseudobulk": {"deseq2": [os.path.join(INV, "manifest_in_group", "manifest.json")]}},
    "wrong_key": {"pseudobulk": {"de_plots": [os.path.join(PB, "PRJ042__b_cell.deseq2")]}},
    "other_analysis": {"subsets": {"annotation": [os.path.join(SUB, "PRJ042__lymphoid.annotation")]}},
}
errors = {}
for name, bg in invalid.items():
    try:
        target = groups_nb(bg)
        if name == "other_analysis":
            target.analysis_id = "PRJ043"
        mn.magic_groups(target)
        errors[name] = None
    except mn.MagicError as exc:
        errors[name] = str(exc).replace(GROUPS_FIXTURES, "<fixtures>")
write("python_errors.json", errors)
report("groups_refuse_every_invalid_entry", all(errors.values()), errors)

# --------------------------------------------------------------------------------------------
# Cell types, then contrasts: an untested contrast is a muted entry with its reason
# --------------------------------------------------------------------------------------------

code, text = child("parity")
report("parity_elements_written", code == 0, text[-800:] if code else "")
parity_html = json.loads(text.strip().splitlines()[-1]) if code == 0 else {}
write("python_parity.json", parity_html)
h = parity_html.get("cell_type_contrast_tabs", "")


def panes_of(nav_html):
    return re.findall(r'<div class="tab-pane[^"]*" id="([^"]+)"', nav_html)


outer = re.match(r'<div class="magic-tabs" data-magic-nav="cell_type"[^>]*>', h)
keys_ct = re.findall(r'data-magic-key="([^"]+)">(NK_cell|b_cell|t_cell)</a>', h)
contrast_navs = re.findall(r'<div class="magic-tabs" data-magic-nav="contrast"[^>]*><ul class="nav nav-pills magic-nav" role="tablist">(.*?)</ul>', h)
entries = [re.findall(r'<a class="([^"]+)"[^>]*data-magic-key="([^"]+)">', nav) for nav in contrast_navs]
report("cell_type_navigation_written", bool(outer) and [k for k, _ in keys_ct] == ["NK_cell", "b_cell", "t_cell"], keys_ct)
report("cell_type_panes_hold_the_same_contrast_entries", len(entries) == 3 and all([k for _, k in e] == ["A_vs_B", "C_vs_B"] for e in entries), entries)
muted = [[k for c, k in e if "magic-nav-muted" in c] for e in entries]
report("untested_contrast_is_muted_for_its_cell_type_only", muted == [["C_vs_B"], [], ["C_vs_B"]], muted)
untested = re.findall(r'<div class="magic-untested"><p class="magic-contrast-line" data-magic-contrast="([^"]+)"><strong>[^<]*</strong></p><p>([^<]*)</p></div>', h)
report("untested_pane_gives_the_reason_and_no_other_result",
       untested == [("C_vs_B", "Not tested: group C has one sample with cells of this type"),
                    ("C_vs_B", "Not tested: t_cell has no result for this contrast")]
       and h.count("of 1200 genes tested.") == 4, untested)

# --------------------------------------------------------------------------------------------
# Tables with IDs and missing numbers, warnings that name a sample or a capture
# --------------------------------------------------------------------------------------------

path = os.path.join(OUT, "ids.tsv")
with open(path, "w") as fh:
    fh.write("sample\tcells\tshare\tp\tnote\n007\t3\t0.25\t1.23456e-14\t\n1e3\t4\t\t2\ttext\n")
ids = mn.magic_read_tsv(path)
report("ids_are_read_as_text", list(ids["sample"]) == ["007", "1e3"] and ids["cells"].sum() == 7, list(ids["sample"]))
html = mn.magic_table(ids, nb.conv).render()
rows = [re.findall(r"<td[^>]*>(.*?)</td>", r) for r in re.findall(r"<tr>(<td.*?)</tr>", html, flags=re.S)]
report("numbers_are_short_and_a_missing_value_is_empty", rows == [["007", "3", "0.25", "1.235e-14", ""], ["1e3", "4", "", "2", "text"]] and "dt-right" in html, rows)

DEFS = nb.conv["text"]["qc_warnings"]
VALUES = {"min_cells": 50, "solo_min_cells": 1000}


def qc_page(manifest, params=None):
    b = mn.Bundle(key="qc_doublets", dir=OUT, folder="PRJ042.qc_doublets", manifest=manifest, status=manifest.get("status"), artifacts=manifest.get("artifacts", []))
    return mn.Notebook(params=params or {}, conv=nb.conv, analysis_id="PRJ042", bundles={"qc_doublets": b})


def boxes(*warnings, **options):
    page = qc_page({"warnings": list(warnings)})
    found = mn.magic_warning_boxes(page, "qc_doublets", DEFS, VALUES, **options)
    return [] if found is None else [(b.attrs["data-magic-warning"], re.sub(r"<[^>]+>", "", b.render())) for b in found.children]


got = boxes("too_few_called_cells:S1:scdblfinder", "sample_dropped:S1:too_few_cells", "too_few_called_cells:S2", "a_new_code:S1")
report("warning_boxes_name_where_and_what", [k for k, _ in got] == ["sample_dropped", "too_few_called_cells"]
       and "excluded from downstream analysis: S1." in got[0][1] and "minimum of 50" in got[0][1] and "S1 (scDblFinder), S2." in got[1][1], got)
report("warning_boxes_can_leave_one_out", [k for k, _ in boxes("sample_dropped:S1:too_few_cells", "most_cells_called:S1:solo", leave_out=("sample_dropped",))] == ["most_cells_called"])
report("warning_boxes_by_type", boxes("mad_is_zero:S1:n_counts", types=("warning",)) == [] and "S1 (counts per cell)" in boxes("mad_is_zero:S1:n_counts")[0][1])
not_scored = boxes("cells_not_scored:S1:doubletdetection", "cells_not_scored:S2:doubletdetection")
report("cells_a_method_did_not_score_have_a_note", [k for k, _ in not_scored] == ["cells_not_scored"] and "for: S1 (DoubletDetection), S2 (DoubletDetection)." in not_scored[0][1]
       and boxes("cells_not_scored:S1:doubletdetection", types=("warning",)) == [], not_scored)
many = boxes(*["cellbender_failed:S%02d" % i for i in range(30)])[0][1]
report("warning_boxes_cut_long_lists", "S09 (CellBender did not converge) and 20 more" in many and "S10" not in many, many)
every = [boxes("%s:S1" % code) for d in DEFS.values() for code in d["codes"]]
dropped_page = qc_page({"status": "skipped", "status_reason": "too_few_cells", "metrics": {"n_samples": 3}})
report("a_run_without_a_sample_left_has_its_own_box_and_note", "All 3 sample(s)" in mn.magic_none_left(dropped_page).render()
       and mn.magic_module_note(dropped_page, "qc_doublets") == nb.conv["text"]["module_note"]["qc_doublets"]["too_few_cells"]
       and mn.magic_none_left(qc_page({"status": "ok"})) is None and mn.magic_module_note(qc_page({"status": "ok"}), "qc_doublets") == "Completed")
report("every_warning_text_can_be_filled", all(len(b) == 1 and "{" not in b[0][1] for b in every), len(every))

# --------------------------------------------------------------------------------------------
# Captions and headings of the conventions file, heights, the draft of the methods
# --------------------------------------------------------------------------------------------

import matplotlib.figure  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.graph_objects as go  # noqa: E402

conv = dict(nb.conv, captions={"tables": {"samples": "Own table"}, "figures": {"ambient": "Own figure"}})
artifact = {"kind": "ambient", "type": "plot", "caption": "From the manifest"}
report("captions_conventions_file_first_then_manifest", mn.magic_caption(conv, artifact) == "Own figure" and mn.magic_caption(conv, dict(artifact, type="table")) == "From the manifest"
       and mn.magic_caption(conv, {"kind": "samples", "type": "table", "caption": "x"}) == "Own table" and mn.magic_caption(dict(conv, captions=None), artifact) == "From the manifest"
       and mn.magic_caption(dict(conv, captions={"figures": None}), artifact) == "From the manifest")
page = mn.Notebook(params={}, conv=conv, analysis_id="PRJ042", bundles={})
report("captions_reach_the_figure_of_a_module", "Own figure" in mn.magic_module_figure(page, [dict(artifact, format="png", title="T")], "x").render()
       and "From the manifest" in mn.magic_module_figure(page, [dict(artifact, format="png", title="T", kind="other")], "x").render())
renamed = mn.magic_rename_columns(pd.DataFrame({"a": [1], "b": [2], "c": [3]}), {"c": "MAD limit ({nmads} MAD)", "x": "absent", "a": "A"}, {"nmads": "5"})
report("headings_are_filled_and_order_the_columns", list(renamed.columns) == ["MAD limit (5 MAD)", "A"], list(renamed.columns))
low, high = go.Figure().update_layout(height=200), go.Figure().update_layout(height=900)
report("interactive_figures_have_a_lowest_height", mn.magic_page_figure(low, conv).layout.height == conv["figures"]["min_interactive_height"]
       and mn.magic_page_figure(high, conv).layout.height == 900)
drawn = matplotlib.figure.Figure(figsize=(8, 1))
mn.magic_drawn_figure(drawn, "x", conv)
report("static_figures_have_a_lowest_height", list(drawn.get_size_inches()) == [8, conv["figures"]["min_height"]], list(drawn.get_size_inches()))


def draft(captures, ambient, callers, action="filter", kept=(120, 80), version="1.2.3"):
    """The draft for captures [(source, declared, detected)], ambient [(method, skipped, reason)] and the
    callers that ran in each capture."""
    ids = ["S%d" % (i + 1) for i in range(len(captures))]
    tables = {
        "samples": pd.DataFrame({"sample": ids[:len(kept)], "status": ["ok" if k >= 50 else "dropped" for k in kept], "cells_kept": kept}),
        "captures": pd.DataFrame([{"capture_id": i, "source": s, "species": "human", "chemistry_declared": d, "chemistry_detected": f} for i, (s, d, f) in zip(ids, captures)]),
        "ambient": pd.DataFrame([{"capture_id": i, "method": m, "skipped": k, "skip_reason": r} for i, (m, k, r) in zip(ids, ambient)]),
        "doublets": pd.DataFrame([{"capture_id": i, "caller": c, "ran": c in own} for i, own in zip(ids, callers) for c in ("scdblfinder", "doubletdetection", "solo", "scrublet", "consensus")]),
    }
    artifacts = []
    for kind, table in tables.items():
        table.to_csv(os.path.join(OUT, kind + ".tsv"), sep="\t", index=False)
        artifacts.append({"kind": kind, "type": "table", "format": "tsv", "path": kind + ".tsv"})
    params = {"assay_type": "scrna", "qc_nmads": 5.0, "doublet_action": action, "min_cells_per_sample": 50}
    return mn.magic_methods_draft(qc_page({"status": "ok", "artifacts": artifacts, "params": params}, {"pipeline_version": version} if version else {}))


BENDER, ALL = ("cellbender", False, None), ("scdblfinder", "doubletdetection", "scrublet", "consensus")
V3, CR = ("starsolo", "10x_3p_v3", "10x_3p"), ("cellranger", "auto", "10x_5p")
CASES = {
    "starsolo": (draft([V3, V3], [BENDER, BENDER], [ALL, ALL]), [
        "MaGIC-scRNAseq (1.2.3) for single-cell RNA-seq (human). The reads of 2 captures (10x Genomics 3' v3 gene expression) were aligned and quantified with STARsolo",
        "removed per capture with CellBender. ", "thresholds (5 MAD) on total UMI counts, detected genes, and the mitochondrial fraction, bounded by fixed limits", "using scDblFinder, DoubletDetection and Scrublet, defining", "consensus doublets were removed. ",
        "fewer than 50 cells", "(2 of 2 samples and 200 kept cells retained)"]),
    "cellranger_flag_one_capture": (draft([CR], [BENDER], [("scdblfinder", "doubletdetection", "solo", "consensus")], action="flag", kept=(1234,)), [
        "The reads of 1 capture (10x Genomics 5' gene expression) were aligned and quantified with Cell Ranger", "scDblFinder, DoubletDetection and SOLO, defining",
        "consensus doublets were marked, but not removed. ", "(1 of 1 samples and 1,234 kept cells retained)"]),
    "solo_in_one_of_two": (draft([CR, CR], [BENDER, BENDER], [("scdblfinder", "doubletdetection", "solo"), ALL]), [
        "using scDblFinder, DoubletDetection and SOLO in 1 of 2 captures and scDblFinder, DoubletDetection and Scrublet in 1 of 2 captures, defining"]),
    "ambient_failed_in_one": (draft([V3, V3], [BENDER, ("cellbender", True, "cellbender_failed")], [ALL, ("scdblfinder",)]), [
        "removed per capture with CellBender in 1 of 2 captures. It was not removed in 1 of 2 captures (CellBender did not converge). ",
        "consensus doublets were removed (in 1 of 2 captures fewer than two methods gave calls, so none was called there). "]),
    "delivered_all_dropped": (draft([("10x_h5", "unknown", None), ("counts_tsv", "10x_flex", "10x_flex")], [("none", True, "no_raw_matrix"), ("none", True, "disabled")], [(), ()], kept=(10, 3), version=None), [
        "MaGIC-scRNAseq ((not recorded))", "Count matrices of 2 captures (chemistry not recorded, 10x Genomics Flex), quantified elsewhere and delivered as 10x matrix file (.h5) and count table, were used",
        "Ambient RNA was not removed (no raw (unfiltered) count matrix was available; switched off for this run). ", "consensus doublets were therefore not called. ",
        "(0 of 2 samples and 0 kept cells retained)"]),
}
for case, (text, wanted) in CASES.items():
    absent = [w for w in wanted if w not in text]
    report("methods_draft_" + case, not absent and "{" not in text and "  " not in text and "\n" not in text, absent and [absent, text])

# The chemistry in words: the more specific of the value given and the value found, each once
chemistries = pd.DataFrame([{"chemistry_declared": d, "chemistry_detected": f} for d, f in (("10x_3p_v3", "10x_3p"), ("10x_3p_v3", "10x_3p"), ("auto", "10x_5p"), ("unknown", None))])
report("chemistry_labels_name_the_more_specific_value_once", mn.magic_chemistry_labels(chemistries, nb.conv)
       == "10x Genomics 3' v3 gene expression, 10x Genomics 5' gene expression, chemistry not recorded", mn.magic_chemistry_labels(chemistries, nb.conv))

# --------------------------------------------------------------------------------------------
# Element IDs: seeded while rendering only
# --------------------------------------------------------------------------------------------

runs = {}
for mode in ("render", "render", "plain", "plain"):
    code, text = child(mode)
    runs.setdefault(mode, []).append(json.loads(text.strip().splitlines()[-1]) if code == 0 else {"error": text[-400:]})
r1, r2 = runs["render"]
p1, p2 = runs["plain"]
report("ids_seeded_while_rendering", "div" in r1 and r1["div"] == r2["div"] and r1["table"] == r2["table"], [r1, r2])
report("ids_random_outside_a_render", "div" in p1 and p1["div"] != p2["div"] and p1["table"] != p2["table"])
report("import_touches_no_gpu_library", r1.get("gpu_modules") == [] and p1.get("gpu_modules") == [], r1.get("gpu_modules"))
report("relied_on_pieces_present_in_this_image", r1.get("status") == {"seeding": None, "live_plotly": None, "live_itables": None},
       r1.get("status"))
changed = [child("render_changed") for _ in range(2)]
c1, c2 = [json.loads(t.strip().splitlines()[-1]) if code == 0 else {"error": t[-400:]} for code, t in changed]
report("seeding_guard_quiet_when_plotly_changes", "div" in c1 and c1["status"]["seeding"] is not None and c1["div"] != c2["div"],
       c1.get("status", c1))
code, text = child("live_tabs")
stacked = json.loads(text.strip().splitlines()[-1]) if code == 0 else ""
report("tabs_stacked_outside_a_render", stacked == '<div class="magic-pane"><h4>One</h4>First</div><div class="magic-pane"><h4>Two</h4>Second</div>', stacked)

# --------------------------------------------------------------------------------------------
# A live kernel (ipykernel through jupyter_client, as JupyterLab starts it)
# --------------------------------------------------------------------------------------------

from jupyter_client.manager import start_new_kernel  # noqa: E402

LIVE = r'''
import magic_notebook as mn, plotly.io as pio, plotly.graph_objects as go
print("RENDERER", pio.renderers.default, mn.magic_live_kernel(), mn.magic_in_report())
'''


def kernel_run(km, kc, code):
    outputs = []
    msg_id = kc.execute(code)
    while True:
        msg = kc.get_iopub_msg(timeout=120)
        if msg["parent_header"].get("msg_id") != msg_id:
            continue
        t = msg["msg_type"]
        if t == "status" and msg["content"]["execution_state"] == "idle":
            return outputs
        if t in ("display_data", "execute_result"):
            outputs.append({"mimes": sorted(msg["content"]["data"]), "html": msg["content"]["data"].get("text/html", "")})
        elif t == "stream":
            outputs.append({"stream": msg["content"]["text"]})
        elif t == "error":
            outputs.append({"error": msg["content"]["ename"] + ": " + msg["content"]["evalue"]})


BROKEN = "import plotly.io._base_renderers as base\ndel base.HtmlRenderer\n"
for mode in ("live", "render", "broken"):
    env = dict(os.environ)
    env.pop("QUARTO_DOCUMENT_PATH", None)
    if mode == "render":
        env["QUARTO_DOCUMENT_PATH"] = NOTEBOOKS
    km, kc = start_new_kernel(kernel_name="magic-py-sc-core", cwd=NOTEBOOKS, env=env)
    try:
        imp = kernel_run(km, kc, (BROKEN if mode == "broken" else "") + LIVE)
        fig1 = kernel_run(km, kc, 'go.Figure(go.Scatter(x=[1, 2], y=[2, 1])).show()')
        fig2 = kernel_run(km, kc, 'go.Figure(go.Scatter(x=[1, 2], y=[1, 2])).show()')
        blocks = kernel_run(km, kc, 'mn.TagList(mn.magic_figure(id="a", interactive=go.Figure()), mn.magic_figure(id="b", interactive=go.Figure()))')
    finally:
        kc.stop_channels()
        km.shutdown_kernel(now=True)
    text = "".join(o.get("stream", "") for o in imp)
    htmls = [o for o in imp if "html" in o]
    if mode == "live":
        report("live_kernel_registers_the_html_renderer", "RENDERER magic_live True False" in text, text.strip())
        report("live_kernel_writes_the_table_library_before_its_script",
               len(htmls) == 3 and "injectModule" in htmls[0]["html"] and "set_or_remove_dark_class" in htmls[1]["html"]
               and "injectModule" in htmls[2]["html"], [len(o["html"]) for o in htmls])
        report("live_figures_are_html_plotlyjs_once",
               [o["mimes"] for o in fig1] == [["text/html"], ["text/html"]] and "plotly.js v" in fig1[0]["html"]
               and [o["mimes"] for o in fig2] == [["text/html"]] and "plotly.js v" not in fig2[0]["html"]
               and "Plotly.newPlot" in fig2[0]["html"] and "cdnjs" not in fig1[1]["html"] + fig2[0]["html"],
               [[o["mimes"] for o in fig1], [o["mimes"] for o in fig2]])
        report("live_figure_blocks_write_no_second_plotlyjs",
               len(blocks) == 1 and "plotly.js v" not in blocks[0]["html"] and blocks[0]["html"].count("Plotly.newPlot") == 2
               and blocks[0]["html"].count('data-magic-figure=') == 2, [len(o.get("html", "")) for o in blocks])
    elif mode == "broken":
        report("live_renderer_guard_quiet_when_plotly_changes",
               "Interactive figures will not display in this session: plotly has no HtmlRenderer class." in text
               and "RENDERER plotly_mimetype True False" in text and not any("error" in o for o in imp + fig1), text.strip())
    else:
        report("kernel_started_by_a_render_keeps_plotlys_renderer", "magic_live" not in text and "False True" in text
               and len(htmls) == 2, text.strip())

print("%d check(s) failed: %s" % (len(failures), ", ".join(failures)) if failures else "all checks passed")
sys.exit(1 if failures else 0)
