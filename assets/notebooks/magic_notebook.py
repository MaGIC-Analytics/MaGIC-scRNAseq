"""magic_notebook.py: helpers shared by the Python stage notebooks of magic-scrnaseq.

The Python counterpart of magic_notebook.R: the same conventions file, the same page elements
with the same HTML structure and data-magic-* hooks, the same function names where the concept
is the same. A notebook imports this module in its first cell and calls magic_open(). That cell
must keep its output (echo: false, not include: false): importing the module writes the table
library into the page. Everything else here turns bundle files into page elements: text
blocks, warning boxes, navigation, tables, figures and the list of result files. Figures are
drawn by the figure code of the analysis modules; nothing here computes a result. Every string
taken from a manifest or a table is inserted as escaped text.

Tables are itables in offline mode: the table library is embedded in the page and nothing is
fetched. Figures and tables are shown the ordinary way (fig.show(), itables show()) or inside
the page elements below, which write the same HTML.

Two settings depend on where the code runs:
- while a page is rendered (Quarto's Jupyter engine), the element IDs of plotly figures and
  itables tables come from a seeded source, so that the same inputs give the same page;
- in a kernel JupyterLab started, plotly figures are written as HTML that JupyterLab draws
  without a plotly extension, and the table library is written before the script that needs
  it. Nothing of this happens while a page is rendered.
"""
import base64
import csv
import html as _html
import inspect
import io
import json
import os
import random
import re
import sys
import types
import uuid

import itables
import itables.javascript
import itables.options
import pandas as pd
import plotly.io as pio
import plotly.io._html
import yaml
from IPython.display import HTML, display

# --------------------------------------------------------------------------------------------
# Where the code runs
# --------------------------------------------------------------------------------------------

# True while the page is rendered: Quarto's Jupyter engine starts the kernel with
# QUARTO_DOCUMENT_PATH set; a kernel JupyterLab starts has no QUARTO_ variable.
RENDERING = "QUARTO_DOCUMENT_PATH" in os.environ


def magic_in_report():
    """True while the page is rendered, False in a live kernel."""
    return RENDERING


def magic_live_kernel():
    """True in a kernel JupyterLab started (ipykernel), False while a page is rendered or in a
    plain Python process."""
    if RENDERING:
        return False
    try:
        shell = get_ipython()  # noqa: F821 - defined inside an IPython kernel
    except NameError:
        return False
    return type(shell).__module__.startswith("ipykernel.")


class MagicError(Exception):
    """A problem with the inputs of a page, in words the reader can act on."""


def magic_fail(*parts):
    raise MagicError("".join(str(p) for p in parts))


# --------------------------------------------------------------------------------------------
# HTML elements
# --------------------------------------------------------------------------------------------

_VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "source", "track", "wbr"}


class Raw(str):
    """HTML written as it is (the output of plotly or itables, or markup built here)."""

    def _repr_html_(self):
        return str(self)


class Tag:
    """An HTML element: escaped text, attributes in the order given, None for an absent one."""

    def __init__(self, name, attrs=None, *children):
        self.name, self.attrs, self.children = name, dict(attrs or {}), children

    def render(self):
        attrs = "".join(' %s="%s"' % (k, _html.escape(str(v), quote=True)) for k, v in self.attrs.items() if v is not None)
        if self.name in _VOID:
            return "<%s%s/>" % (self.name, attrs)
        return "<%s%s>%s</%s>" % (self.name, attrs, _render(self.children), self.name)

    def __str__(self):
        return self.render()

    def _repr_html_(self):
        return self.render()


class TagList:
    """Several elements one after the other."""

    def __init__(self, *children):
        self.children = children

    def render(self):
        return _render(self.children)

    def __str__(self):
        return self.render()

    def _repr_html_(self):
        return self.render()


def _render(children):
    out = []
    for c in children:
        if c is None:
            continue
        if isinstance(c, Raw):
            out.append(str(c))
        elif isinstance(c, (Tag, TagList)):
            out.append(c.render())
        elif isinstance(c, (list, tuple)):
            out.append(_render(c))
        else:
            out.append(_html.escape(str(c), quote=False))
    return "".join(out)


def tag(name, attrs=None, *children):
    return Tag(name, attrs, *children)


# --------------------------------------------------------------------------------------------
# Tables library, element IDs and live display
# --------------------------------------------------------------------------------------------

# What this module relies on in plotly and itables beyond their public functions. Each check
# gives None when the piece is there, else a sentence saying what is missing; the tests assert
# that every check passes in the image, so that an upgrade fails a test, not a session.


class _SeededUUID:
    """A stand-in for the uuid module whose uuid4() draws from a fixed seed."""

    UUID = uuid.UUID

    def __init__(self, seed):
        self._rng = random.Random(seed)

    def uuid4(self):
        return uuid.UUID(int=self._rng.getrandbits(128), version=4)


def _seeding_problem():
    for label, module in (("plotly.io._html", sys.modules.get("plotly.io._html")),
                          ("itables.javascript", itables.javascript)):
        source = getattr(module, "uuid", None)
        if source is not uuid and not isinstance(source, _SeededUUID):
            return "%s does not take its element IDs from uuid.uuid4" % label
    return None


def _live_plotly_problem():
    try:
        from plotly.io._base_renderers import HtmlRenderer
    except ImportError:
        return "plotly has no HtmlRenderer class"
    try:
        init = inspect.signature(HtmlRenderer.__init__).parameters
        to_html = inspect.signature(pio.to_html).parameters
    except (TypeError, ValueError):
        return "plotly's HtmlRenderer cannot be inspected"
    missing = [p for p in ("connected", "full_html", "global_init", "include_plotlyjs") if p not in init]
    missing += [p for p in ("config", "auto_play", "include_plotlyjs", "include_mathjax", "full_html", "animation_opts", "validate")
                if p not in to_html]
    missing += [m for m in ("activate", "to_mimebundle") if not callable(getattr(HtmlRenderer, m, None))]
    if missing:
        return "plotly's HtmlRenderer or to_html lacks %s" % ", ".join(missing)
    return None


def _live_itables_problem():
    if not callable(getattr(itables.javascript, "generate_init_offline_itables_html", None)):
        return "itables has no generate_init_offline_itables_html"
    if not getattr(itables.options, "dt_bundle", None):
        return "itables has no dt_bundle option"
    return None


def magic_display_status():
    """None for each piece this module relies on that is in place, else what is missing."""
    return {"seeding": _seeding_problem(), "live_plotly": _live_plotly_problem(), "live_itables": _live_itables_problem()}


def _seed_element_ids(seed):
    """While a page is rendered: plotly's div IDs and itables' table IDs from a fixed seed. A
    live kernel keeps random IDs, which a re-run cell never repeats."""
    if not RENDERING or _seeding_problem():
        return
    ids = _SeededUUID(seed)
    sys.modules["plotly.io._html"].uuid = ids
    itables.javascript.uuid = ids


def _live_itables_library():
    """itables' offline mode writes the script that sets its dark-theme class before the script
    that loads its library; in JupyterLab the first then fails and tables lose their dark
    colours. In a live kernel the library is written first (itables loads it only once)."""
    if _live_itables_problem():
        return
    display(HTML(itables.javascript.generate_init_offline_itables_html(itables.options.dt_bundle)))


_LIVE_PLOTLY_UNAVAILABLE = None


def _register_live_plotly():
    """In a live kernel plotly answers with its own MIME type only, which JupyterLab draws only
    with the plotly extension. Here figures come as HTML instead: plotly.js once per kernel,
    inline, before the first figure, then each figure drawn with it, without MathJax (which
    plotly's notebook renderer would load from a CDN). Figures keep plotly's own light look in
    JupyterLab's dark theme."""
    global _LIVE_PLOTLY_UNAVAILABLE
    problem = _live_plotly_problem()
    if problem:
        _LIVE_PLOTLY_UNAVAILABLE = problem
        print("Interactive figures will not display in this session: %s." % problem)
        return
    from plotly.io._base_renderers import HtmlRenderer

    class LivePlotlyRenderer(HtmlRenderer):
        def __init__(self):
            super().__init__(connected=False, full_html=False, global_init=True, include_plotlyjs=False)
            self._active = False

        def activate(self):
            # plotly activates a renderer each time a figure is turned into HTML outside fig.show();
            # plotly.js is written once per kernel all the same
            if not self._active:
                self._active = True
                super().activate()

        def to_mimebundle(self, fig_dict):
            return {"text/html": pio.to_html(fig_dict, config=self.config, auto_play=self.auto_play,
                                              include_plotlyjs=False, include_mathjax=False, full_html=False,
                                              animation_opts=self.animation_opts, validate=False)}

    pio.renderers["magic_live"] = LivePlotlyRenderer()
    pio.renderers.default = "magic_live"


if magic_live_kernel():
    _live_itables_library()
# The table library is embedded in the page and nothing is fetched.
itables.init_notebook_mode(all_interactive=False, connected=False)
if magic_live_kernel():
    _register_live_plotly()


def _figure_html(fig):
    """The HTML a plotly figure shows as cell output under the current renderer (the renderer is
    set up on first use, as fig.show() does)."""
    bundle = fig._repr_mimebundle_()
    if "text/html" in bundle:
        return Raw(bundle["text/html"])
    return tag("p", {"class": "magic-caption"},
               "This figure is not drawn in this session%s." % (": " + _LIVE_PLOTLY_UNAVAILABLE if _LIVE_PLOTLY_UNAVAILABLE else ""))


# --------------------------------------------------------------------------------------------
# Parameters, conventions, bundles
# --------------------------------------------------------------------------------------------


class Bundle(types.SimpleNamespace):
    """A result folder of the run: key, dir, folder, manifest, status, artifacts."""


class Notebook(types.SimpleNamespace):
    """The page's parameters (params), conventions (conv), bundles and analysis_id."""

    def __repr__(self):
        lines = ["Analysis %s - stage %s" % (self.analysis_id, self.params.get("stage"))]
        for b in self.bundles.values():
            lines.append("  %-11s %-8s %3d files  %s" % (b.key, b.status, len(b.artifacts), b.dir))
        return "\n".join(lines)


def _read_yaml(path):
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def _read_manifest(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def magic_open(params_file, conventions_file="magic_conventions.yml"):
    """The page's parameters file, the conventions file and the manifest of every bundle the
    params file names; a manifest must name the module and analysis the params file gives for
    it."""
    p = _read_yaml(params_file)
    conv = _read_yaml(conventions_file)
    _seed_element_ids(conv["module_constants"]["seed"])
    bundles = {}
    for key, d in (p.get("bundles") or {}).items():
        mf = os.path.join(d, "manifest.json")
        if not os.path.exists(mf):
            magic_fail("bundle ", key, ": no manifest.json in ", d)
        m = _read_manifest(mf)
        if m.get("module") != key:
            magic_fail("bundle ", d, ": the manifest names module ", m.get("module"), ", not ", key)
        if m.get("analysis_id") != p["analysis_id"]:
            magic_fail("bundle ", d, ": analysis ", m.get("analysis_id"), ", not ", p["analysis_id"])
        bundles[key] = Bundle(key=key, dir=d, folder=os.path.basename(d), manifest=m, status=m.get("status"),
                              artifacts=m["artifacts"] if isinstance(m.get("artifacts"), list) else [])
    return Notebook(params=p, conv=conv, bundles=bundles, analysis_id=p["analysis_id"])


def magic_bundle(nb, key, ok_only=False):
    """A bundle of the page; None when absent (or, with ok_only, when its status is not ok)."""
    b = nb.bundles.get(key)
    return None if b is None or (ok_only and b.status != "ok") else b


def _as_list(x):
    return [x] if isinstance(x, str) else list(x)


def magic_artifacts(b, kinds, contrast=None, formats=None):
    if b is None:
        return []
    kinds = _as_list(kinds)
    formats = None if formats is None else _as_list(formats)
    return [a for a in b.artifacts if a.get("kind") in kinds and (formats is None or a.get("format") in formats)
            and (contrast is None or a.get("contrast_id") == contrast)]


def magic_file(b, a):
    """The file of an artifact: a relative path inside the bundle, checked."""
    p = a.get("path")
    if not isinstance(p, str) or p.startswith("/") or ".." in p.split("/"):
        magic_fail("bundle ", b.folder, ": artifact path ", p, " is not a relative path inside the bundle")
    f = os.path.join(b.dir, p)
    if not os.path.exists(f):
        magic_fail("bundle ", b.folder, ": ", p, " does not exist")
    return f


def magic_artifact_file(b, kind, contrast=None, format=None):
    a = magic_artifacts(b, kind, contrast, format)
    return magic_file(b, a[0]) if a else None


# Columns of IDs, read as text whatever they look like: a sample may be named 007
MAGIC_ID_COLUMNS = ("sample", "capture_id", "pool_id", "cell_id")


def magic_read_tsv(path, nrows=None):
    return pd.read_csv(path, sep="\t", quoting=csv.QUOTE_NONE, na_values=["NA", ""], keep_default_na=False,
                       nrows=nrows, dtype={c: "str" for c in MAGIC_ID_COLUMNS})


def magic_artifact_data(b, kind, contrast=None):
    """A table artifact of a bundle as a data frame; None when the bundle lists none of that kind."""
    f = magic_artifact_file(b, kind, contrast, "tsv")
    return None if f is None else magic_read_tsv(f)


def magic_read_matrix(path):
    """A genes x samples table (columns gene_id, gene_name, then one per sample) as a data frame
    indexed by gene ID, and the gene names (the ID where a name is missing)."""
    df = magic_read_tsv(path)
    values = df.drop(columns=[c for c in ("gene_id", "gene_name") if c in df.columns])
    values.index = df["gene_id"]
    names = df["gene_name"] if "gene_name" in df.columns else df["gene_id"]
    name = [i if (pd.isna(n) or n == "") else n for i, n in zip(df["gene_id"], names)]
    return {"values": values, "gene_name": pd.Series(name, index=df["gene_id"])}


def magic_run_value(nb, name):
    """A value fixed by the run, from the manifest field the conventions file names for it."""
    src = (nb.conv.get("run_values") or {}).get(name)
    if src is None:
        magic_fail("conventions: no run value ", name)
    b = nb.bundles.get(src["module"])
    if b is None:
        return None
    v = b.manifest
    for k in src["field"].split("."):
        if not isinstance(v, dict):
            return None
        v = v.get(k)
    return v


def magic_run_label(nb, name):
    """The label the conventions file gives a run value, or its name."""
    return nb.conv["run_values"][name].get("label") or name


def magic_seed(conv, recorded):
    """The seed a module's figures are drawn with: the one its manifest records, else the
    modules' default from the conventions file."""
    return conv["module_constants"]["seed"] if recorded is None else recorded


def magic_color_by(nb, metadata):
    """The colour variables of the run (de_plots color_by) that are columns of the sample metadata."""
    v = magic_run_value(nb, "color_by")
    if v is None or metadata is None:
        return []
    return [x for x in (s.strip() for s in str(v).split(",")) if x in metadata.columns and x != "sample"]


def magic_direction_colours(conv):
    d = conv["colours"]["direction"]
    return {"up": d["up"], "down": d["down"], "not significant": d["not_significant"]}


def magic_palettes(conv):
    return list(conv["colours"]["group_palettes"])


# --------------------------------------------------------------------------------------------
# Contrasts
# --------------------------------------------------------------------------------------------

_CONTRAST_COLUMNS = ["contrast_id", "tested", "label", "note", "n_tested", "n_up", "n_down"]


def magic_contrasts(nb):
    """Every contrast of the run: the tested ones in the order DESeq2 reports them, then the
    skipped ones in the order of the contrasts table, each with a one-line description and the
    counts."""
    b = magic_bundle(nb, "deseq2")
    if b is None:
        return pd.DataFrame({c: [] for c in _CONTRAST_COLUMNS})
    mets = (b.manifest.get("metrics") or {}).get("contrasts")
    mets = mets if isinstance(mets, list) else []
    rf = magic_artifact_file(b, "contrasts_resolved")
    resolved = None if rf is None else magic_read_tsv(rf)
    tested_ids = [m.get("contrast_id") for m in mets]
    all_ids = list(dict.fromkeys(tested_ids + ([] if resolved is None else list(resolved["contrast_id"]))))

    def describe(cid):
        if resolved is None:
            return ""
        r = resolved[resolved["contrast_id"] == cid]
        if not len(r):
            return ""

        def g(col):
            return str(r[col].iloc[0]) if col in r.columns and not pd.isna(r[col].iloc[0]) else None
        what = ("%s (model coefficients)" % g("comparison") if g("comparison") is not None
                else "%s vs %s (%s)" % (g("target"), g("reference"), g("variable")))
        return what + ("; design %s" % g("resolved_formula") if g("resolved_formula") is not None else "")

    def note(cid):
        if resolved is None or "note" not in resolved.columns:
            return None
        v = resolved.loc[resolved["contrast_id"] == cid, "note"]
        return str(v.iloc[0]) if len(v) and not pd.isna(v.iloc[0]) else None

    def count(cid, f):
        m = [x for x in mets if x.get("contrast_id") == cid]
        return float(m[0][f]) if m and m[0].get(f) is not None else float("nan")

    rows = [{"contrast_id": cid, "tested": cid in tested_ids, "label": describe(cid), "note": note(cid),
             "n_tested": count(cid, "n_tested"), "n_up": count(cid, "n_up"), "n_down": count(cid, "n_down")}
            for cid in all_ids]
    rows.sort(key=lambda r: (not r["tested"], all_ids.index(r["contrast_id"])))
    return pd.DataFrame(rows, columns=_CONTRAST_COLUMNS)


def _num(x):
    """A count as R's format(x, scientific = FALSE, trim = TRUE) writes it."""
    if x is None or (isinstance(x, float) and x != x):
        return "NA"
    return str(int(x)) if float(x).is_integer() else _format_number(float(x))


def _contrast_row(contrasts, cid):
    return contrasts[contrasts["contrast_id"] == cid].iloc[0]


def magic_contrast_line(contrasts, cid):
    """The line that opens the pane of a contrast."""
    r = _contrast_row(contrasts, cid)
    text = ("%s: %s up and %s down of %s genes tested." % (r["label"], _num(r["n_up"]), _num(r["n_down"]), _num(r["n_tested"]))
            if r["tested"] else r["label"])
    return tag("p", {"class": "magic-contrast-line", "data-magic-contrast": cid}, tag("strong", None, text))


def magic_untested(nb, contrasts, cid):
    """The pane of a contrast that was not tested: its line and the reason from the contrasts table."""
    r = _contrast_row(contrasts, cid)
    note = "" if r["note"] is None or (isinstance(r["note"], float) and r["note"] != r["note"]) else r["note"]
    return tag("div", {"class": "magic-untested"}, magic_contrast_line(contrasts, cid),
               tag("p", None, magic_fill(nb.conv["text"]["contrast_not_tested"], {"note": note})))


def magic_contrast_tabs(nb, contrasts, pane):
    """A navigation over every contrast of the run: pane(cid) gives the pane of a tested contrast;
    a contrast that was not tested keeps its entry, muted, with the reason."""
    if not len(contrasts):
        return None
    ids = list(contrasts["contrast_id"])
    tested = dict(zip(ids, contrasts["tested"]))
    panes = {cid: (pane(cid) if tested[cid] else magic_untested(nb, contrasts, cid)) for cid in ids}
    labels = [cid if tested[cid] else magic_fill(nb.conv["text"]["contrast_not_tested_label"], {"contrast": cid})[0] for cid in ids]
    return magic_tabs(panes, labels=labels, nav="contrast", conv=nb.conv, muted=[c for c in ids if not tested[c]],
                      label=nb.conv["text"]["navigation_label"]["contrast"])


# --------------------------------------------------------------------------------------------
# Text blocks
# --------------------------------------------------------------------------------------------

MAGIC_PLACEHOLDER_RE = re.compile(r"\{[^{}]*\}")


def _as_character(v):
    """A value as R's as.character writes it."""
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, float) and v.is_integer() and abs(v) < 1e15:
        return str(int(v))
    return str(v)


def _missing(v):
    if v is None:
        return True
    if isinstance(v, (list, tuple)):
        return len(v) != 1 or _missing(v[0])
    return isinstance(v, float) and v != v


def magic_fill(block, values):
    """Each paragraph of a text block with its {placeholders} filled; an unknown placeholder fails,
    a value that is not recorded reads "(not recorded)"."""
    out = []
    for par in _as_list(block):
        for k in dict.fromkeys(MAGIC_PLACEHOLDER_RE.findall(par)):
            name = k[1:-1]
            if name not in values:
                magic_fail("text uses the unknown placeholder ", k)
            v = values[name]
            v = "(not recorded)" if _missing(v) else _as_character(v[0] if isinstance(v, (list, tuple)) else v)
            par = par.replace(k, v)
        out.append(par)
    return out


def _format_number(x):
    """A number as R's format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE) writes it
    (seven significant digits, never in exponent form)."""
    import numpy as np
    s = np.format_float_positional(x, precision=7, unique=False, fractional=False, trim="-")
    return s


def magic_fmt(x):
    if isinstance(x, bool):
        return None
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float) and x == x and abs(x) != float("inf"):
        return str(int(x)) if x.is_integer() else _format_number(x)
    if isinstance(x, str) and x:
        return x
    return None


def magic_text_values(nb):
    """The values text blocks may name, from the manifests of the bundles this page reads."""
    def par(k, p):
        b = nb.bundles.get(k)
        return None if b is None or not isinstance(b.manifest.get("params"), dict) else b.manifest["params"].get(p)
    alpha, lfc = magic_run_value(nb, "alpha"), magic_run_value(nb, "lfc_threshold")
    batch_col, input_type = magic_run_value(nb, "batch_col"), magic_run_value(nb, "input_type")
    de = nb.bundles.get("deseq2")
    mets = (de.manifest.get("metrics") or {}).get("contrasts") if de is not None else None
    n_tested = mets[0].get("n_tested") if mets else None
    dbs = par("pathway", "dbs")
    base = {
        "alpha": magic_fmt(alpha), "lfc": magic_fmt(lfc), "batch_col": magic_fmt(batch_col),
        "shrink": magic_fmt(magic_run_value(nb, "shrink")),
        "min_count": magic_fmt(magic_run_value(nb, "min_count")), "min_samples": magic_fmt(magic_run_value(nb, "min_samples")),
        "n_tested": magic_fmt(n_tested), "pca_genes": magic_fmt(nb.conv["module_constants"].get("pca_top_genes")),
        "top_n": magic_fmt(par("de_plots", "top_n")),
        "heat_values": "batch-corrected VST" if de is not None and magic_artifacts(de, "vst_batch_corrected") else "VST",
        "ora_min_degs": magic_fmt(par("pathway", "ora_min_degs")),
        "dbs": dbs.replace(",", ", ") if isinstance(dbs, str) else None,
        "msigdb_release": magic_fmt(par("pathway", "msigdb_release")),
        "min_size": magic_fmt(par("pathway", "min_size")), "max_size": magic_fmt(par("pathway", "max_size")),
        "gsva_method": magic_fmt(par("gsva", "method")),
        "gsva_min_size": magic_fmt(par("gsva", "min_size")), "gsva_max_size": magic_fmt(par("gsva", "max_size")),
        "wgcna_genes": magic_fmt(par("wgcna", "top_var_genes")), "wgcna_min_samples": magic_fmt(par("wgcna", "min_samples")),
        "string_top_n": magic_fmt(par("string_ppi", "top_n")), "string_score": magic_fmt(par("string_ppi", "score")),
        "string_version": magic_fmt(par("string_ppi", "string_version")),
        "analysis_id": nb.analysis_id}
    cl = nb.conv["text"]["clause"]

    def clause(name):
        return magic_fill(cl[name], base)[0]
    ora_min = par("pathway", "ora_min_degs")
    num = (int, float)
    return dict(base, **{
        "lfc_clause": clause("lfc") if isinstance(lfc, num) and not isinstance(lfc, bool) and lfc > 0 else "",
        "quant_sentence": clause("quant_txi") if input_type == "txi" else "",
        "norm_clause": clause("norm_txi") if input_type == "txi" else clause("norm_counts"),
        "batch_name": clause("batch_named") if magic_fmt(batch_col) is not None else clause("batch_unnamed"),
        "batch_clause": clause("batch_design") if magic_fmt(batch_col) is not None else "",
        "ora_clause": clause("ora_min") if isinstance(ora_min, num) and not isinstance(ora_min, bool) and ora_min > 0 else ""})


def magic_check_text(TEXT, values):
    """Every placeholder of every block must be known before anything is drawn."""
    for block in TEXT.values():
        magic_fill(block, values)
    return True


def magic_text(TEXT, name, values):
    """One text block of the page, with the hook data-magic-text="<name>"."""
    return tag("div", {"class": "magic-text", "data-magic-text": name}, [tag("p", None, t) for t in magic_fill(TEXT[name], values)])


# --------------------------------------------------------------------------------------------
# Boxes and notes
# --------------------------------------------------------------------------------------------

def magic_callout(code, title, paragraphs, type="warning"):
    return tag("div", {"class": "callout callout-style-default callout-%s callout-titled" % type, "data-magic-warning": code},
               tag("div", {"class": "callout-header d-flex align-content-center"},
                   tag("div", {"class": "callout-icon-container"}, tag("i", {"class": "callout-icon"})),
                   tag("div", {"class": "callout-title-container flex-fill"}, title)),
               tag("div", {"class": "callout-body-container callout-body"}, [tag("p", None, p) for p in paragraphs if p]))


def _warnings_of(m):
    return [w for w in (m.get("warnings") or []) if isinstance(w, str)]


def magic_deseq2_warnings(nb, codes=None):
    """The warning boxes of the DESeq2 manifest, in the order of the conventions file; codes
    limits them to the ones a page shows."""
    b = magic_bundle(nb, "deseq2")
    if b is None:
        return None
    w = _warnings_of(b.manifest)
    code_of = [re.sub(r":.*$", "", x) for x in w]
    detail_of = [re.sub(r"^[^:]*:", "", x) if ":" in x else None for x in w]
    defs = nb.conv["text"]["deseq2_warnings"]
    no_contrast_tested = b.status == "empty" and b.manifest.get("status_reason") == "no_contrasts_testable"
    first_skip = next((c for c in ("contrast_skipped_low_replicates", "contrast_skipped_unfittable_design") if c in code_of), None)
    boxes = []
    for code, d in defs.items():
        if code not in code_of or (codes is not None and code not in codes):
            continue
        details = [x for c, x in zip(code_of, detail_of) if c == code and x is not None]
        if code == "samples_missing_from_matrix":
            rf = magic_artifact_file(b, "samples_removed")
            ids = [] if rf is None else [str(s) for s in magic_read_tsv(rf)["sample"]]
        else:
            ids = details
        n = details[0] if code == "samples_missing_from_matrix" and details and re.match(r"^[0-9]+$", details[0]) else len(ids)
        paras = magic_fill(d["paragraphs"], {"n": n, "ids": (" " + ", ".join(ids) + ".") if ids else ""})
        if no_contrast_tested and code == first_skip:
            paras = _as_list(nb.conv["text"]["no_contrast_tested"]) + paras
        boxes.append(magic_callout(code, d["title"], paras))
    return TagList(*boxes) if boxes else None


def magic_id_list(ids, conv):
    """IDs as one text, at most tables.list_items of them and then how many more there are."""
    ids, limit = [str(i) for i in ids], conv["tables"]["list_items"]
    text = ", ".join(ids[:limit])
    return text if len(ids) <= limit else magic_fill(conv["text"]["list_more"], {"ids": text, "n": len(ids) - limit})[0]


def magic_step_reason(code, conv):
    """A reason code of a step in words, or the code itself where the conventions file has none."""
    if _missing(code):
        return ""
    code = str(code)
    return conv["text"]["step_reason"].get(code) or conv["text"]["status_reason"].get(code) or code.replace("_", " ")


def magic_warning_boxes(nb, key, defs, values=None, types=("warning", "note"), leave_out=()):
    """The boxes of a module whose warnings name their sample or capture (<code>:<where>[:<detail>]),
    one box per entry of `defs` (a block of the conventions file: type, codes, title, paragraphs, optionally
    name_code and name_detail) that has a warning, in the order of the block, without the entries
    named in `leave_out`. Every warning, with or without a box, is in the list of
    magic_module_warnings()."""
    b = nb.bundles.get(key)
    found = {}
    for w in [] if b is None else _warnings_of(b.manifest):
        code, _, rest = w.partition(":")
        where, _, detail = rest.partition(":")
        found.setdefault(code, []).append((where, detail))
    boxes = []
    for name, d in defs.items():
        hits = [(code, where, detail) for code in d["codes"] for where, detail in found.get(code, [])]
        if not hits or d["type"] not in types or name in leave_out:
            continue
        said = {}
        for code, where, detail in hits:
            # an entry with name_code: true says after the name which of its codes it is
            # and one with name_detail: false keeps back what its text says already
            what = (detail if d.get("name_detail", True) else "") or (code if d.get("name_code") else "")
            said.setdefault(where, []).append(magic_step_reason(what, nb.conv))
        ids = [where + (" (%s)" % ", ".join(t for t in dict.fromkeys(texts) if t) if any(texts) else "") for where, texts in said.items()]
        boxes.append(magic_callout(name, d["title"], magic_fill(d["paragraphs"], dict(values or {}, n=len(ids), ids=magic_id_list(ids, nb.conv))), type=d["type"]))
    return TagList(*boxes) if boxes else None


def magic_none_left(nb):
    """The box of a run in which the cell QC dropped every sample, else None."""
    b = nb.bundles.get("qc_doublets")
    if b is None or b.status != "skipped" or b.manifest.get("status_reason") != "too_few_cells":
        return None
    d = nb.conv["text"]["no_sample_left"]
    return magic_callout("no_sample_left", d["title"], magic_fill(d["paragraphs"], {"n": (b.manifest.get("metrics") or {}).get("n_samples")}))


def magic_module_note(nb, key):
    """What the table of modules says beside the status of a module: the words of the conventions file for
    this module and reason (module_note), else the status and the reason."""
    m, text = nb.bundles[key].manifest, nb.conv["text"]
    own = (text.get("module_note") or {}).get(key, {}).get(m.get("status_reason"))
    reason = magic_reason(m, nb.conv)
    return own or text["status_word"][m["status"]] + (": " + reason if reason else "")


def magic_status_icon(status, conv):
    glyph = {"ok": "\u2713", "empty": "\u26a0", "failed": "\u2717"}.get(status, "\u2013")
    return tag("span", None, tag("span", {"class": "magic-status-icon magic-status-%s" % status, "aria-hidden": "true"}, glyph),
               tag("span", {"class": "visually-hidden"}, conv["text"]["status_word"].get(status)))


def magic_reason(m, conv):
    r = m.get("status_reason")
    if not isinstance(r, str) or not r:
        return ""
    return conv["text"]["status_reason"].get(r, r)


def magic_status_note(nb, key):
    """The note of a module whose bundle did not complete with results (None when its status is ok)."""
    b = nb.bundles.get(key)
    conv = nb.conv
    status = "absent" if b is None else b.status
    if status == "ok":
        return None
    reason = "" if b is None else magic_reason(b.manifest, conv)
    txt = magic_fill(conv["text"]["section_status"], {"module": conv["text"]["module_label"].get(key),
                                                      "status": conv["text"]["status_word"].get(status),
                                                      "reason": " (%s)" % reason if reason else ""})
    return tag("p", {"class": "magic-section-note", "data-magic-module": key, "data-magic-status": status},
               magic_status_icon(status, conv), " ", tag("em", None, txt))


def magic_module_warnings(nb, key):
    """The warnings a module recorded in its manifest, folded."""
    b = nb.bundles.get(key)
    w = [] if b is None else _warnings_of(b.manifest)
    if not w:
        return None
    return tag("details", {"class": "magic-details", "data-magic-module-warnings": key},
               tag("summary", None, "%s (%d)" % (nb.conv["text"]["module_warnings"], len(w))),
               tag("ul", {"class": "magic-warnings"}, [tag("li", None, x) for x in w]))


# --------------------------------------------------------------------------------------------
# Navigation
# --------------------------------------------------------------------------------------------

_nav_ids = {"n": 0}


def magic_tabs(panes, labels=None, nav=None, conv=None, muted=(), label=None, sub=False):
    """Entries over panes (a dict of key -> content): pills, or the smaller bar of a choice inside
    a pane with sub=True. The page script turns a navigation with more entries than
    navigation.dropdown_above into a dropdown labelled `label`. In a live kernel the panes are
    shown one under the other, each under its entry's text."""
    keys = list(panes)
    labels = keys if labels is None else list(labels)
    if not magic_in_report():
        return TagList(*[tag("div", {"class": "magic-pane"}, tag("h4", None, labels[i]), panes[k]) for i, k in enumerate(keys)])
    _nav_ids["n"] += 1
    base = "magic-nav-%02d" % _nav_ids["n"]
    pane_id = ["%s-%02d" % (base, i + 1) for i in range(len(keys))]
    links = [tag("li", {"class": "nav-item", "role": "presentation"},
                 tag("a", {"class": " ".join(["nav-link"] + (["active"] if i == 0 else []) + (["magic-nav-muted"] if k in muted else [])),
                           "id": pane_id[i] + "-tab", "href": "#" + pane_id[i], "data-bs-toggle": "tab", "role": "tab",
                           "aria-controls": pane_id[i], "aria-selected": "true" if i == 0 else "false", "data-magic-key": k},
                     labels[i])) for i, k in enumerate(keys)]
    bodies = [tag("div", {"class": "tab-pane fade show active" if i == 0 else "tab-pane fade", "id": pane_id[i], "role": "tabpanel",
                          "aria-labelledby": pane_id[i] + "-tab"}, panes[k]) for i, k in enumerate(keys)]
    return tag("div", {"class": "magic-tabs magic-subtabs" if sub else "magic-tabs", "data-magic-nav": nav,
                       "data-magic-dropdown-above": conv["navigation"]["dropdown_above"], "data-magic-nav-label": label},
               tag("ul", {"class": "nav nav-pills magic-nav", "role": "tablist"}, links),
               tag("div", {"class": "tab-content magic-tab-content"}, bodies))


# --------------------------------------------------------------------------------------------
# Headline numbers
# --------------------------------------------------------------------------------------------

def magic_numbers(items):
    """Headline numbers side by side: items of (key, label, text, note), note None where there is none.
    Each has the hook data-magic-number="<key>"; the texts are paragraphs, which the page theme gives a
    readable color in the dark scheme."""
    # styled here and not by the page theme, so that a live session shows them side by side too
    return tag("div", {"class": "magic-numbers", "style": "display: flex; flex-wrap: wrap; gap: 0.5em; margin: 1.5em 0"}, [
        tag("div", {"style": "flex: 1 1 8.5em; border: 1px solid rgba(127, 127, 127, 0.45); border-radius: 6px; padding: 0.5em 1em", "data-magic-number": key},
            tag("p", {"style": "margin: 0; font-size: 0.875em"}, label),
            tag("p", {"style": "margin: 0; font-size: 1.6em; font-weight: 700; line-height: 1.25", "data-magic-value": key}, text),
            tag("p", {"style": "margin: 0; font-size: 0.875em; opacity: 0.85"}, note) if note else None)
        for key, label, text, note in items])


# --------------------------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------------------------

# How a table fits the page, as in magic_notebook.R: a column of strings longer than
# MAGIC_WRAP_ABOVE characters wraps and may break after / . _ and , ; it keeps a width of half an
# em per character of its longest value, up to MAGIC_WRAP_MAX_EM (a table without numbers) or
# MAGIC_WRAP_MAX_EM_NUMBERS (a table with numbers). Column names break after the same characters.
# Search and sorting use the text as it is.
MAGIC_WRAP_ABOVE = 20
MAGIC_WRAP_MAX_EM = 8
MAGIC_WRAP_MAX_EM_NUMBERS = 12
MAGIC_BREAK_AFTER = re.compile(r"([/._,])")


def magic_breakable(x):
    """A text as escaped HTML with a break opportunity after each of the characters above."""
    return "<wbr>".join(_html.escape(part, quote=False) for part in MAGIC_BREAK_AFTER.sub("\\1\n", str(x)).split("\n"))


def _signif(v, digits):
    return v if pd.isna(v) else float("%.*g" % (digits, v))


def _short_number(v, digits):
    if pd.isna(v):
        return ""
    v = float(v) if float(v).is_integer() else _signif(float(v), digits)
    return str(int(v)) if v.is_integer() and abs(v) < 1e15 else str(v)


def _is_number_column(s):
    return pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s)


def magic_table(df, conv, id=None, title=None, caption=None, file=None, total=None, max_rows=None, decorate=None):
    """A searchable table of at most max_rows rows, with a note on how many rows the file holds.
    decorate(options, shown) may return changed itables options."""
    max_rows = conv["tables"]["max_rows"] if max_rows is None else max_rows
    total = len(df) if total is None else total
    shown = df.head(max_rows).copy()
    shown.columns = [str(c) for c in shown.columns]
    digits = conv["tables"]["signif_digits"]
    has_numbers = any(_is_number_column(shown[c]) for c in shown.columns)
    max_em = MAGIC_WRAP_MAX_EM_NUMBERS if has_numbers else MAGIC_WRAP_MAX_EM
    numeric_text = []
    for i, c in enumerate(shown.columns):
        s = shown[c]
        if _is_number_column(s):
            if pd.api.types.is_float_dtype(s):
                # each number as short as it is (1.1e-14, 0.5, 3), a missing one an empty cell; the
                # column still sorts and aligns as numbers
                shown[c] = pd.Series([_short_number(v, digits) for v in s], index=s.index, dtype=object)
                numeric_text.append(i)
            continue
        # a plain list column: pandas' string type would turn None back into NaN
        text = pd.Series([None if pd.isna(v) else str(v) for v in s], index=s.index, dtype=object)
        longest = max((len(v) for v in text if v is not None), default=0)
        if longest > MAGIC_WRAP_ABOVE:
            em = min(-(-longest // 2), max_em)
            shown[c] = text.map(lambda v: "" if v is None else
                                '<div style="white-space: normal; min-width: %sem">%s</div>' % (em, magic_breakable(v)))
        else:
            shown[c] = text.map(lambda v: "" if v is None else _html.escape(v, quote=False))
    shown.columns = [magic_breakable(c) for c in shown.columns]
    # autoWidth stays on: with it the library measures a table again when the pane it is in is shown
    options = {"classes": "compact stripe hover" + (" nowrap" if has_numbers else ""), "pageLength": conv["tables"]["page_length"],
               "scrollX": True, "showIndex": False, "allow_html": True, "style": "width:100%"}
    if numeric_text:
        options["columnDefs"] = [{"targets": numeric_text, "className": "dt-right"}]
    if decorate is not None:
        options = decorate(options, shown)
    widget = Raw(itables.to_html_datatable(shown, connected=False, **options))
    count = _num
    if file is None:
        note = magic_fill(conv["text"]["table_rows"], {"n": count(total)})
    elif total > len(shown):
        note = magic_fill(conv["text"]["table_rows_shown"], {"shown": count(len(shown)), "n": count(total), "file": file})
    else:
        note = magic_fill(conv["text"]["table_rows_file"], {"n": count(total), "file": file})
    return tag("div", {"class": "magic-artifact", "data-magic-artifact": id},
               tag("p", {"class": "magic-artifact-title"}, tag("strong", None, title)) if title is not None else None,
               tag("p", {"class": "magic-caption"}, caption) if caption else None,
               widget, tag("p", {"class": "magic-caption"}, note))


def magic_rename_columns(df, names, values=None):
    """The columns of a table named in `names` (column: heading), in that order and under their
    headings; a heading may hold placeholders, filled from `values`."""
    filled = {c: magic_fill(heading, values or {})[0] for c, heading in names.items() if c in df.columns}
    return df[list(filled)].rename(columns=filled)


def magic_wrapped_header(options, shown):
    """decorate for magic_table(): the names of the columns may break between words, which keeps a table of
    many short columns within the page."""
    return dict(options, classes=options["classes"].replace(" nowrap", ""))


def magic_caption(conv, a):
    """The caption of an artifact: the one of the conventions file for its kind (captions.figures for a
    plot, captions.tables for a table), else the one of the manifest."""
    own = ((conv.get("captions") or {}).get("figures" if a.get("type") == "plot" else "tables") or {}).get(a.get("kind"))
    return own or a.get("caption")


def magic_artifact_table(b, a, conv, max_rows=None, transform=None, decorate=None):
    """A table artifact of a bundle, read whole (the note counts every row) and shown up to max_rows."""
    df = magic_read_tsv(magic_file(b, a))
    if df.shape[1] > conv["tables"]["max_cols"]:
        return magic_listed(b, [a], conv)
    total = len(df)
    if transform is not None:
        df = transform(df)
    return magic_table(df, conv, id=a.get("id"), title=a.get("title"), caption=magic_caption(conv, a), file=a.get("path"), total=total,
                       max_rows=max_rows, decorate=decorate)


def magic_listed(b, arts, conv):
    """Files that are listed rather than embedded (tables too wide to show)."""
    return tag("div", {"class": "magic-listed"}, tag("p", None, tag("strong", None, conv["text"]["files_not_embedded"])),
               tag("ul", None, [tag("li", None, tag("strong", None, a.get("title")),
                                    " (%s, %s): %s File: " % (a.get("type"), a.get("format"), a.get("caption")),
                                    tag("code", None, a.get("path")), ".") for a in arts]))


def magic_short_gene_lists(df, conv, columns=("leading_edge", "genes")):
    """Gene lists of an enrichment table cut to conventions tables.gene_list_items genes, with the count."""
    n = conv["tables"]["gene_list_items"]
    df = df.copy()
    for col in [c for c in columns if c in df.columns]:
        def cut(v):
            g = [] if pd.isna(v) or str(v) == "" else str(v).split(",")
            return (magic_fill(conv["text"]["gene_list_cut"], {"genes": ",".join(g[:n]), "n": len(g)})[0]
                    if len(g) > n else ",".join(g))
        df[col] = df[col].map(cut)
    return df


def magic_files(nb, keys, sections=None, intro=None, headings=None):
    """Every file the bundles `keys` list, optionally limited to some manifest sections, under the
    introduction `intro` (by default the one for one result folder or for several); headings
    (column: heading) renames the columns."""
    keys = _as_list(keys)
    rows = []
    for k in keys:
        b = nb.bundles.get(k)
        if b is None:
            continue
        for a in b.artifacts:
            if sections is not None and a.get("section") not in sections:
                continue
            rows.append({"folder": b.folder, "path": a.get("path"), "title": a.get("title"), "kind": a.get("kind"),
                         "contrast": a.get("contrast_id") or "", "format": a.get("format")})
    folders = [nb.bundles[k].folder for k in keys if nb.bundles.get(k) is not None]
    if not rows:
        return tag("p", {"class": "magic-caption", "data-magic-files": " ".join(keys)},
                   magic_fill(nb.conv["text"]["files_none"], {"folder": ", ".join(folders)}))
    df = pd.DataFrame(rows, columns=["folder", "path", "title", "kind", "contrast", "format"])
    uniq = list(dict.fromkeys(df["folder"]))
    if intro is None:
        intro = nb.conv["text"]["files_intro_several"] if len(uniq) > 1 else nb.conv["text"]["files_intro"]
    return tag("div", {"class": "magic-files", "data-magic-files": " ".join(keys)},
               tag("p", {"class": "magic-caption"}, magic_fill(intro, {"folder": ", ".join(uniq)})),
               magic_table(df.rename(columns=headings or {}), nb.conv, max_rows=len(df)))


# --------------------------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------------------------

def magic_png(draw, width, height, alt, conv):
    """A static figure drawn now (a matplotlib figure, or a function that draws on a new current
    figure) as an embedded PNG on white, so it can sit inside a pane or a details element."""
    import matplotlib
    import matplotlib.pyplot as plt
    if isinstance(draw, matplotlib.figure.Figure):
        fig = draw
        fig.set_size_inches(width, height)
    else:
        fig = plt.figure(figsize=(width, height))
        draw()
    buf = io.BytesIO()
    try:
        fig.savefig(buf, format="png", dpi=conv["figures"]["dpi"], facecolor="white")
    finally:
        plt.close(fig)
    src = "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")
    return tag("div", {"class": "magic-figure-card"}, tag("img", {"src": src, "alt": alt}))


def magic_figure(id=None, interactive=None, static=None, title=None, caption=None, static_label=None):
    """A figure block: an interactive figure (a plotly figure) with its static version folded
    under it, or a static one."""
    return tag("div", {"class": "magic-artifact", "data-magic-figure": id},
               tag("p", {"class": "magic-artifact-title"}, tag("strong", None, title)) if title is not None else None,
               tag("div", {"class": "magic-interactive", "data-magic-interactive-plot": id}, _figure_html(interactive))
               if interactive is not None else None,
               static if interactive is None else None,
               tag("p", {"class": "magic-caption"}, caption) if caption else None,
               tag("details", {"class": "magic-details magic-static-twin"}, tag("summary", None, static_label), static)
               if interactive is not None and static is not None else None)


def magic_drawn_figure(figure, alt, conv):
    """A Matplotlib figure of an analysis module's figure code as magic_png() shows it, in the size its
    function gave it, but not lower than figures.min_height, and at the resolution of the module's
    own files."""
    width, height = figure.get_size_inches()
    height = max(height, conv["figures"]["min_height"])
    settings = dict(conv, figures=dict(conv["figures"], dpi=conv["figures"]["static_dpi"]))
    return magic_png(figure, width, height, alt, settings)


def magic_page_figure(fig, conv):
    """A plotly figure of aggregates as the pages show it: at least figures.min_interactive_height high,
    the font of the page, a grid that can be seen in the light and in the dark scheme on every axis
    (the page script recolours the first pair only), bars that start at 0 also when all are empty,
    the legend above the plot in the order of the traces, and of the tool bar, which would lie over
    legend and titles, the image export alone."""
    faint = "rgba(127,127,127,0.25)"
    fig.update_xaxes(gridcolor=faint, zerolinecolor=faint, rangemode="tozero")
    fig.update_yaxes(gridcolor=faint, zerolinecolor=faint)
    fig.update_layout(height=max(fig.layout.height or 0, conv["figures"]["min_interactive_height"]))
    fig.update_layout(font_family=conv["figures"]["font_family"], legend={"traceorder": "normal", "y": 1.02, "yanchor": "bottom"}, modebar={
        "remove": ["zoom", "pan", "select", "lasso", "zoomin", "zoomout", "autoscale", "resetscale"], "bgcolor": "rgba(0,0,0,0)", "color": "#808080"})
    return fig


def magic_module_figure(nb, arts, figure, id=None):
    """A static figure drawn on the page from the bundle's tables, set like the module's own
    rendering of it: the title and caption of the module's PNG artifact (one of `arts`) and the
    path of its PDF."""
    png = [a for a in arts if a.get("format") == "png"]
    pdf = [a for a in arts if a.get("format") == "pdf"]
    caption = magic_caption(nb.conv, png[0]) if png else None
    return tag("div", {"class": "magic-artifact", "data-magic-figure": png[0].get("id") if id is None and png else id},
               tag("p", {"class": "magic-artifact-title"}, tag("strong", None, png[0].get("title"))) if png else None,
               figure,
               tag("p", {"class": "magic-caption"}, caption) if isinstance(caption, str) and caption else None,
               tag("p", {"class": "magic-caption"}, magic_fill(nb.conv["text"]["pdf_version"], {"file": pdf[0].get("path")})) if pdf else None)


# --------------------------------------------------------------------------------------------
# Methods draft
# --------------------------------------------------------------------------------------------

def _is(column, word):
    """Rows of a true/false column of a table that hold `word` ("true" or "false"); a missing value is neither."""
    return column.map(lambda v: "" if pd.isna(v) else str(v).lower()) == word


def magic_chemistry_labels(captures, conv):
    """The chemistries of the captures in words (chemistry_label of the conventions file), each once, in
    the order of the table. Of the value given and the value found, the more specific one is named: the
    value given may name the version, the one found is the general one."""
    labels = conv["text"]["chemistry_label"]

    def label(row):
        given, found = (row[c] if isinstance(row[c], str) else "" for c in ("chemistry_declared", "chemistry_detected"))
        names = (given, found) if given.startswith(found) else (found, given)
        return next((labels[c] for c in names if c in labels), labels["not_recorded"])

    return ", ".join(dict.fromkeys(label(row) for _, row in captures.iterrows()))


def magic_methods_draft(nb):
    """What the run did up to the retained cells, for a manuscript: the paragraph
    page_text.summary.methods_draft of the conventions file, filled from the qc_doublets bundle and the
    pipeline version in the params file. The clauses (methods_clause) say what happened, not what
    was asked for: where the counts come from, the captures the ambient step reached or why it did not,
    the callers that gave calls."""
    text, T = nb.conv["text"], nb.conv["text"]["methods_clause"]
    b = magic_bundle(nb, "qc_doublets")
    samples, captures, ambient, doublets = (magic_artifact_data(b, k) for k in ("samples", "captures", "ambient", "doublets"))
    total = len(captures)

    def say(name, **values):
        return magic_fill(T[name], values)[0]

    def listed(items):
        items = list(dict.fromkeys(items))
        return say("list_and", first=", ".join(items[:-1]), last=items[-1]) if len(items) > 1 else "".join(items)

    def parts(words):
        """The words of each capture as a list, with the number of captures where they differ."""
        counts = words.value_counts(sort=False)
        return listed(w + ("" if n == total else say("in_some", n=int(n), total=total)) for w, n in counts.items())

    sources = set(captures["source"])
    quantification = say("reads" if sources <= {"cellranger", "starsolo"} else "matrices", captures=say("captures_one") if total == 1 else say("captures_many", n=total),
                         chemistry=magic_chemistry_labels(captures, nb.conv),
                         source=listed(text["source_label"].get(s, s) for s in captures["source"]))

    done = _is(ambient["skipped"], "false")
    reasons = "; ".join(dict.fromkeys(T["ambient_not_recorded"] if _missing(r) else magic_step_reason(r, nb.conv) for r in ambient.loc[~done, "skip_reason"]))
    if done.any():
        removal = say("ambient_removed", parts=parts(ambient.loc[done, "method"].map(lambda m: text["method_label"].get(m, m))))
        removal += "" if done.all() else " " + say("ambient_rest", n=int((~done).sum()), total=total, reason=reasons)
    else:
        removal = say("ambient_none", reason=reasons)

    ran = doublets[_is(doublets["ran"], "true") & (doublets["caller"] != "consensus")]
    by_capture = [[magic_step_reason(c, nb.conv) for c in own["caller"]] for _, own in ran.groupby("capture_id", sort=False)]
    enough = pd.Series([listed(callers) for callers in by_capture if len(callers) > 1], dtype=object)
    action = say(str(magic_run_value(nb, "doublet_action")))
    if not len(enough):
        action = say("not_called")
    elif len(enough) < total:
        action = say("some_not_called", action=action, n=total - len(enough), total=total)

    kept = samples[samples["status"] == "ok"]
    return magic_fill(text["page_text"]["summary"]["methods_draft"], {
        "pipeline_version": nb.params.get("pipeline_version"), "assay_type": text["value_label"].get(magic_run_value(nb, "assay_type")),
        "organism": ", ".join(dict.fromkeys(text["value_label"].get(s, s) for s in captures["species"].dropna())) or None,
        "quantification_clause": quantification, "ambient_clause": removal, "nmads": magic_fmt(magic_run_value(nb, "qc_nmads")),
        "doublet_callers": parts(enough) if len(enough) else say("no_callers"), "doublet_action_clause": action,
        "min_cells_per_sample": magic_fmt(magic_run_value(nb, "min_cells_per_sample")), "samples_kept": f"{len(kept):,}", "samples_total": f"{len(samples):,}",
        "cells_kept": f"{int(kept['cells_kept'].sum()):,}"})[0]


def magic_copy_block(text, name):
    """A text to take away, wrapped, with the page's own copy button (Quarto adds it to a code block)."""
    return tag("div", {"class": "sourceCode magic-copy", "data-magic-text": name},
               tag("pre", {"class": "sourceCode text code-overflow-wrap code-with-copy"}, tag("code", {"class": "sourceCode text"}, text)))


def magic_footer(nb):
    return tag("p", {"class": "magic-footer-text", "data-magic-text": "footer"},
               magic_fill(nb.conv["text"]["footer"], {"analysis_id": nb.analysis_id}))


# --------------------------------------------------------------------------------------------
# Bundle groups
# --------------------------------------------------------------------------------------------

MAGIC_BUNDLE_NAME_RE = re.compile(r"^(.+)[.]([a-z][a-z0-9_]{0,63})$")


class Member(types.SimpleNamespace):
    """One cell type or subset of a group: id, prefix (<analysis_id>__<id>), label and its
    bundles by module key."""


def _group_bundle(nb, group, key, d):
    """One bundle of a group, checked like the bundles of magic_open: a folder
    <prefix>.<module_key> listed under its module key, with a manifest naming that module and
    the prefix as analysis; the prefix is <analysis_id>__<member>."""
    d = str(d)
    name = os.path.basename(d.rstrip("/"))
    where = "bundle group %s: " % group
    if not os.path.isdir(d):
        magic_fail(where, d, " is not a directory")
    m = MAGIC_BUNDLE_NAME_RE.match(name)
    if not m:
        magic_fail(where, name, " is not a bundle (a directory named <prefix>.<module_key>)")
    prefix, name_key = m.group(1), m.group(2)
    if name_key != key:
        magic_fail(where, name, " is listed under ", key, ", not under its module key ", name_key)
    mf = os.path.join(d, "manifest.json")
    if not os.path.exists(mf):
        magic_fail(where, "no manifest.json in ", d)
    man = _read_manifest(mf)
    if man.get("module") != key:
        magic_fail(where, "the manifest of ", name, " names module ", man.get("module"), ", not ", key)
    if man.get("analysis_id") != prefix:
        magic_fail(where, "the manifest of ", name, " names analysis ", man.get("analysis_id"), ", not ", prefix)
    head = nb.analysis_id + "__"
    if not prefix.startswith(head) or len(prefix) == len(head):
        magic_fail(where, name, " does not belong to analysis ", nb.analysis_id)
    bundle = Bundle(key=key, dir=d, folder=name, manifest=man, status=man.get("status"),
                    artifacts=man["artifacts"] if isinstance(man.get("artifacts"), list) else [])
    return prefix[len(head):], prefix, bundle


def magic_groups(nb):
    """The bundle groups of the params file ("bundle_groups": group, then module key, then
    paths): for each group the list of its members (cell types or subsets) in C-locale order,
    each with its bundles by module key. Each bundle is an object the per-bundle functions accept;
    magic_member_nb() gives a member a page object of its own."""
    out = {}
    for group, keys in (nb.params.get("bundle_groups") or {}).items():
        members = {}
        for key, paths in (keys or {}).items():
            for d in _as_list(paths):
                mid, prefix, b = _group_bundle(nb, group, key, d)
                m = members.setdefault(mid, Member(id=mid, prefix=prefix, label=mid, bundles={}))
                if key in m.bundles:
                    magic_fail("bundle group %s: two bundles are named %s" % (group, b.folder))
                m.bundles[key] = b
        out[group] = [members[k] for k in sorted(members)]
    return out


def magic_member_nb(nb, member):
    """A page object for one member of a group: the page's params and conventions, the member's
    bundles; every function that takes a page object works on it."""
    return Notebook(params=nb.params, conv=nb.conv, bundles=dict(member.bundles), analysis_id=nb.analysis_id, member=member)


def magic_group_contrasts(nb, members):
    """Every contrast of the members' deseq2 bundles, in the order of first appearance, with the
    first description found."""
    seen = {}
    for m in members:
        cs = magic_contrasts(magic_member_nb(nb, m))
        for cid, lab in zip(cs["contrast_id"], cs["label"]):
            if cid not in seen or (not seen[cid] and lab):
                seen[cid] = lab
    return pd.DataFrame({"contrast_id": list(seen), "label": list(seen.values())})


def magic_member_contrasts(nb, member, contrasts):
    """The contrasts of one member, one row for every contrast of the group in the group's order:
    a contrast the member has no result for is not tested, with the reason from the conventions
    file; a contrast its own table lists as not tested keeps its own reason."""
    own = magic_contrasts(magic_member_nb(nb, member))
    rows = []
    for cid, lab in zip(contrasts["contrast_id"], contrasts["label"]):
        r = own[own["contrast_id"] == cid]
        if len(r):
            rows.append(r.iloc[0].to_dict())
        else:
            rows.append({"contrast_id": cid, "tested": False, "label": lab,
                         "note": magic_fill(nb.conv["text"]["contrast_not_tested_member"], {"member": member.label})[0],
                         "n_tested": float("nan"), "n_up": float("nan"), "n_down": float("nan")})
    return pd.DataFrame(rows, columns=_CONTRAST_COLUMNS)


def magic_cell_type_tabs(nb, members, pane, labels=None):
    """A navigation over the members of a group (data-magic-nav="cell_type", carried to the other
    pages of the report): pane(member) gives the pane of each."""
    if not members:
        return None
    panes = {m.id: pane(m) for m in members}
    return magic_tabs(panes, labels=[m.label for m in members] if labels is None else labels, nav="cell_type", conv=nb.conv,
                      label=nb.conv["text"]["navigation_label"]["cell_type"])


def magic_cell_type_contrast_tabs(nb, members, pane):
    """Cell types, then contrasts: in the pane of each member a contrast navigation over every
    contrast of the group; pane(member, member_nb, cid) gives the pane of a tested contrast. A
    contrast the member was not tested for is a muted entry whose pane gives the reason; it
    never shows another member's or another contrast's result."""
    contrasts = magic_group_contrasts(nb, members)

    def member_pane(m):
        view = magic_member_nb(nb, m)
        return magic_contrast_tabs(view, magic_member_contrasts(nb, m, contrasts), lambda cid: pane(m, view, cid))
    return magic_cell_type_tabs(nb, members, member_pane)
