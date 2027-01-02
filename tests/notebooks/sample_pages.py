"""sample_pages.py <html.json> <bundle> <helper folder> <figure code> <out.json>: what each page of samples on the QC
page shows, written to <out.json> for the tests.

<html.json> is the frozen result of the page, <bundle> the qc_doublets bundle it was rendered from, <helper folder>
holds magic_notebook.py and magic_conventions.yml. Every block of a figure (data-magic-figure) whose kind is written in
pages gives an entry: `tabs`, the navigations around it with the entry it stands under and whether that entry and its pane
are linked; `title`; `pdfs`, every PDF its text names; and `samples`. For a static figure these are the names on the
figure that the figure code draws for a page of the bundle's samples, for the page whose picture, byte for byte, is the one
in the block (no name when there is none). For an interactive figure they are the names in its data. `faults` has what is
wrong with the page as a whole."""
import html.parser
import importlib.util
import json
import re
import sys

import anndata
import pandas as pd


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    loaded = importlib.util.module_from_spec(spec)
    sys.modules[name] = loaded
    spec.loader.exec_module(loaded)
    return loaded


class Node:
    def __init__(self, name, attrs, parent):
        self.name, self.attrs, self.parent, self.children = name, dict(attrs), parent, []

    def nodes(self):
        for child in self.children:
            if isinstance(child, Node):
                yield child
                yield from child.nodes()

    def text(self, scripts=False):
        return "".join(c if isinstance(c, str) else "" if c.name == "script" and not scripts else c.text(scripts) for c in self.children)

    def above(self):
        node = self.parent
        while node is not None:
            yield node
            node = node.parent

    def has(self, css):
        return css in (self.attrs.get("class") or "").split()


class Tree(html.parser.HTMLParser):
    EMPTY = {"img", "br", "hr", "input", "meta", "link", "wbr"}

    def __init__(self, text):
        super().__init__()
        self.root = self.at = Node("root", {}, None)
        self.feed(text)

    def handle_starttag(self, name, attrs):
        node = Node(name, attrs, self.at)
        self.at.children.append(node)
        if name not in self.EMPTY:
            self.at = node

    def handle_endtag(self, name):
        for node in [self.at, *self.at.above()]:
            if node.name == name:
                self.at = node.parent
                return

    def handle_data(self, text):
        self.at.children.append(text)


frozen, bundle, helper, figure_code, out = sys.argv[1:]
mn, plots = module("magic_notebook", f"{helper}/magic_notebook.py"), module("figure_code", figure_code)
with open(f"{helper}/magic_conventions.yml", encoding="utf-8") as handle:
    conv = mn.yaml.safe_load(handle)
with open(f"{bundle}/manifest.json", encoding="utf-8") as handle:
    manifest = json.load(handle)
files = {a["kind"]: f"{bundle}/{a['path']}" for a in manifest["artifacts"] if a["type"] != "plot"}
tables = {k: mn.magic_read_tsv(files[k]) for k in ("samples", "thresholds", "clusters")}
checkpoint = anndata.read_h5ad(files["checkpoint"])
cells, settings, seed = plots.cells_of(checkpoint.obs, checkpoint.obsm["X_umap"]), plots.plot_settings(conv), manifest["params"]["seed"]
pages = [list(names) for _, names in tables["samples"].dropna(subset=["panel_page"]).groupby("panel_page")["sample"]]
draw = {
    "metric_violins": lambda s: plots.metric_violins(cells, tables["thresholds"], settings, s),
    "counts_genes": lambda s: plots.counts_against_genes(cells, settings, s),
    "embedding_state": lambda s: plots.embedding_state(cells, settings, s),
    "embedding_clusters": lambda s: plots.embedding_clusters(cells, settings, seed, s),
    "clusters": lambda s: plots.clusters(tables["clusters"], settings, s),
    "doublet_scores": lambda s: plots.doublet_scores(cells, settings, s),
}


def names_on(kind, figure):
    if kind == "metric_violins":
        return [label.get_text() for label in figure.axes[-1].get_xticklabels()]
    return list(dict.fromkeys(ax.get_title(loc="left").split(":")[0] for ax in figure.axes if ax.axison))


# the picture of every page as the page embeds it: picture -> names on it
pictures = {}
for kind, function in draw.items():
    for names in pages if len(pages) > 1 else [None]:
        figure = function(names)
        shown = names_on(kind, figure)
        pictures[kind, re.search(r'src="([^"]+)"', mn.magic_drawn_figure(figure, "", conv).render()).group(1)] = shown

with open(frozen, encoding="utf-8") as handle:
    tree = Tree(json.load(handle)["result"]["markdown"]).root
every = list(tree.nodes())
ids = [n.attrs["id"] for n in every if n.attrs.get("id")]
link_of = {n.attrs["aria-controls"]: n for n in every if n.attrs.get("data-bs-toggle") == "tab"}
faults = [f"the element ID {i} is used twice" for i in sorted({i for i in ids if ids.count(i) > 1})]


def tabs_around(block):
    found = []
    for pane in [n for n in block.above() if n.has("tab-pane")]:
        link, nav = link_of[pane.attrs["id"]], next(n for n in pane.above() if n.attrs.get("data-magic-nav"))
        own = next(n for n in link.above() if n.attrs.get("data-magic-nav")) is nav and link.attrs["href"] == "#" + pane.attrs["id"]
        found.insert(0, {"nav": nav.attrs["data-magic-nav"], "key": link.attrs["data-magic-key"], "label": link.text(), "linked": own, "open": pane.has("active") and link.has("active")})
    return found


figures = []
for block in every:
    name = block.attrs.get("data-magic-figure") or ""
    kind = re.sub(r"^(qc_doublets|interactive)\.|(\.page\d+)?(\.png)?$", "", name)
    if kind not in draw:
        continue
    interactive = name.startswith("interactive.")
    if interactive:
        data = next(n for n in block.nodes() if n.attrs.get("data-magic-interactive-plot") == name).text(scripts=True)
        shown = sorted({s for s in tables["samples"]["sample"] if f'"{s}"' in data})
    else:
        images = [n.attrs["src"] for n in block.nodes() if n.name == "img"]
        shown = pictures.get((kind, images[0]), []) if len(images) == 1 else []
    figures.append({
        "id": name, "kind": kind, "interactive": interactive, "tabs": tabs_around(block), "samples": shown,
        "title": next(n for n in block.nodes() if n.has("magic-artifact-title")).text(), "pdfs": re.findall(r"plots/[\w.-]+\.pdf", block.text()),
        "inside": next((n.attrs["data-magic-figure"] for n in block.above() if n.attrs.get("data-magic-figure")), None),
    })
with open(out, "w", encoding="utf-8") as handle:
    json.dump({"figures": figures, "faults": faults, "text": [n.attrs["data-magic-text"] for n in every if n.attrs.get("data-magic-text")]}, handle)
