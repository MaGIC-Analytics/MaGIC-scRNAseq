"""compare_helpers.py <work dir>: the two helpers agree, from what their tests wrote to <work dir>/out/.

- the conventions file reads alike in PyYAML and R's yaml (every value, compared after both are
  brought to one form: a scalar as a one-element list, as R's JSON writer gives it);
- the group opener returns the same members, bundles and values for the stage_groups fixtures,
  and refuses each invalid entry with the same message;
- hook parity: each page element, written by both helpers for the same inputs, has the same
  markup once normalised: whitespace between elements, scripts, style sheets and comments are
  dropped, every table widget (DT in R, itables in Python) and every plotly widget becomes one
  <widget> element, and an embedded PNG keeps only its type. Elements, their order, their text,
  their classes and every attribute (data-magic-* hooks, IDs, ARIA) must be equal.

Standard library only. One PASS/FAIL line per comparison; exit status 0 when all pass.
"""
import json
import os
import sys
from html.parser import HTMLParser

OUT = os.path.join(os.path.abspath(sys.argv[1]), "out")
failures = []


def report(name, ok, detail=""):
    print("%s %s%s" % ("PASS" if ok else "FAIL", name, (": " + str(detail)) if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def load(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def one_form(x):
    if isinstance(x, dict):
        return {k: one_form(v) for k, v in x.items()}
    if isinstance(x, list):
        if all(not isinstance(v, (dict, list)) for v in x):
            return list(x)
        return [one_form(v) for v in x]
    return [x]


def first_difference(a, b, path=""):
    if type(a) is not type(b):
        return "%s: %r against %r" % (path or "/", a, b)
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                return "%s/%s present on one side only" % (path, k)
            d = first_difference(a[k], b[k], "%s/%s" % (path, k))
            if d:
                return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return "%s: %d against %d entries" % (path or "/", len(a), len(b))
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_difference(x, y, "%s[%d]" % (path, i))
            if d:
                return d
        return None
    return None if a == b else "%s: %r against %r" % (path or "/", a, b)


# --------------------------------------------------------------------------------------------
# Markup
# --------------------------------------------------------------------------------------------

VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "source", "track", "wbr"}
DROPPED = {"script", "style", "link", "noscript"}


class Tree(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.root = ["#root", {}, []]
        self.stack = [self.root]

    def handle_starttag(self, name, attrs):
        node = [name, dict(attrs), []]
        self.stack[-1][2].append(node)
        if name not in VOID:
            self.stack.append(node)

    def handle_startendtag(self, name, attrs):
        self.stack[-1][2].append([name, dict(attrs), []])

    def handle_endtag(self, name):
        for i in range(len(self.stack) - 1, 0, -1):
            if self.stack[i][0] == name:
                del self.stack[i:]
                return

    def handle_data(self, data):
        self.stack[-1][2].append(data)


def classes(node):
    return (node[1].get("class") or "").split()


def is_widget(node):
    if "html-widget" in classes(node):
        return True                                        # an htmlwidget of R (DT, plotly)
    if node[0] == "table" and (node[1].get("id") or "").startswith("itables_"):
        return True                                        # an itables table
    return node[0] == "div" and any(isinstance(c, list) and "plotly-graph-div" in classes(c) for c in node[2])  # a plotly figure


def is_dropped(node):
    return node[0] in DROPPED or (node[0] == "div" and (node[1].get("id") or "").startswith("itables_")
                                  and node[1]["id"].endswith("_fallback"))


def normalise(node):
    out = []
    for c in node[2]:
        if isinstance(c, str):
            text = " ".join(c.split())
            if text:
                if out and isinstance(out[-1], str):
                    out[-1] = out[-1] + " " + text
                else:
                    out.append(text)
            continue
        if is_dropped(c):
            continue
        if is_widget(c):
            out.append(["widget"])
            continue
        attrs = dict(c[1])
        if c[0] == "img" and (attrs.get("src") or "").startswith("data:"):
            attrs["src"] = attrs["src"].split(";")[0]
        if "class" in attrs:
            attrs["class"] = " ".join(attrs["class"].split())
        out.append([c[0], attrs] + normalise(c))
    return out


def markup(html):
    t = Tree()
    t.feed(html)
    t.close()
    return normalise(t.root)


def show(nodes, depth=0):
    lines = []
    for n in nodes:
        if isinstance(n, str):
            lines.append("  " * depth + repr(n))
        else:
            lines.append("  " * depth + "<%s %s>" % (n[0], " ".join('%s="%s"' % kv for kv in sorted(n[1].items())) if len(n) > 1 else ""))
            lines.extend(show(n[2:], depth + 1))
    return lines


def first_markup_difference(a, b):
    la, lb = show(a), show(b)
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return "line %d: R %s | Python %s" % (i + 1, x.strip(), y.strip())
    return None if len(la) == len(lb) else "R %d lines, Python %d lines" % (len(la), len(lb))


# --------------------------------------------------------------------------------------------

conv_r, conv_py = one_form(load("r_conventions.json")), one_form(load("python_conventions.json"))
report("conventions_read_alike_by_r_yaml_and_pyyaml", conv_r == conv_py, first_difference(conv_r, conv_py))

groups_r, groups_py = one_form(load("r_groups.json")), one_form(load("python_groups.json"))
report("group_opener_same_members_bundles_values", groups_r == groups_py, first_difference(groups_r, groups_py))

errors_r, errors_py = one_form(load("r_errors.json")), one_form(load("python_errors.json"))
report("group_opener_same_refusals", errors_r == errors_py, first_difference(errors_r, errors_py))

parity_r, parity_py = load("r_parity.json"), load("python_parity.json")
report("parity_same_elements_written", sorted(parity_r) == sorted(parity_py), sorted(set(parity_r) ^ set(parity_py)))
for name in sorted(set(parity_r) & set(parity_py)):
    a, b = markup(parity_r[name]), markup(parity_py[name])
    report("hook_parity_%s" % name, a == b and bool(a),
           first_markup_difference(a, b) or ("%d elements" % len(show(a))))

print("%d comparison(s) failed: %s" % (len(failures), ", ".join(failures)) if failures else "all comparisons passed")
sys.exit(1 if failures else 0)
