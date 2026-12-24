"""render_check.py <work dir>: the test notebooks rendered as the stage module renders them, inside
the magic-py-sc-core image with no network.

Three renders of fixtures/published_run/secondary/notebooks (display_test.qmd, text_first.qmd),
each in a fresh copy with a project file like the stage module's (execute: freeze: true,
plotly-connected: false) and HOME, TMPDIR and the XDG folders inside the copy:
  a, b    with magic_notebook.py as it is;
  nolive  with magic_notebook.py without its two live-kernel calls (the table library written
          first, the HTML renderer for plotly).
Checks: every render succeeds; the freeze entries of a and b are byte-identical (seeded element
IDs); those of nolive are byte-identical to a (the live-kernel code changes nothing in a
render); each freeze names plotly.js inline and no remote script other than the three tags the
report assembly rewrites or drops. One PASS/FAIL line per check; exit status 0 when all pass.
"""
import os
import re
import shutil
import subprocess
import sys

work = os.path.abspath(sys.argv[1])
source = os.path.join(work, "published_run", "secondary")
STAGES = ["display_test", "text_first"]
LIVE_CALLS = ["    _live_itables_library()\n", "    _register_live_plotly()\n"]
# The remote tags Quarto's Jupyter engine and plotly's renderer write, as they stand in a freeze
# entry; the report assembly rewrites the first two to its vendored copies and drops the third.
KNOWN_TAGS = {
    '<script src=\\"https://cdn.jsdelivr.net/npm/requirejs@2.3.6/require.min.js\\" integrity=\\"sha384-c9c+LnTbwQ3aujuU7ULEPVvgLs+Fn6fJUvIGTsuu1ZcCf11fiEubah0ttpca4ntM sha384-6V1/AdqZRWk1KAlWbKBlGhN7VG4iE/yAZcO6NZPMF8od0vukrvr0tg4qY6NSrItx\\" crossorigin=\\"anonymous\\"></script>',
    '<script src=\\"https://cdn.jsdelivr.net/npm/jquery@3.5.1/dist/jquery.min.js\\" integrity=\\"sha384-ZvpUoO/+PpLXR1lu4jmpXWu80pZlYUAfxl5NsBMWOEPSjUn/6Z/hRTt8+pR6L4N2\\" crossorigin=\\"anonymous\\" data-relocate-top=\\"true\\"></script>',
    '<script src=\\"https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.min.js\\"></script>',
}
REMOTE_TAG = re.compile(r'<(?:script|link|img|iframe|source)\b[^>]*?\s(?:src|href)\s*=\s*\\?"(?:https?:)?//[^>]*>(?:</script>)?')
failures = []


def report(name, ok, detail=""):
    print("%s %s%s" % ("PASS" if ok else "FAIL", name, (": " + str(detail)) if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def render(variant):
    root = os.path.join(work, "render_" + variant)
    shutil.rmtree(root, ignore_errors=True)
    shutil.copytree(source, os.path.join(root, "secondary"))
    nbdir = os.path.join(root, "secondary", "notebooks")
    if variant == "nolive":
        path = os.path.join(nbdir, "magic_notebook.py")
        text = open(path).read()
        if any(text.count(c) != 1 for c in LIVE_CALLS):
            report("nolive_variant_made", False, "the live-kernel calls are not found once each")
            return None
        for c in LIVE_CALLS:
            text = text.replace(c, "    pass\n")
        open(path, "w").write(text)
    with open(os.path.join(nbdir, "_quarto.yml"), "w") as fh:
        fh.write("project:\n  type: default\nexecute:\n  freeze: true\n  plotly-connected: false\n")
    env = dict(os.environ, HOME=root, TMPDIR=os.path.join(root, ".tmp"), XDG_CACHE_HOME=os.path.join(root, ".cache"),
               XDG_DATA_HOME=os.path.join(root, ".local", "share"), XDG_RUNTIME_DIR=os.path.join(root, ".run"))
    for d in ("TMPDIR", "XDG_CACHE_HOME", "XDG_DATA_HOME", "XDG_RUNTIME_DIR"):
        os.makedirs(env[d], exist_ok=True)
    out = {}
    for stage in STAGES:
        r = subprocess.run(["quarto", "render", stage + ".qmd"], cwd=nbdir, env=env, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        freeze = os.path.join(nbdir, "_freeze", stage, "execute-results", "html.json")
        ok = r.returncode == 0 and os.path.exists(freeze)
        report("render_%s_%s" % (variant, stage), ok, "" if ok else r.stdout[-1500:])
        out[stage] = open(freeze, "rb").read() if ok else None
    return out


a, b, nolive = render("a"), render("b"), render("nolive")
for stage in STAGES:
    if a and b and a[stage] is not None and b[stage] is not None:
        report("two_renders_byte_identical_%s" % stage, a[stage] == b[stage])
    if a and nolive and a[stage] is not None and nolive[stage] is not None:
        report("live_kernel_code_changes_no_render_%s" % stage, a[stage] == nolive[stage])
    if a and a[stage] is not None:
        text = a[stage].decode("utf-8")
        tags = set(REMOTE_TAG.findall(text))
        report("freeze_plotlyjs_inline_%s" % stage, re.search(r"plotly\.js v[0-9]+\.[0-9]+\.[0-9]+", text) is not None)
        report("freeze_remote_tags_known_%s" % stage, tags <= KNOWN_TAGS and len(tags) == 3, sorted(tags - KNOWN_TAGS))
print("%d check(s) failed: %s" % (len(failures), ", ".join(failures)) if failures else "all checks passed")
sys.exit(1 if failures else 0)
