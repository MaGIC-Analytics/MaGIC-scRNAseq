"""jupytext_roundtrip.py <work dir> <notebook.qmd> [...]: open and save each notebook as JupyterLab
does, and check the file is unchanged byte for byte.

Runs with the Python of the MaGIC host environment of JupyterLab (Jupytext, Jupyter Server and
Quarto, which Jupytext calls for .qmd files), with no network. Each notebook is copied to a
folder of its own in <work dir> beside the jupytext.toml the report assembly publishes; it is
opened through Jupytext's contents manager (the one the server uses), given the notebook
metadata JupyterLab writes when a kernel has run (the kernelspec of its front matter and the
kernel's language_info), saved, and compared with the copy. One PASS/FAIL line per notebook;
exit status 0 when all pass.
"""
import asyncio
import os
import shutil
import sys

from jupyter_server.services.contents.largefilemanager import AsyncLargeFileManager
from jupytext.async_contentsmanager import build_async_jupytext_contents_manager_class

FILTER = "-all,kernelspec,jupytext.text_representation.extension,jupytext.text_representation.format_name"
work = os.path.abspath(sys.argv[1])
failures = []


async def roundtrip(source, expect_unchanged=True, name=None):
    name = name or os.path.basename(source)
    folder = os.path.join(work, "jupytext_" + name[:-4])
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(folder)
    shutil.copy(source, os.path.join(folder, name))
    with open(os.path.join(folder, "jupytext.toml"), "w") as fh:
        fh.write('notebook_metadata_filter = "%s"\n' % FILTER)
    cm = build_async_jupytext_contents_manager_class(AsyncLargeFileManager)(root_dir=folder)
    model = await cm.get(name, type="notebook", content=True)
    nb = model["content"]
    spec = nb["metadata"]["kernelspec"]
    nb["metadata"]["kernelspec"] = {"name": spec["name"], "display_name": spec["display_name"], "language": spec["language"]}
    nb["metadata"]["language_info"] = {"name": "python", "version": "3.13.18", "mimetype": "text/x-python",
                                       "file_extension": ".py", "pygments_lexer": "ipython3",
                                       "codemirror_mode": {"name": "ipython", "version": 3}, "nbconvert_exporter": "python"}
    await cm.save({"type": "notebook", "format": "json", "content": nb}, name)
    with open(source, "rb") as fh:
        before = fh.read()
    with open(os.path.join(folder, name), "rb") as fh:
        after = fh.read()
    lines = before.decode().split("\n")
    body = next(l for l in lines[lines.index("---", 1) + 1:] if l.strip())
    first = "code" if body.startswith("```{") else "text"
    ok = (before == after) == expect_unchanged
    print("%s %s_%s: %s, %d cells, first cell after the front matter: %s" % (
        "PASS" if ok else "FAIL", name[:-4], "open_and_save_byte_identical" if expect_unchanged else "out_of_normal_form_is_changed",
        "unchanged" if before == after else "changed", len(nb["cells"]), first), flush=True)
    if not ok:
        failures.append(name)
    if before != after and expect_unchanged:
        import difflib
        sys.stdout.writelines(difflib.unified_diff(before.decode().splitlines(True), after.decode().splitlines(True), "before", "after"))


for path in sys.argv[2:]:
    asyncio.run(roundtrip(os.path.abspath(path)))
# A self-test of the check: the first notebook with one blank line after its front matter (out of
# normal form when the first cell is code) must be changed by the save.
first = os.path.abspath(sys.argv[2])
text = open(first).read()
mutated = os.path.join(work, "mutated_" + os.path.basename(first))
with open(mutated, "w") as fh:
    fh.write(text.replace("---\n\n\n", "---\n\n", 1))
asyncio.run(roundtrip(mutated, expect_unchanged=False, name="mutated.qmd"))
print("%d check(s) failed: %s" % (len(failures), ", ".join(failures)) if failures else "all checks passed")
sys.exit(1 if failures else 0)
