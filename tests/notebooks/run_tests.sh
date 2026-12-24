#!/usr/bin/env bash
# Tests of the notebook helpers (assets/notebooks/magic_notebook.py, magic_notebook.R) and the
# conventions file, in the local tier images, with no network.
#
# Usage, from the pipeline root:
#   bash tests/notebooks/run_tests.sh <work dir> [python|r|compare|render|jupytext|all]
#
#   <work dir>  an empty or test-owned folder; it is emptied first. Everything is written there.
#   part        python    test_magic_notebook.py in ghcr.io/magic-analytics/magic-py-sc-core:1.0.0
#               r         test_magic_notebook.R  in ghcr.io/magic-analytics/magic-r-de:1.0.2
#               compare   compare_helpers.py (needs python and r first): conventions read alike,
#                         same group opener results, hook parity of the page elements
#               render    render_check.py in magic-py-sc-core: two renders byte-identical, the
#                         live-kernel code changes no render, the freeze's remote tags known
#               jupytext  jupytext_roundtrip.py with the Python of the JupyterLab host
#                         environment (MAGIC_HOST_ENV, its prefix), inside magic-py-sc-core
#               all       python, r, compare, render; jupytext as well when MAGIC_HOST_ENV is set
#                         (default)
#
# Needs Docker with the two images local (nothing is pulled) and the stage_groups fixtures of
# MaGIC-TestData (MAGIC_TESTDATA_BASE, default: the magic-testdata checkout beside this
# repository). Exit status 0 when every part passes.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
[ "$#" -ge 1 ] || { echo "usage: run_tests.sh <work dir> [python|r|compare|render|jupytext|all]" >&2; exit 2; }
work="$1"
part="${2:-all}"
case "$part" in python|r|compare|render|jupytext|all) ;; *) echo "run_tests.sh: unknown part $part" >&2; exit 2 ;; esac
testdata="$(cd "${MAGIC_TESTDATA_BASE:-$repo/../magic-testdata}" && pwd)"
groups="$testdata/scrnaseq/stage_groups"
[ -d "$groups/pseudobulk" ] || { echo "run_tests.sh: no stage_groups fixtures in $groups" >&2; exit 2; }
PY_IMAGE="ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"
R_IMAGE="ghcr.io/magic-analytics/magic-r-de:1.0.2"

mkdir -p "$work"
work="$(cd "$work" && pwd)"
prepare() {
    # a copy of the fixture run with the helpers and the conventions file beside the notebooks,
    # as the stage module places shared files
    find "$work" -mindepth 1 -maxdepth 1 -exec rm -rf {} +
    cp -R "$here/fixtures/published_run" "$work/published_run"
    cp "$repo/assets/notebooks/magic_notebook.py" "$repo/assets/notebooks/magic_notebook.R" \
        "$repo/assets/notebooks/magic_conventions.yml" "$work/published_run/secondary/notebooks/"
    mkdir -p "$work/.home" "$work/.cache"
}
in_image() { # in_image <image> <command...>: offline, as the calling user, HOME and caches in the work folder
    local image="$1"
    shift
    docker run --rm --network none -u "$(id -u):$(id -g)" \
        -e HOME="$work/.home" -e NUMBA_CACHE_DIR="$work/.cache/numba" -e CELLTYPIST_FOLDER="$work/.cache/celltypist" \
        -e MPLCONFIGDIR="$work/.cache/mpl" -e CUPY_CACHE_DIR="$work/.cache/cupy" \
        -v "$repo:$repo:ro" -v "$groups:$groups:ro" -v "$work:$work" -w "$work" "$image" "$@"
}

status=0
run() { # run <name> <command...>
    printf '\n=== %s\n' "$1"
    local name="$1"
    shift
    if "$@"; then printf '=== %s: PASS\n' "$name"; else printf '=== %s: FAIL\n' "$name"; status=1; fi
}

prepare
if [ "$part" = python ] || [ "$part" = compare ] || [ "$part" = all ]; then
    run python in_image "$PY_IMAGE" python3 -I "$here/test_magic_notebook.py" "$work" "$groups"
fi
if [ "$part" = r ] || [ "$part" = compare ] || [ "$part" = all ]; then
    run r in_image "$R_IMAGE" Rscript "$here/test_magic_notebook.R" "$work" "$groups"
fi
if [ "$part" = compare ] || [ "$part" = all ]; then
    run compare in_image "$PY_IMAGE" python3 -I "$here/compare_helpers.py" "$work"
fi
if [ "$part" = render ] || [ "$part" = all ]; then
    run render in_image "$PY_IMAGE" python3 -I "$here/render_check.py" "$work"
fi
if [ "$part" = jupytext ] || { [ "$part" = all ] && [ -n "${MAGIC_HOST_ENV:-}" ]; }; then
    [ -n "${MAGIC_HOST_ENV:-}" ] || { echo "run_tests.sh: set MAGIC_HOST_ENV to the prefix of the JupyterLab host environment" >&2; exit 2; }
    host="$(cd "$MAGIC_HOST_ENV" && pwd)"
    nbdir="$work/published_run/secondary/notebooks"
    run jupytext docker run --rm --network none -u "$(id -u):$(id -g)" -e HOME="$work/.home" -e PATH="$host/bin:/usr/bin:/bin" \
        -v "$repo:$repo:ro" -v "$host:$host:ro" -v "$work:$work" -w "$work" "$PY_IMAGE" \
        "$host/bin/python3" -I "$here/jupytext_roundtrip.py" "$work" "$nbdir/display_test.qmd" "$nbdir/text_first.qmd"
fi
if [ "$part" = all ] && [ -z "${MAGIC_HOST_ENV:-}" ]; then
    printf '\n=== jupytext: not run (MAGIC_HOST_ENV is not set)\n'
fi
[ "$status" -eq 0 ] && printf '\nall parts passed\n' || printf '\nat least one part failed\n'
exit "$status"
