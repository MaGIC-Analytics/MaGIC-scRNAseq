# Tests of magic_notebook.R and magic_conventions.yml, run inside the magic-r-de image.
#
#   Rscript test_magic_notebook.R <work dir> <stage_groups fixtures dir>
#
# <work dir> holds a copy of fixtures/published_run/ with magic_notebook.R and
# magic_conventions.yml beside the notebooks (run_tests.sh prepares it). One PASS/FAIL line per
# check; exit status 0 when all pass. Besides its checks it writes, for compare_helpers.py:
#   <work dir>/out/r_conventions.json   the conventions file as R's yaml reads it
#   <work dir>/out/r_groups.json        what the group opener returns for the fixtures
#   <work dir>/out/r_errors.json        the message of each refused group entry
#   <work dir>/out/r_parity.json        the HTML of each page element for the same inputs
args <- commandArgs(trailingOnly = TRUE)
work <- normalizePath(args[1])
groups_fixtures <- normalizePath(args[2])
notebooks <- file.path(work, "published_run", "secondary", "notebooks")
out_dir <- file.path(work, "out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
failures <- character(0)

report <- function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS " else "FAIL ", name, if (nzchar(detail)) paste0(": ", detail) else "", "\n", sep = "")
  if (!isTRUE(ok)) failures <<- c(failures, name)
}
write_json <- function(name, x) {
  writeLines(jsonlite::toJSON(x, auto_unbox = FALSE, null = "null", na = "null", digits = NA, pretty = TRUE),
             file.path(out_dir, name))
}

# The page elements are written as while a page is rendered
options(knitr.in.progress = TRUE)
setwd(notebooks)
source("magic_notebook.R")

# ---- the conventions file ---------------------------------------------------------------------
conv <- yaml::read_yaml("magic_conventions.yml")
write_json("r_conventions.json", conv)
report("conventions_read_by_r_yaml", is.list(conv) && identical(conv$pipeline, "magic-scrnaseq"))

# ---- the group opener on the stage_groups fixtures ----------------------------------------------
groups_nb <- function(bundle_groups) {
  nb <- magic_open("display_test.params.yml")
  nb$params$bundle_groups <- bundle_groups
  nb
}
pb <- file.path(groups_fixtures, "pseudobulk")
sub_dir <- file.path(groups_fixtures, "subsets")
fixture_groups <- list(
  pseudobulk = setNames(lapply(c("de_plots", "deseq2", "pathway"), function(k)
    file.path(pb, sprintf("PRJ042__%s.%s", c("NK_cell", "b_cell", "t_cell"), k))), c("de_plots", "deseq2", "pathway")),
  subsets = list(annotation = file.path(sub_dir, sprintf("PRJ042__%s.annotation", c("lymphoid", "myeloid")))))
nb <- groups_nb(fixture_groups)
groups <- magic_groups(nb)
summary <- lapply(groups, function(members) lapply(members, function(m) list(
  id = m$id, prefix = m$prefix, label = m$label,
  bundles = lapply(m$bundles[sort(names(m$bundles), method = "radix")], function(b) list(
    folder = b$folder, status = b$status, key = b$key, n_artifacts = length(b$artifacts),
    n_significant = as.integer(magic_artifact_data(b, "summary")$n_significant[1]))))))
write_json("r_groups.json", summary)
ids <- function(g) vapply(groups[[g]], function(m) m$id, "")
report("groups_members_in_c_locale_order", identical(ids("pseudobulk"), c("NK_cell", "b_cell", "t_cell")) &&
         identical(ids("subsets"), c("lymphoid", "myeloid")))
n_sig <- lapply(groups$pseudobulk, function(m) vapply(c("deseq2", "de_plots", "pathway"), function(k)
  as.integer(magic_artifact_data(m$bundles[[k]], "summary")$n_significant[1]), 0L))
report("groups_bundles_read_by_the_per_bundle_functions",
       identical(unname(lapply(n_sig, unname)), list(c(28L, 35L, 42L), c(7L, 14L, 21L), c(49L, 56L, 63L))))
view <- magic_member_nb(nb, groups$pseudobulk[[2]])
files <- as.character(htmltools::renderTags(magic_files(view, "deseq2"))$html)
report("groups_member_page_object_accepted", identical(magic_bundle(view, "deseq2")$folder, "PRJ042__b_cell.deseq2") &&
         grepl('data-magic-files="deseq2"', files, fixed = TRUE) && grepl("tables/PRJ042__b_cell.summary.tsv", files, fixed = TRUE))
report("groups_absent_key_gives_no_group", length(magic_groups(groups_nb(NULL))) == 0L)

inv <- file.path(groups_fixtures, "invalid")
invalid <- list(
  not_a_bundle = list(pseudobulk = list(deseq2 = file.path(inv, "not_a_bundle"))),
  no_manifest = list(pseudobulk = list(deseq2 = file.path(inv, "no_manifest", "PRJ042__x_cell.deseq2"))),
  duplicate = list(pseudobulk = list(deseq2 = c(file.path(pb, "PRJ042__b_cell.deseq2"), file.path(inv, "duplicate", "PRJ042__b_cell.deseq2")))),
  manifest_in_group = list(pseudobulk = list(deseq2 = file.path(inv, "manifest_in_group", "manifest.json"))),
  wrong_key = list(pseudobulk = list(de_plots = file.path(pb, "PRJ042__b_cell.deseq2"))),
  other_analysis = list(subsets = list(annotation = file.path(sub_dir, "PRJ042__lymphoid.annotation"))))
errors <- lapply(names(invalid), function(name) {
  target <- groups_nb(invalid[[name]])
  if (name == "other_analysis") target$analysis_id <- "PRJ043"
  tryCatch({ magic_groups(target); NULL }, error = function(e) gsub(groups_fixtures, "<fixtures>", conditionMessage(e), fixed = TRUE))
})
names(errors) <- names(invalid)
write_json("r_errors.json", lapply(errors, function(e) if (is.null(e)) NA else e))
report("groups_refuse_every_invalid_entry", all(!vapply(errors, is.null, TRUE)))

# ---- the page elements for the same inputs as the Python helper --------------------------------
html <- function(x) if (is.null(x)) "" else as.character(htmltools::renderTags(x)$html)
nb <- magic_open("display_test.params.yml")
conv <- nb$conv
groups <- magic_groups(nb)
members <- groups$pseudobulk
b_cell <- magic_member_nb(nb, members[[2]])
nk_cell <- magic_member_nb(nb, members[[1]])
ann <- magic_bundle(nb, "annotation")
TEXT <- list(intro = c("Analysis {analysis_id} with {n} cells.", "A second paragraph."))
draw <- function() plot(1:3, c(3, 1, 2), type = "l")
static <- magic_png(draw, 4, 3, "A static figure", conv)
p <- list()
p$text <- html(magic_text(TEXT, "intro", list(analysis_id = "PRJ042", n = 1234L)))
p$callout <- html(magic_callout("code_x", "A title", c("First.", "", "Second.")))
p$deseq2_warnings_b_cell <- html(magic_deseq2_warnings(b_cell))
p$deseq2_warnings_nk_cell <- html(magic_deseq2_warnings(nk_cell))
p$status_notes <- html(tagList(lapply(c("annotation", "composition", "integration", "cnv"), function(k) magic_status_note(nb, k))))
p$status_icons <- html(tagList(lapply(c("ok", "empty", "skipped", "failed"), function(s) magic_status_icon(s, conv))))
p$module_warnings <- html(magic_module_warnings(nb, "annotation"))
p$tabs <- html(magic_tabs(list(one = "First pane", two = "Second pane"), labels = c("One", "Two"), nav = "method", conv = conv,
                          muted = "two", label = "Method"))
p$subtabs <- html(magic_tabs(list(x = "X"), nav = "database", conv = conv, sub = TRUE))
cs <- magic_contrasts(b_cell)
p$contrast_tabs_b_cell <- html(magic_contrast_tabs(b_cell, cs, function(cid) tags$p(paste("pane", cid))))
p$contrast_tabs_nk_cell <- html(magic_contrast_tabs(nk_cell, magic_contrasts(nk_cell), function(cid) tags$p(paste("pane", cid))))
p$contrast_line <- html(magic_contrast_line(cs, "A_vs_B"))
p$table <- html(magic_artifact_table(ann, magic_artifacts(ann, "cell_types")[[1]], conv))
p$table_cut <- html(magic_artifact_table(ann, magic_artifacts(ann, "cell_types")[[1]], conv, max_rows = 2))
p$listed <- html(magic_artifact_table(ann, magic_artifacts(ann, "wide")[[1]], conv))
p$files <- html(magic_files(nb, c("annotation", "composition")))
p$files_none <- html(magic_files(nb, "composition"))
widget <- plotly::plot_ly(x = 1:3, y = c(3, 1, 2), type = "scatter", mode = "markers")
p$figure <- html(magic_figure(id = "fig1", interactive = widget, static = static, title = "Figure title", caption = "A caption.",
                              static_label = "Static version"))
p$figure_static <- html(magic_figure(id = "fig2", static = static, title = "Static only"))
p$module_figure <- html(magic_module_figure(nb, magic_artifacts(ann, "umap"), static))
p$footer <- html(magic_footer(nb))
p$cell_type_contrast_tabs <- html(magic_cell_type_contrast_tabs(nb, members, function(m, v, cid) magic_contrast_line(magic_contrasts(v), cid)))
writeLines(jsonlite::toJSON(p, auto_unbox = TRUE, pretty = TRUE), file.path(out_dir, "r_parity.json"))

# ---- cell types, then contrasts: an untested contrast is a muted entry with its reason -----------
h <- p$cell_type_contrast_tabs
navs <- regmatches(h, gregexpr('(?s)<div class="magic-tabs ?" data-magic-nav="contrast"[^>]*>\\s*<ul class="nav nav-pills magic-nav" role="tablist">.*?</ul>', h, perl = TRUE))[[1]]
entries <- lapply(navs, function(n) {
  a <- regmatches(n, gregexpr('<a class="[^"]+"[^>]*data-magic-key="[^"]+"', n, perl = TRUE))[[1]]
  data.frame(key = sub('.*data-magic-key="([^"]+)"$', "\\1", a), muted = grepl("magic-nav-muted", a), stringsAsFactors = FALSE)
})
report("cell_type_navigation_written", grepl('^<div class="magic-tabs ?" data-magic-nav="cell_type"', h) &&
         identical(regmatches(h, gregexpr('data-magic-key="(NK_cell|b_cell|t_cell)"', h))[[1]],
                   c('data-magic-key="NK_cell"', 'data-magic-key="b_cell"', 'data-magic-key="t_cell"')))
report("cell_type_panes_hold_the_same_contrast_entries", length(entries) == 3L &&
         all(vapply(entries, function(e) identical(e$key, c("A_vs_B", "C_vs_B")), TRUE)))
report("untested_contrast_is_muted_for_its_cell_type_only",
       identical(lapply(entries, function(e) e$key[e$muted]), list("C_vs_B", character(0), "C_vs_B")))
report("untested_pane_gives_the_reason_and_no_other_result",
       grepl("Not tested: group C has one sample with cells of this type", h, fixed = TRUE) &&
         grepl("Not tested: t_cell has no result for this contrast", h, fixed = TRUE) &&
         lengths(regmatches(h, gregexpr("of 1200 genes tested.", h, fixed = TRUE))) == 4L)

# ---- outside a render the panes are shown one under the other -----------------------------------
options(knitr.in.progress = FALSE)
stacked <- html(magic_tabs(list(one = "First", two = "Second"), labels = c("One", "Two"), nav = "method", conv = conv))
report("tabs_stacked_outside_a_render", !grepl("magic-tabs", stacked) && grepl("<h4>One</h4>", stacked, fixed = TRUE))

if (length(failures)) {
  cat(length(failures), " check(s) failed: ", paste(failures, collapse = ", "), "\n", sep = "")
  quit(status = 1)
}
cat("all checks passed\n")
