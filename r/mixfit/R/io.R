# Reading the observed panel written by mixsim (World.write) or a mart.

#' Read the observed UF-week panel.
#'
#' `path_or_con` is a world directory (panel.parquet, joined with
#' controls.parquet when present: public PMC demand and calendar events), a
#' parquet file, or a DBI connection whose `table` holds the panel.
#' Returns a tibble sorted by uf and week, with `week` as Date.
read_panel <- function(path_or_con, table = "panel") {
  if (inherits(path_or_con, "DBIConnection")) {
    panel <- DBI::dbReadTable(path_or_con, table)
  } else if (dir.exists(path_or_con)) {
    panel <- as.data.frame(arrow::read_parquet(file.path(path_or_con, "panel.parquet")))
    ctrl_file <- file.path(path_or_con, "controls.parquet")
    if (file.exists(ctrl_file)) {
      ctrl <- as.data.frame(arrow::read_parquet(ctrl_file))
      ctrl$week <- as.Date(ctrl$week)
      panel$week <- as.Date(panel$week)
      panel <- merge(panel, ctrl, by = c("uf", "week"), all.x = TRUE, sort = FALSE)
    }
  } else {
    panel <- as.data.frame(arrow::read_parquet(path_or_con))
  }
  panel$week <- as.Date(panel$week)
  panel <- panel[order(panel$uf, panel$week), , drop = FALSE]
  rownames(panel) <- NULL
  tibble::as_tibble(panel)
}

# The panel summed over UFs: spend, sales and counts add up; promotion depth,
# GRP and calendar dummies are national or rates, so they are averaged.
national_panel <- function(panel) {
  num <- names(panel)[vapply(panel, is.numeric, logical(1))]
  avg <- num[grepl("^(promo_depth|grp_|ev_)", num)]
  add <- setdiff(num, avg)
  weeks <- sort(unique(panel$week))
  key <- match(panel$week, weeks)
  out <- data.frame(uf = "BR", week = weeks)
  for (v in add) out[[v]] <- as.numeric(rowsum(panel[[v]], key, reorder = TRUE))
  n <- as.numeric(table(key))
  for (v in avg) out[[v]] <- as.numeric(rowsum(panel[[v]], key, reorder = TRUE)) / n
  tibble::as_tibble(out)
}

# Spend columns in panel order, as channel ids.
panel_channels <- function(panel) {
  sub("^spend_", "", grep("^spend_", names(panel), value = TRUE))
}
