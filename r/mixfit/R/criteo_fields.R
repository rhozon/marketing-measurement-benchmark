#' Two fields of the Criteo file that its README does not describe: `cpo` and
#' `time_since_last_click`.
#'
#' `cpo`: rows with a value (not missing, not negative), in all rows and in the rows without a
#' conversion, so the counts show whether it is set only on attributed conversions.
#'
#' `time_since_last_click`, on clicked rows: each click is paired with the same user's previous
#' click on the same campaign in the file (ordered by timestamp). For a click with such a previous
#' click, `equals_gap` counts the value equal to the time between the two; for a first click (none
#' in the file), `first_minus_one` counts the value -1, and the other first clicks carry a time from
#' a click the file does not hold.
#'
#' Returns a list of counts: rows, cpo_set, rows_without_conversion, cpo_set_without_conversion,
#' clicks, clicks_with_previous, equals_gap, first_clicks, first_minus_one.
criteo_field_checks <- function(con, table = "criteo") {
  cpo <- DBI::dbGetQuery(con, sprintf(
    "SELECT count(*) AS rows,
            count(*) FILTER (WHERE cpo >= 0) AS cpo_set,
            count(*) FILTER (WHERE conversion = 0) AS rows_without_conversion,
            count(*) FILTER (WHERE conversion = 0 AND cpo >= 0) AS cpo_set_without_conversion
     FROM %s", table))
  gap <- DBI::dbGetQuery(con, sprintf(
    "WITH c AS (SELECT timestamp, time_since_last_click AS t,
                       lag(timestamp) OVER (PARTITION BY uid, campaign ORDER BY timestamp) AS prev
                FROM %s WHERE click = 1)
     SELECT count(*) AS clicks,
            count(*) FILTER (WHERE prev IS NOT NULL) AS clicks_with_previous,
            count(*) FILTER (WHERE prev IS NOT NULL AND t = timestamp - prev) AS equals_gap,
            count(*) FILTER (WHERE prev IS NULL) AS first_clicks,
            count(*) FILTER (WHERE prev IS NULL AND t = -1) AS first_minus_one
     FROM c", table))
  lapply(c(as.list(cpo), as.list(gap)), as.numeric)
}
