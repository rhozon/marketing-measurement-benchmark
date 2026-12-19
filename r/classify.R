# Campaign-name classification, Task 8 (spec 6.1, 6.7): rules and e5 embeddings, scored against the truth.
#
# Usage, after `python -X utf8 scripts/embed_campaigns.py` in the repo root:
#   cd r && Rscript classify.R
#
# Reads $MIX_DATA/world-v1/a/campaign_emb.parquet (campaign_id, name, platform, e000..e383) and,
# only for the hand-labelled sample, the scoring and the simulated reviewer,
# $MIX_DATA/world-v1/a/_oracle/oracle_campaign_labels.csv. Writes, under ../results/classify:
#   metrics.json, review_queue.csv, mapping_{rules,embed,embed_reviewed}.csv (campaign_id, channel).
# 30% of the campaigns, stratified by channel and drawn with SEED, are the hand-labelled training
# sample; the other 70% are the scoring set. Both classifiers are scored on all channels
# unconstrained and again within platform (the export a campaign came from limits its channels).
# The mapping files use the within-platform choice (ruling R52).

t0 <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(pkgload::load_all("mixfit", quiet = TRUE))

SEED <- 3108L
TRAIN_FRAC <- 0.3
THRESHOLD <- 0.8
mix_data <- Sys.getenv("MIX_DATA", file.path(Sys.getenv("USERPROFILE", Sys.getenv("HOME")), "data", "marketing-measurement"))
world <- file.path(mix_data, "world-v1", "a")
out_dir <- file.path("..", "results", "classify")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

emb_tab <- as.data.frame(arrow::read_parquet(file.path(world, "campaign_emb.parquet")))
emb_cols <- grep("^e[0-9]{3}$", names(emb_tab), value = TRUE)
lab <- utils::read.csv(file.path(world, "_oracle", "oracle_campaign_labels.csv"), stringsAsFactors = FALSE)
truth <- lab$channel_true[match(emb_tab$campaign_id, lab$campaign_id)]
stopifnot(!anyNA(truth), !anyDuplicated(emb_tab$name))
emb <- as.matrix(emb_tab[, emb_cols]); rownames(emb) <- emb_tab$name
names_ <- emb_tab$name; platform <- emb_tab$platform
n <- length(names_)

train <- stratified_split(truth, TRAIN_FRAC, SEED)
score <- setdiff(seq_len(n), train)
prior <- stats::setNames(as.numeric(table(factor(truth[train], CLASS_CHANNELS))) / length(train), CLASS_CHANNELS)

# ---- the two classifiers, unconstrained and within platform
rx <- classify_regex(names_)
ee <- classify_embed(emb, truth[train], train, seed = SEED)
arms <- list(rules = list(cls = rx, scores = attr(rx, "scores")),
             embed = list(cls = ee, scores = attr(ee, "scores")))
for (a in names(arms)) arms[[a]]$within <- classify_within_platform(arms[[a]]$scores, platform, prior)

mat_list <- function(m) lapply(stats::setNames(rownames(m), rownames(m)), function(r) as.list(m[r, ]))
summarise <- function(pred, conf, idx) {
  m <- class_metrics(truth[idx], pred[idx])
  rv <- review_agreement(truth[idx], pred[idx], conf[idx], THRESHOLD)
  sd <- idx[platform[idx] %in% c("search", "display")]
  list(n = m$n, accuracy = m$accuracy, macro_f1 = m$macro_f1,
       accuracy_search_display = mean(!is.na(pred[sd]) & pred[sd] == truth[sd]), n_search_display = length(sd),
       per_class = m$per_class,
       confusion = mat_list(unclass(m$confusion)), n_without_answer = sum(is.na(pred[idx])),
       queue_size = rv$queue_size, agreement_before_review = rv$agreement_before,
       agreement_after_review = rv$agreement_after)
}
metrics_arms <- lapply(arms, function(x) list(
  unconstrained = summarise(x$cls$channel, x$cls$conf, score),
  within_platform = summarise(x$within$channel, x$within$conf, score)))
metrics_arms$embed$tuning <- attr(ee, "tuning")[c("k", "decay", "cv_accuracy")]

# ---- the best single-token rule (an upper bound; tokens chosen on the scoring set with the truth)
bt <- function(platform_arg) {
  b <- best_single_token(names_[score], truth[score], platform = platform_arg, seed = SEED)
  list(tokens = b$tokens, accuracy = b$accuracy)
}
baseline <- list(unconstrained = bt(NULL), within_platform = bt(platform[score]))

# ---- mappings: the most probable channel its export can hold, per campaign
chan_embed <- ifelse(seq_len(n) %in% train, truth, arms$embed$within$channel)   # hand labels stay
queued_embed <- !(seq_len(n) %in% train) & arms$embed$within$conf < THRESHOLD
maps <- list(rules = arms$rules$within$channel,
             embed = chan_embed,
             embed_reviewed = ifelse(queued_embed, truth, chan_embed))
wrong <- function(ch, idx) mean(ch[idx] != truth[idx])
sd_idx <- which(platform %in% c("search", "display"))
mapping_error <- lapply(maps, function(ch) list(all_campaigns = wrong(ch, seq_len(n)),
                                               search_display = wrong(ch, sd_idx),
                                               scoring_set = wrong(ch, score)))
for (a in names(maps)) {
  utils::write.csv(data.frame(campaign_id = emb_tab$campaign_id, channel = maps[[a]]),
                   file.path(out_dir, paste0("mapping_", a, ".csv")), row.names = FALSE, quote = FALSE)
}

# ---- coverage of the search and display campaigns of the raw exports
raw_ids <- unique(unlist(lapply(c("search", "display"), function(p) {
  f <- list.files(file.path(world, "raw", p), pattern = "\\.csv$", full.names = TRUE)
  unlist(lapply(f, function(x) utils::read.csv(x, colClasses = "character")$campaign_id))
})))
coverage <- lapply(maps, function(ch) list(raw_search_display_campaigns = length(raw_ids),
                                          covered = sum(raw_ids %in% emb_tab$campaign_id[!is.na(ch)])))

# ---- review queue: the scoring-set classifications under the threshold
queue <- do.call(rbind, lapply(names(arms), function(a) {
  do.call(rbind, lapply(c("within_platform", "unconstrained"), function(mode) {
    cl <- if (mode == "within_platform") arms[[a]]$within else arms[[a]]$cls
    d <- tibble::tibble(arm = a, mode = mode, campaign_id = emb_tab$campaign_id, name = names_,
                        platform = platform, channel_pred = cl$channel, conf = round(cl$conf, 4))[score, ]
    review_queue(d, THRESHOLD)
  }))
}))
queue <- queue[order(queue$arm, queue$mode, queue$conf), ]
utils::write.csv(queue, file.path(out_dir, "review_queue.csv"), row.names = FALSE, na = "")

metrics <- list(
  task = "campaign-name classification (rules and e5 embeddings)",
  seed = SEED, train_fraction = TRAIN_FRAC, queue_threshold = THRESHOLD,
  n_campaigns = n, n_train = length(train), n_scoring = length(score),
  embedding_model = "intfloat/multilingual-e5-small",
  versions = list(R = R.version.string, nnet = as.character(utils::packageVersion("nnet"))),
  reviewer = "simulated: gives the true label to every queued item",
  arms = metrics_arms,
  single_token_baseline = baseline,
  mapping_error = mapping_error,
  mapping_coverage = coverage
)
jsonlite::write_json(metrics, file.path(out_dir, "metrics.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
cat(sprintf("classify.R finished in %.1f s\n", proc.time()[["elapsed"]] - t0))
for (a in names(metrics_arms)) for (m in names(metrics_arms[[a]])[1:2]) {
  x <- metrics_arms[[a]][[m]]
  cat(sprintf("%-6s %-15s acc %.3f  macro-F1 %.3f  queue %d  after review %.3f\n", a, m, x$accuracy, x$macro_f1, x$queue_size, x$agreement_after_review))
}
for (m in names(baseline)) cat(sprintf("single token %-15s acc %.3f\n", m, baseline[[m]]$accuracy))
