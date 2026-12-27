test_that("test_regex_known_patterns", {
  x <- c("natal_kw_exact_2024", "BLACK_FRIDAY|RMKT|DINAMICO|24", "utm_campaign=bf_cupom_cashback_2023",
         "pascoa_praca_nacional_25", "aon_marca_202401", "verao awareness 22")
  cl <- classify_regex(x)
  expect_named(cl, c("name", "channel", "conf"))
  expect_equal(cl$name, x)
  # a rule that fits one channel is certain
  expect_equal(cl$channel[c(2, 3, 4)], c("retarget", "affiliate", "tv"))
  expect_equal(cl$conf[c(2, 3, 4)], c(1, 1, 1))
  expect_equal(cl$channel[5], "search_brand")
  # a rule that fits two search channels splits its weight: not certain
  expect_true(cl$channel[1] %in% c("search_generic", "search_brand"))
  expect_equal(cl$conf[1], 0.5)
  # nothing matches: no channel, confidence 0
  expect_true(is.na(cl$channel[6]))
  expect_equal(cl$conf[6], 0)
  # case, separators and the utm prefix do not matter
  expect_equal(classify_regex("UTM_CAMPAIGN=Natal Rmkt")$channel, "retarget")
})

test_that("conflicting rules lower the confidence", {
  expect_equal(classify_regex("pascoa_15s_praca")$conf, 0.75)   # spot length fits tv and video, praca only tv
  cl <- classify_regex(c("rmkt_cupom", "rmkt_dinamico"))
  expect_equal(cl$conf[1], 0.5)
  expect_equal(cl$conf[2], 1)   # two words of the same channel do not conflict
})

test_that("test_queue_threshold", {
  cls <- tibble::tibble(name = letters[1:5], channel = c("tv", NA, "video", "social", "tv"),
                        conf = c(0.95, 0, 0.8, 0.79, 0.5))
  q <- review_queue(cls)
  expect_equal(q$name, c("b", "e", "d"))                 # least sure first; 0.8 itself is not queued
  expect_equal(review_queue(cls, 0.9)$name, c("b", "e", "d", "c"))
  expect_equal(nrow(review_queue(cls, 0)), 0)
  expect_equal(review_queue(tibble::tibble(name = "z", channel = NA_character_, conf = NA_real_))$name, "z")
})

test_that("a simulated reviewer fixes the queue and nothing else", {
  truth <- c("tv", "video", "social", "tv")
  pred <- c("tv", "tv", NA, "social")
  conf <- c(0.9, 0.5, 0, 0.95)
  r <- review_agreement(truth, pred, conf)
  expect_equal(r$queue_size, 2)
  expect_equal(r$agreement_before, 0.25)
  expect_equal(r$agreement_after, 0.75)    # the confident wrong answer stays wrong
})

test_that("class_metrics: accuracy, macro-F1 and confusion", {
  truth <- c("tv", "tv", "video", "video", "social")
  pred <- c("tv", "video", "video", "video", NA)
  m <- class_metrics(truth, pred)
  expect_equal(m$accuracy, 3 / 5)
  expect_equal(m$confusion["tv", "video"], 1)
  expect_equal(m$confusion["social", "none"], 1)
  # F1: tv 2/3, video 0.8, social 0; mean over the three channels in the truth
  expect_equal(m$macro_f1, mean(c(2 / 3, 0.8, 0)))
})

test_that("stratified_split is seeded and keeps every channel", {
  lab <- rep(c("tv", "video", "social"), c(24, 20, 3))
  a <- stratified_split(lab, 0.3, seed = 1)
  expect_equal(a, stratified_split(lab, 0.3, seed = 1))
  expect_false(identical(a, stratified_split(lab, 0.3, seed = 2)))
  expect_equal(sum(lab[a] == "tv"), 7); expect_equal(sum(lab[a] == "video"), 6); expect_equal(sum(lab[a] == "social"), 1)
})

test_that("classify_embed learns a separable embedding and respects the training rows", {
  set.seed(5)
  ch <- rep(c("tv", "video", "social"), each = 20)
  centers <- diag(3)[rep(1:3, each = 20), ]
  emb <- cbind(centers, matrix(rnorm(60 * 5, sd = 0.05), 60))
  rownames(emb) <- paste0("c", 1:60)
  tr <- stratified_split(ch, 0.3, seed = 1)
  cl <- classify_embed(emb, ch[tr], tr)
  expect_named(cl, c("name", "channel", "conf"))
  expect_equal(cl$name, rownames(emb))
  expect_gt(mean(cl$channel[-tr] == ch[-tr]), 0.95)
  expect_true(all(cl$conf > 0 & cl$conf <= 1))
  expect_equal(rowSums(attr(cl, "scores")), rep(1, 60), ignore_attr = TRUE)
  expect_true(all(c("k", "decay", "cv_accuracy") %in% names(attr(cl, "tuning"))))
})

test_that("classify_within_platform keeps to the channels an export can hold", {
  sc <- rbind(c(0, 0, 0, 0, 0.7, 0.3, 0),    # search: generic wins
              c(0, 0, 0, 0, 0, 0, 0),        # search, nothing scored: the prior decides, conf 0
              c(0, 0.9, 0, 0.1, 0, 0, 0),    # display
              c(0.5, 0.5, 0, 0, 0, 0, 0))    # display where only video is allowed in the pair: tv is out
  colnames(sc) <- CLASS_CHANNELS
  prior <- c(tv = 0, video = 0, social = 0, retarget = 0, search_generic = 0.2, search_brand = 0.8, affiliate = 0)
  w <- classify_within_platform(sc, c("search", "search", "display", "display"), prior)
  expect_equal(w$channel, c("search_generic", "search_brand", "video", "video"))
  expect_equal(w$conf, c(0.7, 0, 0.9, 1))
  one <- classify_within_platform(sc[1, , drop = FALSE], "tv_grp")
  expect_equal(one$channel, "tv")
  expect_equal(one$conf, 1)
})

test_that("best_single_token is an upper bound that picks one token per channel", {
  nm <- c(paste0("aa_x", 1:6), paste0("bb_y", 1:6), paste0("cc_x", 1:3))
  truth <- rep(c("tv", "video", "social"), c(6, 6, 3))
  b <- best_single_token(nm, truth, min_docs = 2, restarts = 5)
  expect_equal(b$tokens$tv, "aa"); expect_equal(b$tokens$video, "bb"); expect_equal(b$tokens$social, "cc")
  expect_equal(b$accuracy, 1)
})

test_that("the hand-labelled sample is stratified by platform, with per-platform counts", {
  pf <- rep(c("search", "display", "social", "affiliate", "tv_grp"), c(41, 46, 20, 24, 24))
  a <- stratified_split(pf, 0.3, seed = 3108L)
  expect_equal(a, stratified_split(pf, 0.3, seed = 3108L))
  expect_equal(as.vector(table(factor(pf[a], unique(pf)))), c(12, 14, 6, 7, 7))   # round(0.3 * n) each
})

test_that("classify_within_platform flags the rows the prior decided", {
  sc <- rbind(c(0, 0, 0, 0, 0.5, 0.5, 0),   # search, tie: prior
              c(0, 0, 0, 0, 0, 0, 0),       # search, nothing: prior
              c(0, 0, 0, 0, 1, 0, 0),       # search, scored: not the prior
              c(0, 0, 0, 0, 0, 0, 0))       # tv export: decided by the export, not the prior
  colnames(sc) <- CLASS_CHANNELS
  prior <- c(tv = 0.1, video = 0, social = 0, retarget = 0, search_generic = 0.1, search_brand = 0.3, affiliate = 0)
  w <- classify_within_platform(sc, c("search", "search", "search", "tv_grp"), prior)
  expect_equal(w$from_prior, c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(w$channel[1:2], c("search_brand", "search_brand"))
})

test_that("prior_only is the training majority channel of each export", {
  prior <- c(tv = 0.1, video = 0.05, social = 0.1, retarget = 0.2, search_generic = 0.1, search_brand = 0.3, affiliate = 0.15)
  p <- classify_prior_only(c("search", "display", "social", "tv_grp", "affiliate"), prior)
  expect_equal(p$channel, c("search_brand", "retarget", "social", "tv", "affiliate"))
  expect_equal(p$conf[1:2], c(0.3 / 0.4, 0.2 / 0.25))
  expect_equal(p$conf[3:5], c(1, 1, 1))
})

test_that("best_single_token within platform can fall back to the prior", {
  nm <- c("aa_x", "aa_y", "zz_x", "zz_y", "qq_x", "qq_y")
  truth <- c("search_brand", "search_brand", "search_generic", "search_generic", "search_brand", "search_brand")
  pf <- rep("search", 6)
  prior <- c(tv = 0, video = 0, social = 0, retarget = 0, search_generic = 0.3, search_brand = 0.7, affiliate = 0)
  nofb <- best_single_token(nm, truth, platform = pf, min_docs = 2, restarts = 5)
  fb <- best_single_token(nm, truth, platform = pf, min_docs = 2, restarts = 5, prior = prior)
  expect_gte(fb$accuracy, nofb$accuracy)
  expect_equal(fb$accuracy, 1)
})

test_that("multinom probabilities: two classes, three classes and a single new row", {
  set.seed(4)
  x <- cbind(PC1 = c(rnorm(15, -3), rnorm(15, 0), rnorm(15, 3)), PC2 = rnorm(45))
  y <- rep(c("tv", "video", "social"), each = 15)
  p3 <- fit_multinom_probs(x, y, x, 0.1)
  expect_equal(dim(p3), c(45L, length(CLASS_CHANNELS)))
  expect_equal(unname(rowSums(p3)), rep(1, 45))
  expect_true(all(p3[, setdiff(CLASS_CHANNELS, y)] == 0))
  # one new row gives that row's probabilities, with three classes and with two
  expect_equal(unname(fit_multinom_probs(x, y, x[2, , drop = FALSE], 0.1)), unname(p3[2, , drop = FALSE]))
  two <- y != "social"
  p2 <- fit_multinom_probs(x[two, ], y[two], x[two, ], 0.1)
  expect_equal(unname(p2[, "tv"] + p2[, "video"]), rep(1, 30))
  expect_gt(mean((p2[, "tv"] > 0.5) == (y[two] == "tv")), 0.8)
  expect_equal(unname(fit_multinom_probs(x[two, ], y[two], x[2, , drop = FALSE], 0.1)), unname(p2[2, , drop = FALSE]))
  # a fit stopped by the iteration limit says so
  expect_warning(fit_multinom_probs(x, y, x, 1e-6, maxit = 2), "did not converge")
})

test_that("the hand-labelled rows keep their label and the reviewer touches queued rows only", {
  truth <- c("tv", "video", "social", "retarget", "affiliate")
  pred <- c("video", "tv", "tv", "video", "affiliate")       # row 1 is hand-labelled, 2 to 4 are wrong
  conf <- c(0.1, 0.5, 0.95, NA, 0.9)
  m <- embed_mappings(truth, pred, conf, train = 1, threshold = 0.8)
  expect_equal(m$embed, c("tv", "tv", "tv", "video", "affiliate"))
  # row 2 (0.5) and row 4 (no confidence) are queued and corrected; row 3, wrong but sure, stays wrong
  expect_equal(m$embed_reviewed, c("tv", "video", "tv", "retarget", "affiliate"))
})

test_that("the classifiers leave the caller's random stream as it was", {
  nm <- c(paste0("aa_x", 1:6), paste0("bb_y", 1:6))
  truth <- rep(c("tv", "video"), each = 6)
  set.seed(1)
  before <- .Random.seed
  stratified_split(truth, 0.5, seed = 2)
  best_single_token(nm, truth, min_docs = 2, restarts = 2, seed = 2)
  expect_identical(.Random.seed, before)
})

test_that("best_single_token within platform needs no token for an export that holds one channel", {
  nm <- c("aa_x", "aa_y", "zz_x", "zz_y")
  truth <- c("search_brand", "search_brand", "tv", "tv")
  b <- best_single_token(nm, truth, platform = c("search", "search", "tv_grp", "tv_grp"), min_docs = 2, restarts = 3)
  expect_equal(b$accuracy, 1)
})

test_that("the channels of each export are those of the Python campaign table", {
  src <- file.path(testthat::test_path(), "..", "..", "..", "..", "mixclass", "campaigns.py")
  skip_if_not(file.exists(src), "not in the repo checkout")
  x <- grep('^    "[a-z_]+": \\[', readLines(src), value = TRUE)
  quoted <- lapply(regmatches(x, gregexpr('"[a-z_]+"', x)), gsub, pattern = '"', replacement = "")
  py <- lapply(quoted, function(q) sort(q[-1]))
  names(py) <- vapply(quoted, `[`, "", 1)
  expect_equal(py[order(names(py))], lapply(PLATFORM_CHANNELS, sort)[order(names(PLATFORM_CHANNELS))])
})
