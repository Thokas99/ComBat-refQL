# Each variant takes a draw and returns adjusted counts.
for (file in c("prior", "transport", "floor", "limited"))
  source(file.path("validation/benchmark/prototypes", paste0(file, ".R")))
staged <- function(change) function(d)
  combat_adjust(change(combat_fit(combat_prepare(d$counts, d$batch, d$group))))@counts
variants <- list(
  current = staged(identity),
  mix = staged(function(m) prior_model(m)),
  bins = staged(function(m) prior_model(m, mix = FALSE, bins = 8L)),
  mixbins = staged(function(m) prior_model(m, bins = 8L)),
  gauss = staged(function(m) prior_model(m, mix = FALSE)),
  bins_t = staged(function(m) prior_model(m, mix = FALSE, bins = 8L, tail = TRUE)),
  binmean = staged(function(m) prior_model(m, mix = FALSE, bins = 8L, pool_cov = TRUE)),
  binmean_t = staged(function(m)
    prior_model(m, mix = FALSE, bins = 8L, pool_cov = TRUE, tail = TRUE)),
  transport = staged(transport_model),
  lfloor3 = staged(function(m) limited_floor(m, 3, 0.03)),
  lfloor1 = staged(function(m) limited_floor(m, 1, 0.03)),
  limit003 = staged(function(m) limited_model(m, 0.03)),
  limit01 = staged(function(m) limited_model(m, 0.1)),
  limit03 = staged(function(m) limited_model(m, 0.3)),
  limit1 = staged(function(m) limited_model(m, 1)),
  floor1 = staged(function(m) floor_model(m, 1)),
  floor3 = staged(function(m) floor_model(m, 3)),
  floor10 = staged(function(m) floor_model(m, 10)),
  nowiden = staged(function(m) { m$uncertainty[] <- 1; m }))
