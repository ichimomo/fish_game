library(tidyverse)
library(ggthemes)
library(gridExtra)

# functions.R を読み込む（テストファイルから見て ../../functions.R）
source(testthat::test_path("..", "..", "functions.R"), encoding = "UTF-8")

# テスト用の共通パラメータ（global の R0 などには依存しない）
M_test  <- 0.3
nage_t  <- 5
h_test  <- 0.7
R0_test <- 100

test_that("get.SPR0 は年齢ごとの生存と成熟から計算される", {
  # M=0.3, 成熟は3歳以上（maa=c(0,0,1,1,1)）、体重は1
  S <- exp(-M_test)
  N <- c(1, S, S^2, S^3, S^3 * S / (1 - S))
  expected <- sum(N * c(0, 0, 1, 1, 1))
  expect_equal(get.SPR0(rep(M_test, 5), c(0, 0, 1, 1, 1), rep(1, 5)), expected)
})

test_that("get.ab.bh は SPR0 と S0 を正しく返し、BH の steepness を満たす", {
  biopars <- tibble(M = M_test, maa = c(0, 0, 1, 1, 1), waa = rep(1, 5))
  res <- get.ab.bh(h = h_test, R0 = R0_test, biopars = biopars)

  SPR0 <- get.SPR0(biopars$M, biopars$maa, biopars$waa)
  expect_equal(res$SPR0, SPR0)
  expect_equal(res$S0, R0_test * SPR0)
  expect_equal(res$a, 1 / (SPR0 * (1 - h_test) / (4 * h_test)))

  # steepness の定義：親魚量が S0 の20%のとき、加入は R0 の h 倍
  rec_at_20pct <- SRF_BH(x = 0.2 * res$S0, a = res$a, b = res$b)
  expect_equal(rec_at_20pct / R0_test, h_test, tolerance = 1e-8)
})

test_that("SRF_BH は原点を通り、単調増加で、上限 a/b に近づく", {
  a <- 2; b <- 0.5
  expect_equal(SRF_BH(0, a, b), 0)
  x <- seq(0, 100, by = 0.5)
  y <- SRF_BH(x, a, b)
  expect_true(all(diff(y) > 0))
  expect_equal(SRF_BH(1e9, a, b), a / b, tolerance = 1e-6)
})

test_that("pop_dyn（F=0・乱数なし）：年齢の加入・生存が式どおりになる", {
  init <- c(30, 20, 10, 5, 5)
  bh <- get.ab.bh(h = h_test, R0 = R0_test,
                  tibble(M = M_test, maa = c(0, 0, 1, 1, 1), waa = rep(1, 5)))[c("a", "b")]

  res <- pop_dyn(Fc = rep(0, 10), R0 = R0_test, M = M_test, nage = nage_t, nyear = 5,
                 init_number = init, sd = 0, interactive = FALSE)

  # 初年の値は初期値
  expect_equal(unname(res$nfish[, 1]), init)
  for (i in 2:5) {
    # 1歳以外は前年の生存（漁獲なし）
    expect_equal(res$nfish[2, i], res$nfish[1, i - 1] * exp(-M_test))
    expect_equal(res$nfish[3, i], res$nfish[2, i - 1] * exp(-M_test))
    # 1歳は同じ年の3歳以上の尾数から BH で決まる（pop_dyn の仕様）
    x <- sum(res$nfish[3:5, i])
    expect_equal(res$nfish[1, i], SRF_BH(x, bh$a, bh$b), tolerance = 1e-8)
  }
  # 漁獲なしなので漁獲尾数は0
  expect_true(all(res$catch_number == 0))
  # SSB と合計の定義
  expect_equal(res$ssb, colSums(res$nfish[-1:-2, ]))
  expect_equal(res$biom, colSums(res$nfish))
})

test_that("pop_dyn は同じ seed なら同じ結果になる", {
  args <- list(Fc = rep(0, 10), R0 = R0_test, M = M_test, nage = nage_t, nyear = 6,
               init_number = c(30, 20, 10, 5, 5), sd = 0.5, interactive = FALSE)
  a <- do.call(pop_dyn, c(args, list(seed = 123)))
  b <- do.call(pop_dyn, c(args, list(seed = 123)))
  expect_equal(a$nfish, b$nfish)
})

test_that("pop_dyn（対話モード）：指定した漁獲尾数が記録され、資源が減る", {
  given <- c(10, 5, 0, 0, 0, 0, 0, 0, 0)
  res <- pop_dyn(Fc = rep(0, 10), R0 = R0_test, M = M_test, nage = nage_t, nyear = 10,
                 init_number = c(30, 20, 10, 5, 5), interactive = TRUE,
                 shiny_mode = TRUE, seed = 1, xngrid = 15, yngrid = 8,
                 catch_number_given = c(given, NA))

  expect_equal(res$catch_number[1:9], given)
  expect_true(!is.null(res$g2))
  expect_true(!is.null(res$g3))
  # 漁獲した年の翌年は、漁獲なしの場合より資源が少ない
  no_catch <- pop_dyn(Fc = rep(0, 10), R0 = R0_test, M = M_test, nage = nage_t, nyear = 10,
                      init_number = c(30, 20, 10, 5, 5), interactive = TRUE,
                      shiny_mode = TRUE, seed = 1, xngrid = 15, yngrid = 8,
                      catch_number_given = rep(0, 10))
  expect_lt(res$biom[2], no_catch$biom[2])
})

test_that("pop_dyn（対話モード）：資源を超える漁獲は絶滅として途中で止まり、エラーにならない", {
  expect_no_error(
    res <- pop_dyn(Fc = rep(0, 10), R0 = R0_test, M = M_test, nage = nage_t, nyear = 10,
                   init_number = c(30, 20, 10, 5, 5), interactive = TRUE,
                   shiny_mode = TRUE, seed = 1, xngrid = 15, yngrid = 8,
                   catch_number_given = c(1000, rep(0, 8), NA))
  )
  # 漁獲の入力値は記録され、絶滅の判定で計算がそこで止まる（エラーにならないこと）
  expect_equal(res$catch_number[1], 1000)
})
