## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5,
  fig.align = "center"
)

## ----library------------------------------------------------------------------
library(betaregscale)

## ----sim----------------------------------------------------------------------
d <- expand.grid(visit = 1:4, id = 1:30)
d$tc <- (d$visit - 2.5) / 1.5
d$trt <- as.integer(d$id %% 2 == 0)
set.seed(7)
s <- brsmm_sim(~ tc + trt, random = ~ 1 + tc | id, data = d,
               beta = c(-0.3, -0.4, -0.5), phi = qlogis(0.15),
               re_sd = c(0.8, 0.3), re_cor = 0.3, ncuts = 10)
head(s)
attr(s, "truth")$par

## ----fit----------------------------------------------------------------------
fit_ri <- brsmm(y ~ tc + trt, random = ~ 1 | id, data = s)
fit_rs <- brsmm(y ~ tc + trt, random = ~ 1 + tc | id, data = s)
summary(fit_rs)

## ----methods------------------------------------------------------------------
fit_aghq <- brsmm(y ~ tc + trt, random = ~ 1 | id, data = s,
                  int_method = "aghq", n_points = 7)
fit_qmc <- brsmm(y ~ tc + trt, random = ~ 1 | id, data = s,
                 int_method = "qmc", qmc_points = 256)
round(cbind(laplace = c(coef(fit_ri), logLik = logLik(fit_ri)),
            aghq = c(coef(fit_aghq), logLik = logLik(fit_aghq)),
            qmc = c(coef(fit_qmc), logLik = logLik(fit_qmc))), 4)

## ----ranef--------------------------------------------------------------------
head(ranef(fit_rs))
fit_rs$random$D

## ----re-study-----------------------------------------------------------------
brsmm_re_study(fit_rs)

## ----re-plot, fig.height = 4--------------------------------------------------
autoplot.brsmm(fit_rs, type = "ranef_caterpillar")

## ----anova--------------------------------------------------------------------
fit_0 <- brs(y ~ tc + trt, data = s)
anova(fit_0, fit_ri, fit_rs)

## ----ic-----------------------------------------------------------------------
AIC(fit_0, fit_ri, fit_rs)
BIC(fit_ri, fit_rs)
BIC(fit_ri, fit_rs, n = "groups")

## ----predict------------------------------------------------------------------
nd <- data.frame(tc = 0, trt = 1, id = c(1, 999))
predict(fit_ri, newdata = nd, type = "expected_score")

## ----marginal-----------------------------------------------------------------
nd <- data.frame(tc = c(-1, 1), trt = 1)
brs_marginal(fit_ri, nd, type = "expected_score")
brs_marginal(fit_ri, nd, type = "expected_score", conditional = TRUE)

## ----marginal-contrast--------------------------------------------------------
brs_marginal(fit_ri, nd, type = "exceed", k = 5, contrast = c(2, 1))

## ----residuals----------------------------------------------------------------
set.seed(1)
res <- sapply(c("conditional", "marginal", "posterior"), function(r)
  residuals(fit_ri, type = "rqr", re = r))
round(rbind(mean = colMeans(res), sd = apply(res, 2, sd)), 3)

## ----cv-----------------------------------------------------------------------
cv_ri <- brsmm_cv(y ~ tc + trt, random = ~ 1 | id, data = s, k = 3, seed = 1)
cv_ri
folds <- attr(cv_ri, "folds")[[1]]
cv_rs <- brsmm_cv(y ~ tc + trt, random = ~ 1 + tc | id, data = s,
                  folds = folds)
c(ri = attr(cv_ri, "log_score"), rs = attr(cv_rs, "log_score"))

## ----simulate-----------------------------------------------------------------
sims <- simulate(fit_ri, nsim = 50, seed = 1)
obs <- c(p0 = mean(s$y == 0), p10 = mean(s$y == 10))
sim_p <- rbind(p0 = colMeans(sims == 0), p10 = colMeans(sims == 10))
cbind(observed = obs, t(apply(sim_p, 1, quantile, c(0.05, 0.95))))

