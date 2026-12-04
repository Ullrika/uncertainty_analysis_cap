# Aggregation of Delphi for EKE on ARfD
Ullrika Sahlin and Kevin Wilson
2026-12-04

- [Fit distribution to experts judgements from second round of
  Delphi](#fit-distribution-to-experts-judgements-from-second-round-of-delphi)
- [Prepare for plotting individual
  distributions](#prepare-for-plotting-individual-distributions)
- [Aggregate by linear pooling](#aggregate-by-linear-pooling)
- [Plot PDF lognormal with linear
  pool](#plot-pdf-lognormal-with-linear-pool)
- [Plot CDF lognormal with linear
  pool](#plot-cdf-lognormal-with-linear-pool)
- [Derive P10](#derive-p10)
- [Derive prob \> 0.03](#derive-prob--003)

``` r
library(ggplot2)
library(dplyr)
library(SHELF)
```

## Fit distribution to experts judgements from second round of Delphi

Experts make judgement on

- $p$: the probability that the ARfD will exceed 0.03

- $x_{.1}$: the 10th percentile (P10)

For each expert (except for B) we find mean and standard deviation of
the corresponding lognormal distribution as follows

$$\sigma = \frac{\log x_{.1}- \log 0.03}{z_{.1}-z_{1-p}}$$
$$\mu = \log x_{.1}-\sigma z_{.1} $$

``` r
df <- data.frame(expert = LETTERS[1:6],
           pabove03 = c(0.65, 0.9, 0.7,0.85,0.85,0.4),# individual estimates
           xp = rep(0.03,6),
           P10 = c(0.025,0.03,0.01,0.025,0.025,0.025),# individual estimates
           pbelowP10 = rep(0.1,6)) %>%
  mutate(logx = log(P10)) %>% # transform to log scale
  # find standard deviation and mean of corresponding normal distribution
  mutate(sigma = (logx - log(0.03))/(qnorm(0.1)-qnorm(1-pabove03)))%>% 
  mutate(mu=logx-sigma*qnorm(0.1)) 

df 
```

      expert pabove03   xp   P10 pbelowP10      logx     sigma        mu
    1      A     0.65 0.03 0.025       0.1 -3.688879 0.2034314 -3.428172
    2      B     0.90 0.03 0.030       0.1 -3.506558       NaN       NaN
    3      C     0.70 0.03 0.010       0.1 -4.605170 1.4509817 -2.745662
    4      D     0.85 0.03 0.025       0.1 -3.688879 0.7438108 -2.735648
    5      E     0.85 0.03 0.025       0.1 -3.688879 0.7438108 -2.735648
    6      F     0.40 0.03 0.025       0.1 -3.688879 0.1187841 -3.536652

## Prepare for plotting individual distributions

``` r
pars <- df[,c("expert","mu","sigma")] %>%
  filter(expert != "B")

#df_plot <- do.call('rbind',lapply(1:nrow(pars),function(j){
#  pp=ppoints(200)
#  x=qnorm(pp,pars$mu[j],pars$sigma[j])
#  data.frame(cdf=pp,x=x,pdf=dnorm(x,pars$mu[j],pars$sigma[j]),expert = pars$expert[j])
#}))

df_log_plot <- do.call('rbind',lapply(1:nrow(pars),function(j){
  pp=ppoints(200)
  x=qlnorm(pp,pars$mu[j],pars$sigma[j])
  data.frame(cdf=pp,x=x,pdf=dlnorm(x,pars$mu[j],pars$sigma[j]),expert = pars$expert[j])
}))
```

## Aggregate by linear pooling

``` r
# get quantiles for fitting in SHELF to allow using functions in SHELF
p = c(0.01,0.25,0.5,0.75,0.99)
df_toshelf <- do.call('cbind',lapply(1:5, function(j){
  x = qlnorm(p,pars$mu[j],pars$sigma[j])
  data.frame(x=x)
}))

# fit one lognormal per expert (except B)
fit <- fitdist(vals = as.matrix(df_toshelf), probs = p, expertnames = pars$expert,lower = 0)

lp_lnorm <- linearPoolDensity(fit,d = "lognormal", nx = 200, xl = 0, xu = 0.25)

lp_lnorm <- as.data.frame(lp_lnorm)

lp_lnorm$cdf <- plinearpool(fit,x = lp_lnorm$x, d = "lognormal", w = c(1,1,1,0.5,1)) # 0.5 is the weight for expert E, that provided judgements with bounds. Weights are scaled to sum to one

#ggplot(lp_lnorm,aes(x=x,y=f)) +
#  geom_line()

#ggplot(lp_lnorm,aes(x=x,y=cdf)) +
#  geom_line()
```

## Plot PDF lognormal with linear pool

Lognormal distributions fitted to expert A, C, D, E (lower bound) and F.
Note that D and E (lower bound) are identical. Linear pool is shown as a
dashed line.

``` r
df_log_plot %>%
 ggplot(aes(x=x,y=pdf,col=expert)) +
    xlim(0,0.08) +
  geom_line() +
  geom_line(data=lp_lnorm, aes(x=x,y=f), col = "black", linewidth = 1.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.03,col="blue",linetype = "dotted") +
    ylab("density") +
    xlab("ARfD") +
    theme_minimal() 
```

![](1_aggregation_EKE_arfd_files/figure-commonmark/unnamed-chunk-5-1.png)

``` r
ggsave(filename = "img/pdf_lp_lognormal.png")
```

``` r
df_log_plot %>%
 ggplot(aes(x=x,y=pdf,col=expert)) +
    xlim(0,0.08) +
  geom_line() +
   geom_line(data=lp_lnorm, aes(x=x,y=f), col = "black", linewidth = 1.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.03,col="blue",linetype = "dotted") +
    ylab("probability") +
    xlab("ARfD") +
    theme_minimal() +
  facet_wrap(~expert)
```

![](1_aggregation_EKE_arfd_files/figure-commonmark/unnamed-chunk-6-1.png)

``` r
ggsave(filename = "img/pdf_lp_lognormal_facet.png")
```

## Plot CDF lognormal with linear pool

Lognormal distributions fitted to expert A, C, D, E (lower bound) and F.
Note that D and E (lower bound) are identical. Linear pool is shown as a
dashed line. The cumulative distribution functions are shown together
with the judgments probability-quantile pairs. Note that the judgment of
expert B and expert E (upper bound) are identical.

``` r
df_log_plot %>%
 ggplot(aes(x=x,y=cdf,col=expert)) +
    xlim(0,0.08) +
  geom_line() +
  geom_point(data=df,aes(x=P10,y=pbelowP10), size = 2) +
  geom_point(data=df,aes(x=xp,y=1-pabove03), size = 2) +
  geom_line(data=lp_lnorm, aes(x=x,y=cdf), col = "black", linewidth = 1.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.03,col="blue",linetype = "dotted") +
    ylab("probability") +
    xlab("ARfD") +
    theme_minimal() 
```

![](1_aggregation_EKE_arfd_files/figure-commonmark/unnamed-chunk-7-1.png)

``` r
ggsave(filename = "img/cdf_lp_lognormal.png")
```

``` r
df_log_plot %>%
 ggplot(aes(x=x,y=cdf,col=expert)) +
    xlim(0,0.08) +
  geom_line() +
  geom_point(data=df,aes(x=P10,y=pbelowP10), size = 2) +
  geom_point(data=df,aes(x=xp,y=1-pabove03), size = 2) +
  geom_line(data=lp_lnorm, aes(x=x,y=cdf), col = "black", linewidth = 1.2, linetype = "dashed", alpha = 0.6) +
  geom_vline(xintercept = 0.03,col="blue",linetype = "dotted") +
    ylab("probability") +
    xlab("ARfD") +
    theme_minimal() +
  facet_wrap(~expert)
```

![](1_aggregation_EKE_arfd_files/figure-commonmark/unnamed-chunk-8-1.png)

``` r
ggsave(filename = "img/cdf_lp_lognormal_facet.png")
```

## Derive P10

The group judgement for P10 is

$$\frac{4.5 \cdot x^{lp}_{.1} + 1.5 \cdot0.03}{6}$$

``` r
# P10 from pooled distribution
#qlinearpool(fit,q = 0.1, d = "lognormal")

# P10 from pooled distribution with weights
#qlinearpool(fit,q = 0.1, d = "lognormal", w = c(1,1,1,0.5,1))

# P10 from pooled distribution with weights combined with 0.03 (expert B and upper bound expert E)
(4.5*qlinearpool(fit,q = 0.1, d = "lognormal", w = c(1,1,1,0.5,1)) + 1.5*0.03)/6
```

    [1] 0.024962

## Derive prob \> 0.03

The group judgement for P(ARfD) \> 0.03 is

$$\frac{4.5 \cdot p^{lp} + 1.5 \cdot 90\%}{6}$$

``` r
# probability > 0.03 from pooled distribution
#1-plinearpool(fit,x = 0.03, d = "lognormal")

# probability > 0.03 from pooled distribution with weight
#1-plinearpool(fit,x = 0.03, d = "lognormal", w = c(1,1,1,0.5,1))

# probability > 0.03 from pooled distribution with weight combined with 90% (expert B and upper bound expert E)
(4.5*100*(1-plinearpool(fit,x = 0.03, d = "lognormal", w = c(1,1,1,0.5,1))) + 1.5*90)/6
```

    [1] 72.91635
