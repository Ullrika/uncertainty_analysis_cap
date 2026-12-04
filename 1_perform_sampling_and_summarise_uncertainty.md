# Uncertainty analysis: Exposure
Ullrika Sahlin and Kevin Wilson
2026-12-04

- [Uncertainty analysis](#uncertainty-analysis)
- [Quantity of interest](#quantity-of-interest)
- [Sampling-based derivation of uncertainty in a high percentile for
  portion
  size](#sampling-based-derivation-of-uncertainty-in-a-high-percentile-for-portion-size)
- [Select arfd 0.03](#select-arfd-003)
  - [Summarise uncertainty for 97.5](#summarise-uncertainty-for-975)
  - [Summarise uncertainty for 99](#summarise-uncertainty-for-99)
- [Select arfd 0.025](#select-arfd-0025)
  - [Summarise uncertainty for 97.5](#summarise-uncertainty-for-975-1)
  - [Summarise uncertainty for 99](#summarise-uncertainty-for-99-1)

``` r
# load packages
library(ggplot2)
library(readxl)
library(dplyr)
library(knitr)
library(patchwork)
#remotes::install_github("hughjonesd/ggmagnify")
library(ggmagnify)
```

## Uncertainty analysis

The uncertainty analysis consider the scenario for capsaicin
concentration for standard-sized portions in situations involving
accidental exposure to high levels of capsaicin through the usual diet.

In an ideal case, we would have consumption surveys covering the
European population, with large sample sizes to estimate the 99th
percentile. Instead the WG assess concentrations for which the acute
reference dose might be exceeded.

## Quantity of interest

The quantity of interest is a high concentration of CAP at eating
occasions across European population for different age groups

$aRfD \text{ mg/kg bw}$ is the acute reference dose that is the result
of the hazard characterisation

$bw_{age} \text{ kg}$ is the body weight

$X_{age} \text{ g/kg bw}$ is a random variable expressing portion sizes
in terms of g/kg bw for the age class

$xp_{age} \text{ g food}$ is the p-th percentile of portion sizes for
the age class $X_{age}$

$cp_{age} \text{ mg/g of food}$ is the capsaicin concentration in a
portion of $xp_{age}$ for the age group and is derived as follows

$$c^{p}_{age} \left( \frac{\text{mg}}{\text{kg food}}\right)  = \frac{aRfD}{x^p_{age} } \left( \frac{\text{mg/kg bw}}{\text{g food/kg bw} }\right) 1000 = \frac{aRfD}{x^p_{age}/1000 } \left( \frac{\text{mg/kg bw}}{\text{kg food/kg bw} }\right)$$

The quantity of interest is $c^p_{age}$ (the CAP concentration derived
for the pth percentile of portion sizes) for two choices of p, 97.5% and
99% of portion sizes.

The assessment of the concentration, depends on the portion size. For
each combination of age group and food type, the WG derived highest
percentiles that can be reliably estimated when applying the following
minimum number of eating occasions for each percentile:

- 5 eating occasions for the P50

- 11 eating occasions for the P75

- 29 eating occasions for the P90

- 59 eating occasions for the P95

- 119 eating occasions for the P97.5

- 299 eating occasions for P99

This approach result in different percentiles, where portion size is
given a lower value (less conservative) if sample size is small (more
uncertain).

## Sampling-based derivation of uncertainty in a high percentile for portion size

Uncertainty due to small sample size were here considered by sampling
data with replacement (also known as bootstrapping) and performing the
derivation of the percentiles. This results in a sampling-based
distribution for uncertainty in high percentiles.

Data on portion sizes have been extracted from CDB (see opinion)

``` r
food_types = c("chilli","noodles","chips","sauces")
df_all <- do.call("rbind",lapply(food_types,function(j){
df <- read_excel("data/CDB_extraction_nov2026.xlsx", 
    sheet = j)
df$food = j
return(df)
})) 
age <- unique(df_all$AGECLASS_L2)

# remove the infants and remove tabasco
df_all <- df_all %>%
  filter(AGECLASS_L2!=age[8]) %>%
  filter(AGECLASS_L2!=age[9]) %>%
  filter(BASICFOODEX2!="Tabasco sauce")

# merge elderly and very elderly
df_all$AGECLASS_L2[df_all$AGECLASS_L2=="Very elderly"] = "Elderly"

age <- unique(df_all$AGECLASS_L2)
save(age,file="age.Rdata")
```

For each age group and food type, sample from data on portion sizes with
replacement 10 000 iterations and derive the empirical distribution

For each empirical distribution, derive the 95th, 97.5th and 99th
percentiles

For each percentile, the 10 000 samples are considered to be a sample
representing uncertainty in the estimate of the percentile.

Summarise uncertainty in each percentile, using a median or 90%
quantile.

For visualisation, we generate plots showing histogram for raw data, the
sampling-based 2 dimensional distribution, and uncertainty in selected
percentiles

``` r
## code to generate plots showing histogram, sampling-based 2 dimensional distribution and uncertainty in selection of percentiles
do_2dnplot_2 <- function(food_cat,age_cat){
  
df_x <- df_all %>% 
  filter(food == food_cat)  %>%
  filter(AGECLASS_L2 == age_cat)


niter = 10^4

df_draws <- do.call('rbind',lapply(1:10,function(j){
data.frame(iter=j,
  x=sample(df_x$AMOUNTFOODBW,replace=TRUE))
}))

q_prob_vals = c(0.95,0.975,0.99)
df_sim <- do.call('rbind',lapply(q_prob_vals,function(j){
data.frame(q_prob=j,
           x=replicate(niter,quantile(sample(df_x$AMOUNTFOODBW,replace=TRUE),prob = j))#,
    )
})) 

save(df_sim,file=paste0("output/df_sim_2_",df_x$food[1],"_",df_x$AGECLASS_L2[1],".Rdata"))

df_q <- df_sim %>% group_by(q_prob) %>%
summarise(
    q01   = quantile(x, 0.01, na.rm = TRUE),
    q25  = quantile(x, 0.25, na.rm = TRUE),
    q50  = quantile(x, 0.50, na.rm = TRUE),
    q75  = quantile(x, 0.75, na.rm = TRUE),
    q99 = quantile(x, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

dd <- density(df_x$AMOUNTFOODBW)
max_dens <- max(dd$y)

p1 <- ggplot(df_x, aes(x=AMOUNTFOODBW)) +
  geom_histogram(aes(y = after_stat(density)/max_dens),
                 bins = 30,
                 fill = "lightblue",
                 color = "white") +
  stat_ecdf(data=df_draws, aes(x=x, group=iter), color="red", alpha = 0.2) +
  stat_ecdf(color = "brown", linewidth = 0.5) +
  labs(
    title = paste("Portion sizes of",df_x$food[1],"for",df_x$AGECLASS_L2[1]),
    subtitle = paste0("data (n=",nrow(df_x),") and 2d distribution"),
    x = "g per portion",
    y = "PDF / CDF"
  ) +
  theme_minimal() +
  # first
  annotate("line",x = c(df_q$q01[1], df_q$q99[1]),
                y = rep(df_q$q_prob[1],2),col="darkgreen", linewidth=1) +
  geom_rect(aes(xmin = df_q$q25[1], xmax = df_q$q75[1],
                   ymin = df_q$q_prob[1]-0.005, ymax = df_q$q_prob[1]+0.005),fill = "lightgreen") +
  annotate("line",x = c(df_q$q50[1], df_q$q50[1]),
                y = c(df_q$q_prob[1]-0.005, df_q$q_prob[1]+0.005), col = "black") +
  # second
   annotate("line",x = c(df_q$q01[2], df_q$q99[2]),
                y = rep(df_q$q_prob[2],2),col="darkgreen", linewidth=1) +
  geom_rect(aes(xmin = df_q$q25[2], xmax = df_q$q75[2],
                   ymin = df_q$q_prob[2]-0.005, ymax = df_q$q_prob[2]+0.005),fill = "lightgreen") +
  annotate("line",x = c(df_q$q50[2], df_q$q50[2]),
                y = c(df_q$q_prob[2]-0.005, df_q$q_prob[2]+0.005), col = "black") +
  # third
   annotate("line",x = c(df_q$q01[3], df_q$q99[3]),
                y = rep(df_q$q_prob[3],2),col="darkgreen", linewidth=1) +
  geom_rect(aes(xmin = df_q$q25[3], xmax = df_q$q75[3],
                   ymin = df_q$q_prob[3]-0.005, ymax = df_q$q_prob[3]+0.005),fill = "lightgreen") +
  annotate("line",x = c(df_q$q50[3], df_q$q50[3]),
                y = c(df_q$q_prob[3]-0.005, df_q$q_prob[3]+0.005), col = "black") +
# zoom thing
  geom_magnify(
    from=c(xmin = min(df_q$q01)*0.9, xmax = max(df_q$q99)*1.1, ymin = df_q$q_prob[1]-0.05, ymax = 1), 
               to =c(mean(df_q$q50),max(df_x$AMOUNTFOODBW),0.1,df_q$q_prob[1]-0.2)) +
  annotate("point",x=max(df_x$AMOUNTFOODBW),y=0,shape=4,col="blue",size=2) #+
#  xlim(0,max(df_x$AMOUNTFOODBW)*1.02)


p2 <- ggplot(df_sim,aes(y=paste0(100*q_prob,"%"),x=x)) +
  geom_segment(data=df_q, aes(x = q01, xend = q99, y = paste0(100*q_prob,"%")), col = "darkgreen", linewidth = 2) + 
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightgreen",
               whisker.colour = "darkgreen",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(subtitle = paste0("with percentiles ",paste0(" P",q_prob_vals[1]*100),",",
                  paste0(" P",q_prob_vals[2]*100)," and",
                  paste0(" P",q_prob_vals[3]*100)),
  y="percentile", x="g per portion") +
  theme_minimal()

p3 <- p1|p2

ggsave(plot=p3,filename=paste0("img/portion_size_2_",df_x$food[1],"_",df_x$AGECLASS_L2[1],".png"), width = 7, height = 5)

return(data.frame(df_q,age=age_cat,food=food_cat,n=nrow(df_x)))
}
```

``` r
# Code to generate plots showing histogram, sampling-based 2 dimensional distribution and uncertinty in selection of percentiles
df_all_sim <- lapply(age,function(age_cat){
lapply(food_types,function(food_cat){
  do_2dnplot_2(food_cat,age_cat=age_cat)})
})


save(df_all_sim,file="output/df_all_sim_2.Rdata")
```

``` r
# Save the 97.5th percentile

df_selp_975 <- do.call("rbind",lapply(age,function(age_cat){
do.call('rbind',lapply(food_types,function(food){
load(file=paste0("output/df_sim_2_",food,"_",age_cat,".Rdata"))
df <- df_sim %>% filter(q_prob==0.975)
df$food <- food
df$age <- age_cat
ai = which(age_cat==age)
fi = which(food==food_types)
df$n <- df_all_sim[[ai]][[fi]]$n[1]
return(df)
}))
}))

# Save the 99th percentile

df_selp_99 <- do.call("rbind",lapply(age,function(age_cat){
do.call('rbind',lapply(food_types,function(food){
load(file=paste0("output/df_sim_2_",food,"_",age_cat,".Rdata"))
df <- df_sim %>% filter(q_prob==0.99)
df$food <- food
df$age <- age_cat
ai = which(age_cat==age)
fi = which(food==food_types)
df$n <- df_all_sim[[ai]][[fi]]$n[1]
return(df)
}))
}))
```

# Select arfd 0.03

``` r
# set the value of the acute reference dose
aRfD = 0.03
#aRfD = 0.025 #after adjusting for additional uncertainty in hazard assessment
```

``` r
df_selp_975$conc <- aRfD/df_selp_975$x*1000

df_q_port_975 <- df_selp_975 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01   = quantile(x, 0.01, na.rm = TRUE),
    q25  = quantile(x, 0.25, na.rm = TRUE),
    q50  = quantile(x, 0.50, na.rm = TRUE),
    q75  = quantile(x, 0.75, na.rm = TRUE),
    q99 = quantile(x, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

df_q_conc_975 <- df_selp_975 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01  = quantile(conc, 0.01, na.rm = TRUE),
    q25  = quantile(conc, 0.25, na.rm = TRUE),
    q50  = quantile(conc, 0.50, na.rm = TRUE),
    q75  = quantile(conc, 0.75, na.rm = TRUE),
    q99 = quantile(conc, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

save(df_selp_975,file=paste0("output/df_selp_975_",aRfD,".Rdata"))
```

``` r
df_selp_99$conc <- aRfD/df_selp_99$x*1000

df_q_port_99 <- df_selp_99 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01   = quantile(x, 0.01, na.rm = TRUE),
    q25  = quantile(x, 0.25, na.rm = TRUE),
    q50  = quantile(x, 0.50, na.rm = TRUE),
    q75  = quantile(x, 0.75, na.rm = TRUE),
    q99 = quantile(x, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

df_q_conc_99 <- df_selp_99 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01  = quantile(conc, 0.01, na.rm = TRUE),
    q25  = quantile(conc, 0.25, na.rm = TRUE),
    q50  = quantile(conc, 0.50, na.rm = TRUE),
    q75  = quantile(conc, 0.75, na.rm = TRUE),
    q99 = quantile(conc, 0.99, na.rm = TRUE),
    .groups = "drop"
  )
save(df_selp_99,file=paste0("output/df_selp_99_",aRfD,".Rdata"))
```

``` r
# set order of age classes (for plotting)
ageorder = age[c(6,5,3,2,1,4)]
```

## Summarise uncertainty for 97.5

``` r
df_selp <- df_selp_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_port <- df_q_port_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc <- df_q_conc_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc$place = 40
#df_q_conc$place[df_q_conc$q99>40] = 5
#df_selp$age <- factor(x=df_selp$age,levels=age[c(7,5,3,2,1,4,6)],ordered=TRUE)

p4 <- df_selp %>% filter(food!="chilli") %>%
  ggplot(aes(y=food,x=x)) +
  geom_segment(data=df_q_port, 
               aes(x = q01, xend = q99, y = food), col = "darkgreen", linewidth = 2) + 
  geom_text(data=df_q_port,aes(x=max(df_selp$x),y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightgreen",
               whisker.colour = "darkgreen",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in a high portion size",subtitle="97.5th percentile",
  y="food type", x="g per portion and body weight") +
 # theme_minimal() +
  facet_wrap(~age)

ggsave(p4,filename="img/prop_2_975.png")
```

    Saving 7 x 5 in image

``` r
p5 <- df_selp %>% filter(food!="chilli") %>%
ggplot(aes(y=food,x=conc)) +
  geom_segment(data=df_q_conc %>% filter(food!="chilli"), aes(x = q01, xend = q99, y = food), col = "darkblue", linewidth = 2) + 
  geom_text(data=df_q_conc%>% filter(food!="chilli"),aes(x=place,y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightblue",
               whisker.colour = "darkblue",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in capsaisin concentration",
       subtitle = paste0("corresponding to an aRfD = ",aRfD," for a high portion size"),
  y="food type", x="concentration mg/kg food") +
 # theme_minimal() +
  facet_wrap(~age) 


ggsave(p5,filename=paste0("img/conc_2_975_",aRfD,".png"))
```

    Saving 7 x 5 in image

``` r
# Save summaries of uncertainty into csv files
write.csv(df_q_port_975,file="output/df_q_port_2_975.csv")
write.csv(df_q_conc_975,file=paste0("output/df_q_conc_2_975_",aRfD,".csv"))
```

## Summarise uncertainty for 99

``` r
df_selp <- df_selp_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_port <- df_q_port_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc <- df_q_conc_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc$place = 40
df_q_conc$place[df_q_conc$q99>40] = 5
#df_selp$age <- factor(x=df_selp$age,levels=age[c(7,5,3,2,1,4,6)],ordered=TRUE)

p4 <- df_selp %>% filter(food!="chilli") %>%
  ggplot(aes(y=food,x=x)) +
  geom_segment(data=df_q_port, 
               aes(x = q01, xend = q99, y = food), col = "darkgreen", linewidth = 2) + 
  geom_text(data=df_q_port,aes(x=max(df_selp$x),y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightgreen",
               whisker.colour = "darkgreen",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in a high portion size",subtitle="99th percentile",
  y="food type", x="g per portion and body weight") +
 # theme_minimal() +
  facet_wrap(~age)

ggsave(p4,filename="img/prop_2_99.png")
```

    Saving 7 x 5 in image

``` r
p5 <- df_selp %>% filter(food!="chilli") %>%
ggplot(aes(y=food,x=conc)) +
  geom_segment(data=df_q_conc %>% filter(food!="chilli"), aes(x = q01, xend = q99, y = food), col = "darkblue", linewidth = 2) + 
  geom_text(data=df_q_conc%>% filter(food!="chilli"),aes(x=place,y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightblue",
               whisker.colour = "darkblue",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in capsaisin concentration",
       subtitle = paste0("corresponding to an aRfD = ",aRfD," for a high portion size"),
  y="food type", x="concentration mg/kg food") +
 # theme_minimal() +
  facet_wrap(~age) 


ggsave(p5,filename=paste0("img/conc_2_99_",aRfD,".png"))
```

    Saving 7 x 5 in image

``` r
# save summaries into file
write.csv(df_q_port_99,file="output/df_q_port_2_99.csv")
write.csv(df_q_conc_99,file=paste0("output/df_q_conc_2_99_",aRfD,".csv"))
```

# Select arfd 0.025

``` r
# set the value of the acute reference dose
aRfD = 0.025 #after adjusting for additional uncertainty in hazard assessment
```

``` r
df_selp_975$conc <- aRfD/df_selp_975$x*1000

df_q_port_975 <- df_selp_975 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01   = quantile(x, 0.01, na.rm = TRUE),
    q25  = quantile(x, 0.25, na.rm = TRUE),
    q50  = quantile(x, 0.50, na.rm = TRUE),
    q75  = quantile(x, 0.75, na.rm = TRUE),
    q99 = quantile(x, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

df_q_conc_975 <- df_selp_975 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01  = quantile(conc, 0.01, na.rm = TRUE),
    q25  = quantile(conc, 0.25, na.rm = TRUE),
    q50  = quantile(conc, 0.50, na.rm = TRUE),
    q75  = quantile(conc, 0.75, na.rm = TRUE),
    q99 = quantile(conc, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

save(df_selp_975,file=paste0("output/df_selp_975_",aRfD,".Rdata"))
```

``` r
df_selp_99$conc <- aRfD/df_selp_99$x*1000

df_q_port_99 <- df_selp_99 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01   = quantile(x, 0.01, na.rm = TRUE),
    q25  = quantile(x, 0.25, na.rm = TRUE),
    q50  = quantile(x, 0.50, na.rm = TRUE),
    q75  = quantile(x, 0.75, na.rm = TRUE),
    q99 = quantile(x, 0.99, na.rm = TRUE),
    .groups = "drop"
  )

df_q_conc_99 <- df_selp_99 %>% group_by(food,age) %>%
summarise(
    n = mean(n),
    q01  = quantile(conc, 0.01, na.rm = TRUE),
    q25  = quantile(conc, 0.25, na.rm = TRUE),
    q50  = quantile(conc, 0.50, na.rm = TRUE),
    q75  = quantile(conc, 0.75, na.rm = TRUE),
    q99 = quantile(conc, 0.99, na.rm = TRUE),
    .groups = "drop"
  )
save(df_selp_99,file=paste0("output/df_selp_99_",aRfD,".Rdata"))
```

## Summarise uncertainty for 97.5

``` r
df_selp <- df_selp_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_port <- df_q_port_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc <- df_q_conc_975 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc$place = 40
df_q_conc$place[df_q_conc$q99>40] = 5
#df_selp$age <- factor(x=df_selp$age,levels=age[c(7,5,3,2,1,4,6)],ordered=TRUE)

p5 <- df_selp %>% filter(food!="chilli") %>%
ggplot(aes(y=food,x=conc)) +
  geom_segment(data=df_q_conc %>% filter(food!="chilli"), aes(x = q01, xend = q99, y = food), col = "darkblue", linewidth = 2) + 
  geom_text(data=df_q_conc%>% filter(food!="chilli"),aes(x=place,y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightblue",
               whisker.colour = "darkblue",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in capsaisin concentration",
       subtitle = paste0("corresponding to an aRfD = ",aRfD," for a high portion size"),
  y="food type", x="concentration mg/kg food") +
 # theme_minimal() +
  facet_wrap(~age) 


ggsave(p5,filename=paste0("img/conc_2_975_",aRfD,".png"))
```

    Saving 7 x 5 in image

``` r
# Save summaries of uncertainty into csv files
write.csv(df_q_conc_975,file=paste0("output/df_q_conc_2_975_",aRfD,".csv"))
```

## Summarise uncertainty for 99

``` r
df_selp <- df_selp_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_port <- df_q_port_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc <- df_q_conc_99 %>%
  mutate(age = factor(age, levels=ageorder))
df_q_conc$place = 40
df_q_conc$place[df_q_conc$q99>40] = 5
#df_selp$age <- factor(x=df_selp$age,levels=age[c(7,5,3,2,1,4,6)],ordered=TRUE)

p5 <- df_selp %>% filter(food!="chilli") %>%
ggplot(aes(y=food,x=conc)) +
  geom_segment(data=df_q_conc %>% filter(food!="chilli"), aes(x = q01, xend = q99, y = food), col = "darkblue", linewidth = 2) + 
  geom_text(data=df_q_conc%>% filter(food!="chilli"),aes(x=place,y=food,label=n),size = 2) +
  xlim(0,NA) +
  geom_boxplot(coef=0,outliers=FALSE,
               fill="lightblue",
               whisker.colour = "darkblue",
               whisker.linewidth = 2,
               median.colour="black") + 
  labs(title="Uncertainty in capsaisin concentration",
       subtitle = paste0("corresponding to an aRfD = ",aRfD," for a high portion size"),
  y="food type", x="concentration mg/kg food") +
 # theme_minimal() +
  facet_wrap(~age) 


ggsave(p5,filename=paste0("img/conc_2_99_",aRfD,".png"))
```

    Saving 7 x 5 in image

``` r
# save summaries into file
write.csv(df_q_conc_99,file=paste0("output/df_q_conc_2_99_",aRfD,".csv"))
```
