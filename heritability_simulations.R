 "Made of genes or made of stories? Missing heritability and bias"
# Code and logbook

#install.packages("dplyr")
#install.packages("broom")
#install.packages("purrr")
#install.packages("mvtnorm")
#install.packages("ggplot2")
#install.packages("cowplot")
#install.packages("tidyr")
#install.packages("AER")
#install.packages("forcats")

library(dplyr)
library(broom)
library(purrr)
library(mvtnorm)
library(ggplot2)
library(tidyr)
library(forcats)


set.seed(1111)




###############################################################################
## Some genereal functions used everywhere
normalize_x <- function(x_) {(x_ - min(x_))/(max(x_) - min(x_))}
inflate_x <- function(x_, base_) {100*x_/base_ - 100}


run_model1 <- function(df) { ## same as Akim
  lm(Outcome ~ PGScore + E, df) ## estimation is done over observed
}

get_rsquared1 <- function(ml) {
  glance(ml)$r.squared[[1]]
}

get_pgscore_beta1 <- function(ml) {
  tidy(ml)[[2, 2]]
}

get_e_beta1 <- function(ml) {
  tidy(ml)[[3, 2]]
}



######################### Section 1 #######################################################################################
# -- Trait continuous
# -- Trait follows normality assumptions in population (no stratification, etc.)
# -- Samples can be biased.
###########################################################################################################################


###############################################################################
### Scenario 0: Y = G + E (everything observed)
### Confounding (G-E) and unbiased samples vs No confounding and biased samples
###############################################################################
## 1.0: Anscombe quartet
## aim: convey how bias/confounding affects h2 in a more direct manner
sim_cont0 <- function(r, h2_g, n=1e6){
  h2_e <- 1 - h2_g
  r_cov <- r*(h2_g^.5)*(h2_e^.5) ## adjustment: non-diagonals are cov, not corr
  sigma <- matrix(c(h2_g, r_cov,
                    r_cov, h2_e), nrow = 2)
  X <- rmvnorm(n, c(0,0), sigma)
  G <- X[,1]
  eta <- X[,2]
  Y <- G + eta
  tibble(G = G,
         E = eta,
         Trait = Y)
}

run_model0 <- function(df){
  lm( Trait ~ G, df )
}


get_h2 <- function(ml) {round(summary(ml)$r.squared,4)}

## we want same h2, but different samples


get_samp_rand <- function(df, n=1e3){ 
  sample_n(df,n)
}

get_samp_curv <- function(df, n=1e3){
  p_sample <- dnorm(df$Trait)^.5
  sample_n(df, n, prob=p_sample)
}

get_samp_yrare_right <- function(df, q=.9999, n=1e3){
  y_scaled <- normalize_x(df$Trait) ## sampling over Outcome, normalized here
  p_sample <- dbeta(y_scaled,5,1)
  sample_n(df, n, weight=p_sample )
}

get_samp_yrare_left <- function(df, q=.9999, n=1e3){
  y_scaled <- normalize_x(df$Trait) ## sampling over Outcome, normalized here
  p_sample <- dbeta(y_scaled,1,5)
  sample_n(df, n, weight=p_sample )
}

get_samp_yrare_right_ext <- function(df, q=.999, n=1e3){
  y_scaled <- normalize_x(df$Trait) ## sampling over Outcome, normalized here
  p_sample <- dbeta(y_scaled,20,1)
  sample_n(df, n, weight=p_sample )
}

get_samp_yrare_left_ext <- function(df, q=.999, n=1e3){
  y_scaled <- normalize_x(df$Trait) ## sampling over Outcome, normalized here
  p_sample <- dbeta(y_scaled,1,20)
  sample_n(df, n, weight=p_sample )
}

get_samp_grare_left <- function(df, q=.999, n=1e3){
  qq <- quantile(df$G,1-q)
  ix_rare <- df$G<=qq ## rare variants (though 1% is not that rare, maybe?)
  samp_rare <- sample_n(df[ix_rare,],round(.1*n) )
  p_rest <- dnorm(df$G[ix_rare==0],0,.25)
  samp_rest <- sample_n(df[ix_rare==0,], n-round(.1*n), weight=p_rest )
  bind_rows(samp_rare,samp_rest)
}


## let's run for multiple corr and h2, then pick ones with same h2
r_range <- seq(-.5,.5,.1)
h2_range <- c(.1,.3,.5,.8)
rh_grid <- expand.grid(r_range,h2_range)
data_cont0 <- pmap(list(rh_grid[,1], rh_grid[,2]), sim_cont0)
h2_rand <-  data_cont0 %>%
  map(get_samp_rand) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()
h2_curv <- data_cont0 %>%
  map(get_samp_curv) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()
h2_yrare_right <- data_cont0 %>%
  map(get_samp_yrare_right) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()
h2_yrare_right_ext <- data_cont0 %>%
  map(get_samp_yrare_right_ext) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()
h2_yrare_left <- data_cont0 %>%
  map(get_samp_yrare_left) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()
h2_yrare_left_ext <- data_cont0 %>%
  map(get_samp_yrare_left_ext) %>%
  map(run_model0) %>%
  map(get_h2) %>% unlist()

## nice plot from this
bias_labs <- c("Random", "Right tail", "Right tail (extreme)", 
                "Left tail", "Left tail (extreme)")

results0_her_rand <- tibble(h2=rh_grid[,2],
                            r=rh_grid[,1],
                            value=h2_rand)
results0_her_right <- tibble(h2=rh_grid[,2],
                             r=rh_grid[,1],
                             value=h2_yrare_right)
results0_her_right_ext <- tibble(h2=rh_grid[,2],
                                 r=rh_grid[,1],
                                 value=h2_yrare_right_ext)
results0_her_left <- tibble(h2=rh_grid[,2],
                            r=rh_grid[,1],
                            value=h2_yrare_left)
results0_her_left_ext <- tibble(h2=rh_grid[,2],
                                r=rh_grid[,1],
                                value=h2_yrare_left_ext)


plot0_her_df <- rbind(results0_her_rand %>% mutate(Samples=bias_labs[1]),
                      results0_her_right %>% mutate(Samples=bias_labs[2]),
                      results0_her_right_ext %>% mutate(Samples=bias_labs[3]),
                      results0_her_left %>% mutate(Samples=bias_labs[4] ),
                      results0_her_left_ext %>% mutate(Samples=bias_labs[5])
)




ylim_est <- c(0,.9)
ylim_infl <- c(-50,50)
title0 <- expression(paste("Continuous Trait: Confounding, biased samples. Y = G +",epsilon))
subtitle0 <-  expression(paste("Population heritability (",h^2, ") column wise."))
plot0_her <- ggplot(plot0_her_df, 
                    aes(x=r, y=value, group=Samples, 
                        color=Samples, label=Samples, shape=Samples)) +
  geom_point( aes(color=Samples), size=3.5) + 
  geom_line( aes(color=Samples), size=1) +
  geom_hline(aes(yintercept = h2), color = c("black"), 
             linetype = "longdash", size = 1) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2))  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) + 
  labs(title=title0, subtitle=subtitle0) + 
  xlab(expression(paste(rho, " (G-",E,") correlation)"))) + ylab("estimate")
# + scale_colour_discrete(name="",
#                       #breaks=c("E Beta", "PGS Beta", "R-square"),
#                       labels=bias0_labs )
x11(width=1024,height=768)
plot0_her
ggsave("plot0_her.png", dpi="print")
dev.off()

#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
plot0_infl_df <- plot0_her_df %>% mutate("h2_popu"=h2) %>% 
  mutate("r_ge"=r) %>% 
  select(r_ge, h2_popu, Samples, value) %>% 
  mutate("key"=rep("Heritability estimate",nrow(plot0_her_df))) %>% 
  mutate(inflation=inflate_x(value,h2_popu) )


#-------------------------------------------------------------------------------

plot0_infl <- ggplot(plot0_infl_df %>% filter(h2_popu!=.1) %>% 
                       filter(Samples!=bias_labs[4]) %>% 
                       filter(Samples!=bias_labs[5]), 
                      aes(x=r_ge, y=inflation, label=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(aes(yintercept = h2_popu), color = c("black"), 
             linetype = "longdash", size = 1) +
  # scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(Samples))  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4")) +
  labs(title=title0, subtitle=subtitle0) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("") +
  ylab("% inflation")
x11(width=1024,height=768)
plot0_infl

ggsave("plot0_inflation.png")
dev.off()



plot0_infl <- ggplot(plot0_infl_df %>% filter(h2_popu>.4) %>% 
                       filter(Samples!=bias_labs[4]) %>% 
                       filter(Samples!=bias_labs[5]), 
                     aes(x=r_ge, y=inflation, label=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(aes(yintercept = h2_popu), color = c("black"), 
             linetype = "longdash", size = 1) +
  scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(Samples))  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4")) +
  labs(title=title0, subtitle=subtitle0) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("") +
  ylab("% inflation")
x11(width=1024,height=768)
plot0_infl

ggsave("plot0_inflation_zoom.png")
dev.off()




###########################################################################################################################
# PGS Scores
###########################################################################################################################
## 1.1: confounding, random samples 
#sim_cont1 <- function(r, n = 1e6) {
#  ## simplest case: confounding introduced through r, indep random error added, h2=.5
#  sigma <- matrix(c(1, r,
#                    r, 1), nrow = 2)
#  X <- rmvnorm(n, c(0, 0), sigma )
#  G <- X[,1]
#  E <- X[,2] ## environment or covariates here
#  eta <- rnorm(n)
#  Y <- G +  E + eta ## G and E fully observed
#  tibble(PGScore = G,
#         E = E,
#         Outcome = Y)
#}


##!! Pending: how to change h2. => DONE
h2_assumption <- .5
sim_cont1 <- function(r, h2_g=h2_assumption, n = 1e6) {
  h2_e <- 1-h2_g
  # h2_e_obs <- .7*h2_e ## half of environment is observable
  # h2_e_unobs <- .3*h2_e ## half of environment is observable
  r_cov <- r*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
  sigma_cov <- matrix(c(h2_g, r_cov,
                        r_cov, h2_e), nrow = 2)
  # sigma_cor <- cov2cor(sigma_cov)
  X <- rmvnorm(n, c(0,0), sigma_cov)
  G <- X[,1]
  E <- X[,2]
  eta <- rnorm(n, 0, h2_e^.5) ## same var as unobs
  Y <- G +  E + eta ## G and E fully observed
  tibble(PGScore = G,
         E = E,
         Outcome = Y)
}


## Akimova et al's functions help here
r_range <- seq(-.5,.5,.1)
n_range <- length(r_range)
data_cont11 <- map(r_range, sim_cont1) 

models11 <- data_cont11 %>%
  map(run_model1)

rsqs11 <- map(models11, get_rsquared1) %>% unlist()
pgs_betas11 <- map(models11, get_pgscore_beta1) %>% unlist()
e_betas11 <- map(models11, get_e_beta1) %>% unlist()

## gene heritability estimate from PGS (not included in Akimova's)
get_h2_pgs <- function(df){ 
  h0 <- lm(Outcome ~ E, df )
  h1 <- lm(Outcome ~ PGScore + E, df)
  1 - var(h1$residuals)/var(h0$residuals)
}

h2_pgs11 <- map(data_cont11, get_h2_pgs) %>% unlist()

results11 <- tibble(r=r_range,
                    h2=h2_pgs11,
                    R2=rsqs11,
                    PGS_coeff=pgs_betas11,
                    E_coeff=e_betas11)
results11

#-------------------------------------------------------------------------------
plot11_her <- results11 %>% mutate("value"=h2) %>% 
  select(r, value) %>% mutate("key"=rep("Heritability estimate",n_range))
plot11_rsq <- results11 %>% mutate("value"=R2) %>% 
  select(r, value) %>% mutate("key"=rep("R-square",n_range))

plot11_df <- rbind(plot11_her, plot11_rsq) 

plot11_infl_df <- plot11_her %>% mutate(inflation=inflate_x(value,h2_assumption) )

ylim_est <- c(0,1)
ylim_infl <- c(-50,50)
title11 <- expression(paste("Continuous Trait: Confounding, random samples. Y = G + E + ",eta))
subtitle11 <-  expression(paste("E fully observed. ",h^2,"=.5"))
plot11 <- ggplot(plot11_df, aes(x=r, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title11, subtitle=subtitle11) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot11
ggsave("plot11_her.png", dpi="print")
dev.off()

#-------------------------------------------------------------------------------
plot11_infl <- ggplot(plot11_infl_df, aes(x=r, y=inflation, colour = key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_infl) +
  ggplot2::theme_bw() +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=substr(title11,1,12), , subtitle=expression(paste(h^2," inflation")) ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
plot11_infl


## Comments:
## *PGS and E effects estimates hardly change
## *h2 estimates and RSQS vary
## **RSQS absorbs sign effect (makes sense: nonPGS estimate was RSQS)
## **h2 (full specification vs only E) always underestimates, which is good (explains known fact)
## => assumption of corr needed!
## Fixes (ideas):
## -- adjust (somehow) with estimate of r (possible if G and E are fully observed)
## -- assuming G,E come from MVN, one could 1) estimate r and mu, 2) estimate h2
## Headlines: random samples under confounding can underestimate
## -- h2
## -- precision of estimate (R2)
## -- A single value of h2 is used. Notice that the assumption of unobserved error
##  with regards to observed E is crucial.



##########################################################################################################################
## 1.2: no confounding, biased samples
## what distribution is the "easiest" to introduce bias? (discussion pending)
get_sample_random <- function(df, n=1e2){
  sample_n(df, n)
}

## interested in r=0 case for now
data_r0 <- sim_cont1(0)
sample12 <- get_sample_random(data_r0)
model12 <- run_model1(sample12)

## get summaries
rsqs12 <- get_rsquared1(model12)
pgs_betas12 <- get_pgscore_beta1(model12)
e_betas12 <- get_e_beta1(model12)
h2_pgs12 <- get_h2_pgs(sample12)

results12 <- tibble(h2=h2_pgs12,
                    R2=rsqs12,
                    PGS_coeff=pgs_betas12,
                    E_coeff=e_betas12)
results12

## Comments:
## *as expected, all looks good
## This is my procedure:
##  1. get samples (per y, pgs, e)
##  2. compare against random sample
##  3. compare between sampling procedures

###############################################################################
get_sample_bias_y <- function(dob, df=data_r0, n=1e4){
  y_scaled <- normalize_x(df$Outcome) ## sampling over Outcome, normalized here
  p_sample <- dbeta(y_scaled,dob,1)
  sample_n(df, n, weight=p_sample)
}

dob_range <- c(1,3,5,10,20)


## estimates over samples
samples12 <- map(dob_range, get_sample_bias_y)

n_dob <- length(dob_range)
col_vect <- rev(c("yellow","green", "purple", "skyblue", "black" ))
## how do samples look?
n_breaks <- 50
# x11(width=1024,height=768) ## open a new screen with plot
# png("plot1_biased_samples.png")
par(mfrow=c(1,2))
hist(data_r0$Outcome, breaks=n_breaks, freq=F, xlim=c(-6,8), ylim=c(0,.6), 
     main="Population", xlab="Trait value", col="black")
hist(samples12[[1]]$Outcome, breaks=n_breaks, freq=F, xlim=c(-6,8), ylim=c(0,.6),  
   main="Biased samples \n(over Outcome)", xlab="Trait value", col=col_vect[1])
legend("right",paste(dob_range), xpd=F, horiz=F, col=col_vect, lty=1, 
       title="Beta with a=1\n and b=...", bty= 'n', cex=.5)
for (xx in 1:n_dob){
  hist(samples12[[xx]]$Outcome, breaks=n_breaks, freq=F, col=alpha(col_vect[xx],2/xx), 
       add=T)
}





models12 <- map(samples12, run_model1)

## get summaries
rsqs12 <- map(models12, get_rsquared1) %>% unlist()
pgs_betas12 <- map(models12, get_pgscore_beta1) %>% unlist()
e_betas12 <- map(models12, get_e_beta1) %>% unlist()
h2_pgs12 <- map(samples12, get_h2_pgs) %>% unlist()

results12_y <- tibble(h2=h2_pgs12,
                      R2=rsqs12,
                      alpha=rep(1, n_dob),
                      beta=dob_range,
                      PGS_coeff=pgs_betas12,
                      E_coeff=e_betas12)
results12_y


###############################################################################
get_sample_bias_e <- function(dob, df=data_r0, n=1e4){
  y_scaled <- normalize_x(df$E) ## sampling over E, normalized here 
  p_sample <- dbeta(y_scaled,dob,1) 
  sample_n(df, n, weight=p_sample)
}


## estimates over samples
models12 <- map(samples12, run_model1)

## get summaries
rsqs12 <- map(models12, get_rsquared1) %>% unlist()
pgs_betas12 <- map(models12, get_pgscore_beta1) %>% unlist()
e_betas12 <- map(models12, get_e_beta1) %>% unlist()
h2_pgs12 <- map(samples12, get_h2_pgs) %>% unlist()

results12_e <- tibble(h2=h2_pgs12,
                      R2=rsqs12,
                      alpha=rep(1, n_dob),
                      beta=dob_range,
                      PGS_coeff=pgs_betas12,
                      E_coeff=e_betas12)


###############################################################################
get_sample_bias_pgs <- function(dob, df=data_r0, n=1e4){
  y_scaled <- normalize_x(df$PGScore) ## sampling over E, normalized here 
  p_sample <- dbeta(y_scaled,dob,1) 
  sample_n(df, n, weight=p_sample)
}


## estimates over samples (for multiple h2)
models12 <- map(samples12, run_model1)

## get summaries
rsqs12 <- map(models12, get_rsquared1) %>% unlist()
pgs_betas12 <- map(models12, get_pgscore_beta1) %>% unlist()
e_betas12 <- map(models12, get_e_beta1) %>% unlist()
h2_pgs12 <- map(samples12, get_h2_pgs) %>% unlist()

results12_pgs <- tibble(h2=h2_pgs12,
                        R2=rsqs12,
                        alpha=rep(1, n_dob),
                        beta=dob_range,
                        PGS_coeff=pgs_betas12,
                        E_coeff=e_betas12)

n_biases <- nrow(results12_e)


results12 <- rbind(results12_y %>% mutate("sampling_var"=rep("Sampling over Y",n_biases)), 
                   results12_e %>% mutate("sampling_var"=rep("Sampling over E",n_biases)), 
                   results12_pgs %>% mutate("sampling_var"=rep("Sampling over PGS",n_biases)) )
n_cases <- nrow(results12)
results12

#-------------------------------------------------------------------------------
plot12_her <- results12 %>% mutate("value"=h2) %>% 
  select(beta, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot12_rsq <- results12 %>% mutate("value"=R2) %>%
  select(beta, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot12_df <- rbind(plot12_her, plot12_rsq)

plot12_infl_df <- plot12_her %>% mutate(inflation=inflate_x(value,h2_assumption) )


title12 <- expression(paste("Continous Trait: No confounding, biased samples. Y = G + E + ",eta))
subtitle12 <-  expression(paste("E fully observed. ",h^2,"=.5, ",rho,"=0."))
plot12 <- ggplot(plot12_df, aes(x=beta, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(sampling_var), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title12, subtitle=subtitle12) + 
  xlab(expression(paste(alpha," of Beta sampling distribution (",beta,"=1)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot12
ggsave("plot12_her.png")
dev.off()

#-------------------------------------------------------------------------------
plot12_infl <- ggplot(plot12_infl_df, aes(x=beta, y=inflation, colour = key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_infl) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(sampling_var), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title12, subtitle=subtitle12) + 
  xlab(expression(paste(alpha," of Beta sampling distribution (",beta,"=1)"))) + ylab("") +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
plot12_infl
#-------------------------------------------------------------------------------

## Comments:
## *estimate of heritability decreases as bias increases (for trait or PGS)
## R2 
## *magnitude of effect is not huge for mild bias, but still non-negligible
## *Bias over E (recall: covariates fully observed here) only affects R2, not h2


## Headlines:
## 1. Basic setup (h2 as RSQS of y~g) explains missing heritability through biased/unbiased samples, 
##    but only if 1) h2 is small, and 2) r<=0 
## 2. PGS setup (h2 as H0 vs H1 of y~pgs+e) with fully observed E explains missing heritability through
##    1) biased samples (over y or G) with r=0 (no confounding), 
##    2) random samples with confounding (r!=0)
## 3. In PGS setup, only bias through PGS and Y underestimates
## 4. Functions provided in terms of correlation, unlike other research
## 5. Confounding introduced through a multivariate normal
## 6. Confounding alone does not seem to account for large gap in missing heritability
##  => Probably a mix

## Feedback
## *Expand on continuous traits
## *Then move to discrete case



##########################################################################################################################
## 1.3: confounding, biased samples
# data_range <- map(r_range, sim_cont1) 

## I will merge both functions in one
sim_cont1_sampler <- function(r, dob, var_sampling, h2_g=h2_assumption, n = 1e6, n_samps=1e4) {
  h2_e <- 1 - h2_g
  r_cov <- r*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
  sigma_cov <- matrix(c(h2_g, r_cov,
                        r_cov, h2_e), nrow = 2)
  # sigma_cor <- cov2cor(sigma_cov)
  # cat(sigma_cov)
  X <- rmvnorm(n, c(0,0), sigma_cov)
  G <- X[,1]
  E <- X[,2]
  eta <- rnorm(n, 0, h2_e^.5) ## independent error (affects Y directly)
  Y <- G +  E + eta ## G and E fully observed
  popu <- tibble(PGScore = G,
                 E = E,
                 Outcome = Y)
  ## sampling starts here
  x_scaled <- normalize_x(popu %>% pull(var_sampling))
  p_sample <- dbeta(x_scaled,dob,1) 
  sample_n(popu, n_samps, weight=p_sample)
}


dob_range <- c(1,5,20)
sampling_grid <- expand.grid(r_range, dob_range, c("E", "PGScore", "Outcome"))

samples13 <- pmap(list(sampling_grid[,1], sampling_grid[,2], sampling_grid[,3]), 
                  sim_cont1_sampler)

## estimates over samples
models13 <- map(samples13, run_model1)

## get summaries
rsqs13 <- map(models13, get_rsquared1) %>% unlist()
pgs_betas13 <- map(models13, get_pgscore_beta1) %>% unlist()
e_betas13 <- map(models13, get_e_beta1) %>% unlist()
h2_pgs13 <- map(samples13, get_h2_pgs) %>% unlist()


results13 <- tibble(h2=h2_pgs13,
                    R2=rsqs13,
                    r=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    PGS_coeff=pgs_betas13,
                    E_coeff=e_betas13)
n_cases <- nrow(results13)
print(results13, n=1e4)
#-------------------------------------------------------------------------------
plot13_her <- results13 %>% mutate("value"=h2) %>% 
  select(r, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot13_rsq <- results13 %>% mutate("value"=R2) %>%
  select(r, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot13_df <- rbind(plot13_her, plot13_rsq)

plot13_infl_df <- plot13_her %>% mutate(inflation=inflate_x(value,h2_assumption) )



#-------------------------------------------------------------------------------
# Defining nice alpha tags
alpha_labs <- c("No bias (alpha=1)",
                "Moderate bias (alpha=5)",
                "Extreme bias (alpha=20)")
names(alpha_labs) <- dob_range
#-------------------------------------------------------------------------------



title13 <- expression(paste("Continuous Trait: Confounding, biased samples. Y = G + E + ",eta))
subtitle13 <- expression(paste("Column-wise: variable where bias was introduced. Row-wise: " ,alpha," parameter of Beta sampling distribution."))
plot13 <- ggplot(plot13_df, aes(x=r, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(sampling_var), rows=vars(alpha), 
             labeller=labeller(alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title13, subtitle=subtitle13) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot13
ggsave("plot13_her_introducing_bias.png")
dev.off()

#-------------------------------------------------------------------------------
plot13_infl <- ggplot(plot13_infl_df, aes(x=r, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-65,65)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(sampling_var), rows=vars(alpha), 
             labeller=labeller(alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        #panel.background= element_rect(fill= "white", colour= 'white'),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title13, subtitle=subtitle13) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
plot13_infl

## Comments:
## *Extreme confounding dominates sample effect, but extreme sampling bias
#   dominates over mild or zero confounding
## *Extreme bias seems to dominate over confounding (under this setup)
## *Confounding impacts the RSQS slope; sample bias, the level
## *Again, PGS and Outcome based-samples have an impact 
## *Slight inverse U-shape in inflation (clearer when sampling bias is mild)


## Headlines:
## 1. Basic setup (h2 as RSQS of y~g) explains missing heritability through biased/unbiased samples, 
##    but only if 1) h2 is small, and 2) r<=0 
## 2. PGS setup (h2 as H0 vs H1 of y~pgs+e) with fully observed E explains missing heritability through
##    1) biased samples (over y or G) with r=0 (no confounding), 




##########################################################################################################################
## 1.4: endogenous confounding, Multiple h2
# data_range <- map(r_range, sim_cont1) 

## I will merge both functions in one
sim_cont1_sampler <- function(r, dob, var_sampling, h2_g, n = 1e6, n_samps=1e4) {
  h2_e <- 1 - h2_g
  r_cov <- r*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
  sigma_cov <- matrix(c(h2_g, r_cov,
                        r_cov, h2_e), nrow = 2)
  # sigma_cor <- cov2cor(sigma_cov)
  # cat(sigma_cov)
  X <- rmvnorm(n, c(0,0), sigma_cov)
  G <- X[,1]
  E <- X[,2]
  eta <- rnorm(n, 0, h2_e^.5) ## independent error (affects Y directly)
  Y <- G +  E + eta ## G and E fully observed
  popu <- tibble(PGScore = G,
                 E = E,
                 Outcome = Y)
  ## sampling starts here
  x_scaled <- normalize_x(popu %>% pull(var_sampling))
  p_sample <- dbeta(x_scaled,dob,1) 
  sample_n(popu, n_samps, weight=p_sample)
}


dob_range <- c(1,5,20)
h2_range <- c(.2, .5, .8)
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), h2_range)

samples14 <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                       sampling_grid[,3],sampling_grid[,4]), 
                  sim_cont1_sampler)

## estimates over samples
models14 <- map(samples14, run_model1)

## get summaries
rsqs14 <- map(models14, get_rsquared1) %>% unlist()
pgs_betas14 <- map(models14, get_pgscore_beta1) %>% unlist()
e_betas14 <- map(models14, get_e_beta1) %>% unlist()
h2_pgs14 <- map(samples14, get_h2_pgs) %>% unlist()


results14 <- tibble(h2=h2_pgs14,
                    R2=rsqs14,
                    r=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    h2_popu=sampling_grid[,4],
                    PGS_coeff=pgs_betas14,
                    E_coeff=e_betas14)
n_cases <- nrow(results14)
print(results14, n=1e4)
#-------------------------------------------------------------------------------
plot14_her <- results14 %>% mutate("value"=h2) %>% 
  select(r, alpha, sampling_var, h2_popu, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot14_rsq <- results14 %>% mutate("value"=R2) %>%
  select(r, alpha, sampling_var, h2_popu, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot14_df <- rbind(plot14_her, plot14_rsq)

plot14_infl_df <- plot14_her %>% mutate(inflation=inflate_x(value,h2_popu) )



#-------------------------------------------------------------------------------



title14 <- expression(paste("Continuous Trait: G-E confounding, biased samples. Y = G + E + ",eta))
subtitle14 <- expression(paste("Column-wise: Population ",h^2,". Row-wise: " ,alpha," parameter of Beta sampling distribution."))
plot14 <- ggplot(plot14_df, aes(x=r, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(aes(yintercept = h2_popu), color = "black", 
             linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(alpha), 
             labeller=labeller(alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title14, subtitle=subtitle14) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot14
ggsave("plot_her_diff_h2.png")
dev.off()

#-------------------------------------------------------------------------------
plot14_infl <- ggplot(plot14_infl_df, aes(x=r, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(alpha), 
             labeller=labeller(alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title14, subtitle=subtitle14) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("inflation %") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4"))
x11(width=1024,height=768)
plot14_infl
ggsave("plot_her_diff_h2_infl.png")
dev.off()









#########################################################################################################################
### Scenario 2: Y = G + E + e (partially observed)
### Confounding (G-E) and unbiased samples vs No confounding and biased samples
#########################################################################################################################
## 2.1: multiple confounding, biased samples, no interaction (no term)
## As before, it would be nice to formalize degree of confounding through this framework
## We should expect PGS and E coefficients to change, as in Akim et al
sim_cont21_sampler <- function(r_ge, dob, var_sampling, r_eu, h2_g, n = 1e6, n_samps=1e4) {
  h2_e <- 1 - h2_g
  r_ge_cov <- r_ge*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
  sigma_cov <- matrix(c(h2_g, r_ge_cov,
                        r_ge_cov, h2_e), nrow = 2)
  # sigma_cor <- cov2cor(sigma_cov)
  # ## sampling error from same mvnorm forces you to think on every relation
  sigma_cov <- cbind(sigma_cov, c(0,r_eu))
  sigma_cov <- rbind(sigma_cov, c(0,r_eu, h2_e))
  X <- rmvnorm(n, c(0,0,0), sigma_cov)
  G <- X[,1]
  E <- X[,2] ## this column already captures correlations to unobserved eps and G
  eta <- X[,3] ## this is correlated to E by r_eu (affects Y directly and through E)
  Y <- G +  E + eta ## G and E fully observed
  popu <- tibble(PGScore = G,
                 E = E,
                 GxE = G*E,
                 Outcome = Y)
  ## sampling starts here
  x_scaled <- normalize_x(popu %>% pull(var_sampling))
  p_sample <- dbeta(x_scaled,dob,1) 
  sample_n(popu, n_samps, weight=p_sample)
}


#########################################################################################################################
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), c(0), h2_range)
nrow(sampling_grid)

samples21a <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                       sampling_grid[,3], sampling_grid[,4], sampling_grid[,5]),
                  sim_cont21_sampler)

## estimates over samples
models21 <- map(samples21a, run_model1)

## get summaries
rsqs21 <- map(models21, get_rsquared1) %>% unlist()
pgs_betas21 <- map(models21, get_pgscore_beta1) %>% unlist()
e_betas21 <- map(models21, get_e_beta1) %>% unlist()
h2_pgs21 <- map(samples21a, get_h2_pgs) %>% unlist()


results21 <- tibble(h2=h2_pgs21,
                    R2=rsqs21,
                    r_ge=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    r_eu=sampling_grid[,4],
                    h2_popu=sampling_grid[,5],
                    PGS_coeff=pgs_betas21,
                    E_coeff=e_betas21)
n_cases <- nrow(results21)
print(results21, n=1e4)

#-------------------------------------------------------------------------------
plot21_her <- results21 %>% mutate("value"=h2) %>% 
  select(r_ge, h2_popu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot21_rsq <- results21 %>% mutate("value"=R2) %>%
  select(r_ge, h2_popu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot21_df <- rbind(plot21_her, plot21_rsq) 

plot21_infl_df <- plot21_her %>% mutate(inflation=inflate_x(value,h2_popu) )

plot21_pgs <- results21 %>% mutate("value"=PGS_coeff) %>% 
  select(r_ge, h2_popu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("PGScore",n_cases))
plot21_E <- results21 %>% mutate("value"=E_coeff) %>%
  select(r_ge, h2_popu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Environment",n_cases))

plot21_coeffs_df <- rbind(plot21_pgs, plot21_E) %>% mutate(inflation=inflate_x(value,1) )
plot21_coeffs_df

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

title21 <- expression(paste("Continuous Trait: Confounding, biased samples. Y = G + E + ",eta))
subtitle21 <-  expression(paste("Column-wise: E-U correlation. Row-wise: ",
                                alpha," parameter of Beta sampling distribution"))
plot21 <- ggplot(plot21_df, aes(x=r_ge, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(aes(yintercept = h2_popu), color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(alpha),
             labeller=labeller(h2_popu=h2_range, alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title21, subtitle=subtitle21
  ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )

x11(width=1024,height=768)
plot21
ggsave("plot21_her.png")
dev.off()

#-------------------------------------------------------------------------------
plot21_infl <- ggplot(plot21_infl_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(alpha),
             labeller=labeller(h2_popu=h2_range, alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title21, subtitle=subtitle21) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("") +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4"))
x11(width=1024,height=768)
plot21_infl
ggsave("plot_inflation_model2_no_eu.png")
dev.off()





#########################################################################################################################



r_eu_range <- c(-.38,-.12,0, 0.12, .38) ## 5 cases for E-Unobserved (same as Akim plus 1)

## Will do sampling over outcome only
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), r_eu_range, c(.5))
nrow(sampling_grid)

samples21 <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                        sampling_grid[,3], sampling_grid[,4], sampling_grid[,5]),
                   sim_cont21_sampler)
## estimates over samples
models21 <- map(samples21, run_model1)

## get summaries
rsqs21 <- map(models21, get_rsquared1) %>% unlist()
pgs_betas21 <- map(models21, get_pgscore_beta1) %>% unlist()
e_betas21 <- map(models21, get_e_beta1) %>% unlist()
h2_pgs21 <- map(samples21, get_h2_pgs) %>% unlist()


results21 <- tibble(h2=h2_pgs21,
                    R2=rsqs21,
                    r_ge=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    r_eu=sampling_grid[,4],
                    PGS_coeff=pgs_betas21,
                    E_coeff=e_betas21)
n_cases <- nrow(results21)
print(results21, n=1e4)

#-------------------------------------------------------------------------------
plot21_her <- results21 %>% mutate("value"=h2) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot21_rsq <- results21 %>% mutate("value"=R2) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot21_df <- rbind(plot21_her, plot21_rsq) 

plot21_infl_df <- plot21_her %>% mutate(inflation=inflate_x(value,h2_assumption) )

plot21_pgs <- results21 %>% mutate("value"=PGS_coeff) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("PGScore",n_cases))
plot21_E <- results21 %>% mutate("value"=E_coeff) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Environment",n_cases))

plot21_coeffs_df <- rbind(plot21_pgs, plot21_E) %>% mutate(inflation=inflate_x(value,1) )


#-------------------------------------------------------------------------------
# Defining nice alpha tags
r_eu_labs <- c("Strong (-.38)","Modest (-.12)","No confounding", 
               "Modest (.12)","Strong (.38)")
names(r_eu_labs) <- r_eu_range
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------

title21 <- expression(paste("Continuous Trait: Confounding, biased samples. Y = G + E + ",eta))
subtitle21 <-  expression(paste("Column-wise: E-U correlation. Row-wise: ",
                                alpha," parameter of Beta sampling distribution"))
plot21 <- ggplot(plot21_df, aes(x=r_ge, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha),
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title21, subtitle=subtitle21
  ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )

x11(width=1024,height=768)
plot21
ggsave("plot21_her.png")
dev.off()

#-------------------------------------------------------------------------------
plot21_infl <- ggplot(plot21_infl_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title21, subtitle=subtitle21) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("") +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4"))
x11(width=1024,height=768)
plot21_infl
ggsave("plot_inflation_model2_eu.png")
dev.off()


#-------------------------------------------------------------------------------
plot21_coeffs <- ggplot(plot21_coeffs_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-50,125)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha),
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title21, subtitle=subtitle21
  ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("PGScore", "Environment") )
plot21_coeffs



## Comments:
## *RSQS follows similar trend for different E-Unobs confounders and sample biases
## *Underestimates of heritability (what we are looking for) are impossible to distinguish
##  along E-Unobs corr and degree of bias
## *PGS and E coeffs change at last, as in Akim
##  => not considering E-unobserved confounding affects coefficients only if confounding is extreme 
## *Environment does not exactly matches Akimova's, but PGS does 

## Headlines:
## 1. Not including the interaction term does not affect PGS/E estimates, but it impacts h2 and RSQS. 



#########################################################################################################################
## 2.2: interaction (with term included)
sim_cont22_sampler <- function(r_ge, dob, var_sampling, r_eu, h2_g=h2_assumption, n = 1e6, n_samps=1e4) {
  h2_e <- 1 - h2_g
  r_ge_cov <- r_ge*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
  sigma_cov <- matrix(c(h2_g, r_ge_cov,
                        r_ge_cov, h2_e), nrow = 2)
  # sigma_cor <- cov2cor(sigma_cov)
  # ## sampling error from same mvnorm forces you to think on every relation
  sigma_cov <- cbind(sigma_cov, c(0,r_eu))
  sigma_cov <- rbind(sigma_cov, c(0,r_eu, h2_e))
  X <- rmvnorm(n, c(0,0,0), sigma_cov)
  G <- X[,1]
  E <- X[,2] ## this column already captures correlations to unobserved eps and G
  GxE <- G*E
  eta <- X[,3] ## this is correlated to E by r_eu (affects Y directly and through E)
  Y <- G + E + GxE + eta ## G and E fully observed
  popu <- tibble(PGScore = G,
                 E = E,
                 GxE = GxE,
                 Outcome = Y)
  ## sampling starts here
  x_scaled <- normalize_x(popu %>% pull(var_sampling))
  p_sample <- dbeta(x_scaled,dob,1) 
  sample_n(popu, n_samps, weight=p_sample)
}


## New specification (same as in Akim's 2nd)
run_model_interaction <- function(df) {
  lm(Outcome ~ PGScore + E + GxE, df) ## estimation is done over observed, term considered
}
## h2 now includes accounts for another covariate: GxE
get_h2_pgs_noge_in_h0 <- function(df){ 
  h0 <- lm(Outcome ~ E, df )
  h1 <- lm(Outcome ~ PGScore + E + GxE, df)
  1 - var(h1$residuals)/var(h0$residuals)
}

get_h2_pgs_ge <- function(df){ 
  h0 <- lm(Outcome ~ E + GxE, df )
  h1 <- lm(Outcome ~ PGScore + E + GxE, df)
  1 - var(h1$residuals)/var(h0$residuals)
}



## Will do sampling over outcome only
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), r_eu_range)
nrow(sampling_grid)

samples22 <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                       sampling_grid[,3], sampling_grid[,4]), 
                  sim_cont22_sampler)

## estimates over samples
models22 <- map(samples22, run_model_interaction)


## get summaries
rsqs22 <- map(models22, get_rsquared1) %>% unlist()
pgs_betas22 <- map(models22, get_pgscore_beta1) %>% unlist()
e_betas22 <- map(models22, get_e_beta1) %>% unlist()
h2_pgs22 <- map(samples22, get_h2_pgs_ge) %>% unlist()


results22 <- tibble(h2=h2_pgs22,
                    R2=rsqs22,
                    r_ge=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    r_eu=sampling_grid[,4],
                    PGS_coeff=pgs_betas22,
                    E_coeff=e_betas22)
n_cases <- nrow(results22)
print(results22, n=1e4)


#-------------------------------------------------------------------------------
plot22_her <- results22 %>% mutate("value"=h2) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot22_rsq <- results22 %>% mutate("value"=R2) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot22_df <- rbind(plot22_her, plot22_rsq) 

plot22_infl_df <- plot22_her %>% mutate(inflation=inflate_x(value,h2_assumption) )

plot22_pgs <- results22 %>% mutate("value"=PGS_coeff) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("PGScore",n_cases))
plot22_E <- results22 %>% mutate("value"=E_coeff) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Environment",n_cases))

plot22_coeffs_df <- rbind(plot22_pgs, plot22_E) %>% mutate(inflation=inflate_x(value,1) )



title22 <- expression(paste("Continuous Trait: Multiple confounding, GxE interaction (term included), bias. Y = G + E + GxE + ",eta))
subtitle22 <-  expression(paste("Column-wise: E-U correlation. Row-wise: ",alpha,
                                " parameter of Beta sampling distribution"))
plot22 <- ggplot(plot22_df, aes(x=r_ge, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha),
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22
  ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot22
ggsave("plot2_inter_her.png")
dev.off()

#-------------------------------------------------------------------------------
plot22_infl <- ggplot(plot22_infl_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,100)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
plot22_infl


#-------------------------------------------------------------------------------
plot22_coeffs <- ggplot(plot22_coeffs_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-40,75)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("PGScore", "Environment") )
plot22_coeffs


#########################################################################################################################
## 2.3: interaction (term not included)


## Will do sampling over outcome only
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), r_eu_range)
nrow(sampling_grid)

## Same sampling, different model specification
## estimates over samples
models23 <- map(samples22, run_model1 ## term omitted, so model without interaction
)

## get summaries
rsqs23 <- map(models23, get_rsquared1) %>% unlist()
pgs_betas23 <- map(models23, get_pgscore_beta1) %>% unlist()
e_betas23 <- map(models23, get_e_beta1) %>% unlist()

## Question: should h2 especification change? => YES (added as a covariate in previous scenario)

h2_pgs23 <- map(samples22, get_h2_pgs) %>% unlist()


results23 <- tibble(h2=h2_pgs23,
                    R2=rsqs23,
                    r_ge=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    r_eu=sampling_grid[,4],
                    PGS_coeff=pgs_betas23,
                    E_coeff=e_betas23)
n_cases <- nrow(results23)
print(results23, n=1e4)


#-------------------------------------------------------------------------------
plot23_her <- results23 %>% mutate("value"=h2) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot23_rsq <- results23 %>% mutate("value"=R2) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot23_df <- rbind(plot23_her, plot23_rsq) 

plot23_infl_df <- plot23_her %>% mutate(inflation=inflate_x(value,h2_assumption) )

plot23_pgs <- results23 %>% mutate("value"=PGS_coeff) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("PGScore",n_cases))
plot23_E <- results23 %>% mutate("value"=E_coeff) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Environment",n_cases))

plot23_coeffs_df <- rbind(plot23_pgs, plot23_E) %>% mutate(inflation=inflate_x(value,1) )




title23 <- "Continuous Trait: Multiple confounding, GxE interaction (term omitted ), bias."
subtitle23 <-  expression(paste("Column-wise: E-U correlation. Row-wise: ",alpha,
                                " parameter of Beta sampling distribution"))
plot23 <- ggplot(plot23_df, aes(x=r_ge, y=value, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22
  ) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot23
ggsave("plot23_her.png")
dev.off()

#-------------------------------------------------------------------------------
plot23_infl <- ggplot(plot23_infl_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,100)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
plot23_infl


#-------------------------------------------------------------------------------
plot23_coeffs <- ggplot(plot23_coeffs_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-50,300)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(r_eu), rows=vars(alpha), #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title22, subtitle=subtitle22) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("PGScore", "Environment") )
plot23_coeffs

## PGS accuracy vs h2 accuracy trade-off? 
## Comments:
## *When GE term is omitted, E_coeff does not seem to match Akim's paper (PGS does) 
## => Strong confounding is .3: these curves resemble the originals more up to that value
## *Negative G-E seems to matter
## *Including the GE term increases underestimates heritability (closes missher gap)
## *Its ommision accounts for missing her in strong G-E correlation

## *RSQS follows similar trend for different E-Unobs confounders and sample biases
## *Underestimates of heritability (what we are looking for) are impossible to distinguish
##  along E-Unobs corr and degree of bias
## *PGS and E coeffs change at last, as in Akim
##  => not considering E-unobserved confounding affects coefficients only if confounding is extreme 


## Headlines:
## 1. Not including the interaction term does not affect PGS/E estimates, but it impacts h2 and RSQS. 

#-------------------------------------------------------------------------------
## I need a plot that contrasts including the term vs not including it
## (preferably under Akim's range, too)


###############################################################################
## 2.4: multiple confounding, biased samples, no interaction (but term included)


## Will do sampling over outcome only
sampling_grid <- expand.grid(r_range, dob_range, c("Outcome"), r_eu_range, c(h2_assumption))
nrow(sampling_grid)

## Same sampling, different model specification
## estimates over samples
models24 <- map(samples21, run_model_interaction ## term included, so model with interaction
)

## get summaries
rsqs24 <- map(models24, get_rsquared1) %>% unlist()
pgs_betas24 <- map(models24, get_pgscore_beta1) %>% unlist()
e_betas24 <- map(models24, get_e_beta1) %>% unlist()

## Question: should h2 especification change? => YES (added as a covariate in previous scenario)

h2_pgs24 <- map(samples21, get_h2_pgs_ge) %>% unlist()


results24 <- tibble(h2=h2_pgs24,
                    R2=rsqs24,
                    r_ge=sampling_grid[,1],
                    alpha=sampling_grid[,2],
                    sampling_var=sampling_grid[,3],
                    r_eu=sampling_grid[,4],
                    PGS_coeff=pgs_betas24,
                    E_coeff=e_betas24)
n_cases <- nrow(results24)
print(results24, n=1e4)

#-------------------------------------------------------------------------------
plot24_her <- results24 %>% mutate("value"=h2) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Heritability estimate",n_cases))
plot24_rsq <- results24 %>% mutate("value"=R2) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("R-square",n_cases))

plot24_df <- rbind(plot24_her, plot24_rsq) 

plot24_infl_df <- plot24_her %>% mutate(inflation=inflate_x(value,h2_assumption) )

plot24_pgs <- results23 %>% mutate("value"=PGS_coeff) %>% 
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("PGScore",n_cases))
plot24_E <- results23 %>% mutate("value"=E_coeff) %>%
  select(r_ge, r_eu, alpha, sampling_var, value) %>% 
  mutate("key"=rep("Environment",n_cases))

plot24_coeffs_df <- rbind(plot24_pgs, plot24_E) %>% mutate(inflation=inflate_x(value,1) )


#-------------------------------------------------------------------------------

gxe_labs = c("GxE absent, term omitted",  # No effect on
             "GxE present, term included", # effect on Y, modelled
             "GxE present, term omitted", # effect on Y, but not modelled
             "GxE absent, term included") # no effect on Y, but modelled

plot2_coeffs_df <- rbind(plot21_coeffs_df %>% mutate("GxE"=gxe_labs[1]),
                         plot22_coeffs_df %>% mutate("GxE"=gxe_labs[2]), 
                         plot23_coeffs_df %>% mutate("GxE"=gxe_labs[3]),
                         plot24_coeffs_df %>% mutate("GxE"=gxe_labs[4])
) %>% mutate(alpha=factor(alpha))
plot2_pgs <- plot2_coeffs_df %>% filter(  key=="PGScore" )
plot2_e <- plot2_coeffs_df %>% filter(  key=="Environment" )

plot2_her <- rbind(plot21_her %>% mutate("GxE"=gxe_labs[1]),
                   plot22_her %>% mutate("GxE"=gxe_labs[2]),
                   plot23_her %>% mutate("GxE"=gxe_labs[3]),
                   plot24_her %>% mutate("GxE"=gxe_labs[4])) %>% 
  mutate(inflation=inflate_x(value,h2_assumption) )
             
plot2_rsqs <- rbind(plot21_rsq %>% mutate("GxE"=gxe_labs[1]),
                    plot22_rsq %>% mutate("GxE"=gxe_labs[2]),
                    plot23_rsq %>% mutate("GxE"=gxe_labs[3]),
                    plot24_rsq %>% mutate("GxE"=gxe_labs[4])
)
#-------------------------------------------------------------------------------
title2a <- expression(paste("Continuous Trait: Multiple confounding, bias: impact of GxE term on ",h^2))
subtitle2 <-  expression(paste("Column-wise: E-U correlation. Row-wise: bias in sample (right tail of Outcome)"))


plot2a <- ggplot(plot2_her, aes(x=r_ge, y=value, 
                                color=GxE, shape=GxE, labels=GxE)) +
  geom_point( aes(color=GxE), size=3.5) + 
  geom_line( aes(color=GxE), size=1) +
  geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols=vars(r_eu), rows=vars(alpha), 
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs)
             #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title2a, subtitle=subtitle2) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  x11(width=1024,height=768)
plot2a
ggsave("plot2_her_gxe_in_h2.png")
dev.off()

#-------------------------------------------------------------------------------

plot2b <- ggplot(plot2_her, aes(x=r_ge, y=inflation, 
                                color=GxE, shape=GxE, labels=GxE)) +
  geom_point( aes(color=GxE), size=3.5) + 
  geom_line( aes(color=GxE), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols=vars(r_eu), rows=vars(alpha), 
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs)
             #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title2a, subtitle=subtitle2) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + 
  ylab("% inflation") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"))
x11(width=1024,height=768)

x11(width=1024,height=768)
plot2b
ggsave("plot2_infl_gxe_in_h2.png")
dev.off()

#-------------------------------------------------------------------------------
title2b <- expression(paste("2: Multiple confounding, bias: impact of GxE term on ",R^2))

r2_ref <- plot2_rsqs %>% filter( r_ge==0 & r_eu==0 & alpha==1 ) 
##!!! CHECK: REFERENCE VALUE FOR RSQS

plot2b <- ggplot(plot2_rsqs, aes(x=r_ge, y=value, color=GxE, shape=GxE)) +
  geom_point( aes(color=GxE), size=3.5) + 
  geom_line( aes(color=GxE), size=1) +
  #geom_hline(yintercept = h2_assumption, color = "black", linetype = "longdash", size = 0.5) +
  scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  # cowplot::theme_cowplot() +
  # ggthemes::theme_hc()+
  facet_grid(cols=vars(r_eu), rows=vars(alpha), 
             labeller=labeller(r_eu=r_eu_labs, alpha=alpha_labs), 
             #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title2b, subtitle=subtitle2) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) +
  ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("No bias","Modest bias","Strong bias"),
                        labels=gxe_labs
                        #type = c("cornflowerblue", "springgreen3", "orchid4")
  )
x11(width=1024,height=768)
plot2b
ggsave("plot2_rsq.png")
dev.off()










######################### Section 2 ###########################################
# -- Trait binary
# -- Trait follows normality assumptions in population (no stratification, etc.)
# -- Samples can be biased.
##############################################################################
###############################################################################
## Different prevalence rates can be tested.
## For the binary case, the liability threshold model will be followed.
## This procedure requires estimation of both a continuous and a probit model.
## Then, heritability is estimated from the probit model, with
## an adjustment that considers the prevalence rate.



sim_bin0 <- function(r_ge, beta_params, var_sampling, k, h2_g, n = 1e6, n_smpl=1e4) {
  h2_e <- 1 - h2_g
  r_cov <- r_ge*(h2_g^.5)*(h2_e^.5) ## adjustment: non-diagonals are cov, not corr
  sigma <- matrix(c(h2_g, r_cov,
                    r_cov, h2_e), nrow = 2)
  X <- rmvnorm(n, c(0,0), sigma)
  G <- X[,1]
  epsilon <- X[,2]
  Y <- G + epsilon
  ## binarization starts here
  t_threshold <- quantile(Y,1-k,digits=4) ## translate prevalence
  y_flg <- 1*(Y>t_threshold) ## identify obs over threshold: error considered
  # z <- dnorm(qnorm(k)) ## get height at k (normal is symmetric)
  z <- dnorm(t_threshold) ## get height at k (normal is symmetric)
  popu <- tibble(G = G,
                 E = epsilon,
                 Binary = y_flg,
                 Trait = Y,
  )
  ## sampling starts here
  ix_ctrls <- y_flg==0
  x_scaled <- normalize_x(popu[ix_ctrls,] %>% pull(var_sampling))
  p_sample <- dbeta(x_scaled,beta_params[1],beta_params[2])
  ctrls <- sample_n(popu[ix_ctrls,], n_smpl/2, replace=F, weight=p_sample) ## biased
  cases <- sample_n(popu[ix_ctrls==F,], n_smpl/2, replace=F) ## random
  list(popu=popu, smpl=rbind(cases,ctrls), z=z, k=k)
}

###############################################################################
# fit.samps=glm(y[samps]~x[samps]) # fit to biased sample of data
# # note that cor(x[samps],y[samps])^2 gives the exact same estimate, 1-var(y-x)/var(y) differs as slope!=1
# h2.hat.samps=var(predict(fit.samps))/var(fit.samps$y) # == 1-var(fit.samps$residuals)/var(fit.samps$y) 
# corrected.h2.hat.samps=h2.hat.samps*var(fit.samps$y)/var(y) # similar correction to Equation 23 Lee et al

# b.fit.samps=glm(b.y[samps]~offset(x[samps]),family=binomial(link=probit)) # fit LTM to sam
# b.h2.hat.samps.o=var(predict(b.fit.samps))*z^2/var(b.fit.samps$y) # ==var(x[samps])*z^2/var(b.fit.samps$y) # observed scale h2
# b.h2.hat.samps.l=b.h2.hat.samps.o*K*(1-K)/z^2 # liability scale h2 Equation 17 Lee et al 2011
# # or use ascertainment correction version
# P=mean(b.y[samps]) # ascertained case rate
# b.h2.hat.samps.l.cc=b.h2.hat.samps.l*(P*(1-P))/(K*(1-K)) # Equation 23 of Lee at al 2011

# 
# k <- .01
# z <- dnorm(qnorm(k))
# data_ <- samples_bin[[2]]
# linear_popu <- glm(Binary ~ offset(G), data=data_$smpl, family=binomial(link=probit))
# h2_obs <- var(predict(linear_popu))
# h2_obs
# h2_obs*((k*(1-k))^2)/(var(linear_popu$y)*z^2)
# 


get_h2_bin <- function(dat) {
  smpl <- dat$smpl
  popu <- dat$popu
  var_popu <- var(popu$Trait)
  se_smpl <- 
  z <- dat$z
  k <- dat$k
  # z_smpl <- dnorm(.5)
  # linear0 <- glm(Trait ~ offset(G), data=smpl ) ## estimate continuous model
  probit0 <- glm(Binary ~ offset(G), data=smpl, family=binomial(link=probit)) ## estimate probit
  h2_smpl_obs <- var(predict(probit0))*z^2/var(probit0$y)
  h2_smpl_lia <- h2_smpl_obs*k*(1-k)/z^2
  # h2_smpl_lia <- h2_smpl_obs*k*(1-k)/(z^2)
  h2_smpl_fix <- h2_smpl_lia*.5^2/(k*(1-k))
  ## Assumption: K and p
  # h2_lia <- h2_obs*k*(1-k)/z^2 ## Lee et al (2011) adjustment, eq 17
  # h2_lia_corr <- h2_lia*(.5^2)/(k*(1-k)) ## Lee et al (2011) adjustment, eq 17
  list(h2_obs_est=h2_smpl_obs,
       h2_lin_est=h2_smpl_lia,
       h2_fix=h2_smpl_fix,
       h2=var(popu$G)
       )
}

h2_range <- c(.01, .02, .05, .1)
prevalence_range <- c(.01, .1, .5) ## same range as Lee et al (2011)
# prevalence_range <- c(.001, .01, .1, .2) ## same range as Lee et al (2011)

beta_range <- list( c(20,1), c(5,1),c(1,1),c(1,5), c(1,20) )
# sampling_grid <- expand.grid(r_range, beta_range, c("Outcome"), prevalence_range, h2_range)
sampling_grid <- expand.grid(r_range, beta_range[3], c("Trait"), prevalence_range, h2_range)
n_scenarios <- nrow(sampling_grid)

###############################################################################


## generate population and sample
samples_bin <- pmap(list(sampling_grid[,1], sampling_grid[,2],
                         sampling_grid[,3], sampling_grid[,4], sampling_grid[,5]),
                    sim_bin0)
## get estimates
h2_bin <- do.call(rbind.data.frame, ## this stores output in df instead of list
                  map(samples_bin, get_h2_bin))


results_bin0 <- cbind(tibble(r_ge=sampling_grid[,1],
                            alpha=unname(unlist(cbind.data.frame(sampling_grid[,2])[1,])),
                            beta=unname(unlist(cbind.data.frame(sampling_grid[,2])[2,])),
                            prevalence_rate=sampling_grid[,4],
                            h2_popu=sampling_grid[,5]),
                     h2_bin)



results_bin0  %>% 
  filter( r_ge==0 )

# It works!!

###############################################################################
# Effect of confounding (partial)
###############################################################################

plot30_df <- results_bin0 %>% 
  mutate(value=h2_fix ) %>%
  mutate(inflation=inflate_x(value,h2_popu) ) %>% 
  mutate("key"=rep("Heritability estimate",n_scenarios))

title30 <- paste("Binary Trait: G-E confounding, random samples. Y = G + E (E is unobserved)")
subtitle30 <- expression(paste("Column-wise: Population ",h^2,". Row-wise: prevalence rate"))
plot30 <- ggplot(plot30_df, aes(x=r_ge, y=value)) +
  geom_point( aes(color=key), size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(aes(yintercept = h2_popu), color = "black", 
             linetype = "longdash", size = 0.5) +
  # scale_y_continuous(limits=ylim_est, breaks=seq(ylim_est[1], ylim_est[2], .1)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(prevalence_rate), 
             labeller=labeller(alpha=alpha_labs) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title30, subtitle=subtitle30) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("estimate") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate", "R-square") )
x11(width=1024,height=768)
plot30
ggsave("plot_her_diff_h2_bin.png")
# dev.off()

#-------------------------------------------------------------------------------
plot30_infl <- ggplot(plot30_df, aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  # scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(prevalence_rate) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title30, subtitle=subtitle30) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("inflation %") +
  scale_colour_discrete(name="",
                        #breaks=c("E Beta", "PGS Beta", "R-square"),
                        labels=c("Heritability estimate"),
                        type=c("orchid4"))
x11(width=1024,height=768)
plot30_infl
ggsave("plot_her_diff_h2_infl_bin.png")
# dev.off()


results_bin0 %>% select(h2_popu,r_ge, prevalence_rate, h2_fix)

###############################################################################
# Effect of sample bias
##############################################################################

beta_range <- list( c(20,1), c(5,1),c(1,1),c(1,5), c(1,20) )
# sampling_grid <- expand.grid(r_range, beta_range, c("Outcome"), prevalence_range, h2_range)
sampling_grid <- expand.grid(r_range, beta_range, c("Trait"), prevalence_range, h2_range)

###############################################################################

samples_bin <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                         sampling_grid[,3], sampling_grid[,4], sampling_grid[,5]), 
                    sim_bin0)

h2_bin <- do.call(rbind.data.frame, ## this stores output in df instead of list
                  map(samples_bin, get_h2_bin))

results_bin1 <- cbind(tibble(r_ge=sampling_grid[,1],
                             sample_bias=sampling_grid[,2],
                             alpha=unname(unlist(cbind.data.frame(sampling_grid[,2])[1,])),
                             beta=unname(unlist(cbind.data.frame(sampling_grid[,2])[2,])),
                             prevalence_rate=sampling_grid[,4],
                             h2_popu=sampling_grid[,5]),
                      h2_bin)
n_scenarios <- nrow(results_bin1)
print(results_bin1, digits=3)


###############################################################################


cat(bias_labs)

plot31_df <- results_bin1 %>% 
  mutate(value=h2_fix ) %>%
  mutate(inflation=inflate_x(value,h2_popu) ) %>% 
  mutate("key"=rep("Heritability estimate",n_scenarios))%>%
  mutate(Samples=case_when((alpha==1 & beta==20)~bias_labs[5],
                               (alpha==1 & beta==5)~bias_labs[4],
                               (alpha==1 & beta==1)~bias_labs[1],
                               (alpha==5 & beta==1)~bias_labs[2],
                               (alpha==20 & beta==1)~bias_labs[3]))


#-------------------------------------------------------------------------------
plot31_infl <- ggplot(plot31_df, aes(x=r_ge, y=inflation, 
                                     group=Samples, color=Samples, shape=Samples)) +
  geom_point( aes(color=Samples), size=3.5) + 
  geom_line( aes(color=Samples), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  # scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(prevalence_rate) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title30, subtitle=subtitle30) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("inflation %")
  # scale_colour_discrete(name="",
  #                       #breaks=c("E Beta", "PGS Beta", "R-square"),
  #                       labels=c("Heritability estimate"),
  #                       type=c("orchid4"))
x11(width=1024,height=768)
plot31_infl
ggsave("plot_her_diff_h2_infl_bin_her2.png")
# dev.off()


###############################################################################
# Effect of confounding (full)
###############################################################################

sim_bin0_random <- function(r_ge, var_sampling, k, h2_g, n = 1e6, n_smpl=1e4) {
  h2_e <- 1 - h2_g
  r_cov <- r_ge*(h2_g^.5)*(h2_e^.5) ## adjustment: non-diagonals are cov, not corr
  sigma <- matrix(c(h2_g, r_cov,
                    r_cov, h2_e), nrow = 2)
  X <- rmvnorm(n, c(0,0), sigma)
  G <- X[,1]
  epsilon <- X[,2]
  Y <- G + epsilon
  ## binarization starts here
  t_threshold <- quantile(Y,1-k,digits=4) ## translate prevalence
  y_flg <- 1*(Y>t_threshold) ## identify obs over threshold: error considered
  # z <- dnorm(qnorm(k)) ## get height at k (normal is symmetric)
  z <- dnorm(t_threshold) ## get height at k (normal is symmetric)
  popu <- tibble(G = G,
                 E = epsilon,
                 Binary = y_flg,
                 Trait = Y,
  )
  ## sampling starts here
  smpl <- sample_n(popu, n_smpl, replace=F)
  list(popu=popu, smpl=smpl, z=z, k=k)
}


h2_range <- c(.2,.5,.8)
prevalence_range <- c(.001, .01, .1, .2, .5) ## same range as Lee et al (2011)
sampling_grid <- expand.grid(r_range, c("Trait"), prevalence_range, h2_range)

###############################################################################

samples_bin <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
                         sampling_grid[,3], sampling_grid[,4]), 
                    sim_bin0_random)

h2_bin <- do.call(rbind.data.frame, ## this stores output in df instead of list
                  map(samples_bin, get_h2_bin))


results_bin2 <- cbind(tibble(r_ge=sampling_grid[,1],
                             prevalence_rate=sampling_grid[,3],
                             h2_popu=sampling_grid[,4]),
                      h2_bin)
n_scenarios <- nrow(results_bin2)
print(results_bin2, digits=3)


###############################################################################

plot32_df <- results_bin2 %>% 
  mutate(value=h2_lin_est) %>%
  mutate(inflation=inflate_x(value,h2_popu) ) %>% 
  mutate("key"=rep("Heritability estimate",n_scenarios))


#-------------------------------------------------------------------------------
plot32_infl <- ggplot(plot32_df,  aes(x=r_ge, y=inflation, colour=key)) +
  geom_point( aes(color=key), shape=17, size=3.5) + 
  geom_line( aes(color=key), size=1) +
  geom_hline(yintercept = 0, color = "black", linetype = "longdash", size = 0.5) +
  # scale_y_continuous(limits=c(-100,20)) +
  ggplot2::theme_bw() +
  facet_grid(cols = vars(h2_popu), rows=vars(prevalence_rate) #scales = "free"
  )  +
  theme(legend.position= "bottom",
        plot.title = element_text(size=20),
        plot.subtitle = element_text(size=18),
        plot.legend = element_text(size=16),
        panel.background= element_rect(fill= "white", colour="grey"),
        #plot.background= element_rect(fill= "white", colour= 'white'),
        panel.grid.major.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.x= element_line(color= "grey",linetype =2),
        panel.grid.minor.y= element_line(color= "grey",linetype =2)
  ) +
  labs(title=title30, subtitle=subtitle30) + 
  xlab(expression(paste(rho, " (G-E correlation)"))) + ylab("inflation %")
# scale_colour_discrete(name="",
#                       #breaks=c("E Beta", "PGS Beta", "R-square"),
#                       labels=c("Heritability estimate"),
#                       type=c("orchid4"))
x11(width=1024,height=768)
plot32_infl
ggsave("plot_her_diff_h2_infl_bin_conf_random.png")
# dev.off()





















# 
# ###############################################################################
# 
# sim_bin1 <- function(r_ge, beta_params, var_sampling, k, h2_g, n = 1e6, n_smpl=1e3) {
#   h2_e <- 1-h2_g
#   r_cov <- r_ge*((h2_g*h2_e)^.5) ## adjustment: non-diagonals are cov, not corr
#   sigma_cov <- matrix(c(h2_g, r_cov,
#                         r_cov, h2_e), nrow = 2)
#   # sigma_cor <- cov2cor(sigma_cov)
#   X <- rmvnorm(n, c(0,0), sigma_cov)
#   G <- X[,1]
#   E <- X[,2]
#   epsilon <- rnorm(n, 0, h2_e^.5) ## same var as unobs
#   Y <- G +  E + epsilon ## G and E fully observed
#   ## binarization starts here
#   t_threshold <- quantile(Y,1-k) ## translate prevalence
#   y_flg <- 1*(Y>t_threshold) ## identify obs over threshold: error considered
#   z <- dnorm(t_threshold) ## get prob of quantile in normal distribution
#   popu <- tibble(PGScore = G,
#                  E = E,
#                  Binary = y_flg,
#                  Outcome = Y)
#   ## sampling starts here
#   ix_ctrls <- y_flg==0
#   x_scaled <- normalize_x(popu[ix_ctrls,] %>% pull(var_sampling))
#   p_sample <- dbeta(x_scaled,beta_params[1],beta_params[2])
#   ctrls <- sample_n(popu[ix_ctrls,], n_smpl/2, replace=F, weight=p_sample) ## biased
#   cases <- sample_n(popu[ix_ctrls==F,], n_smpl/2, replace=F) ## random
#   list(popu=popu, smpl=rbind(cases,ctrls), z=as.double(z), k=k)
# }
# 
# 
# 
# 
# get_h2_pgs_bin <- function(dat) {
#   smpl <- dat$smpl
#   popu <- dat$popu
#   var_popu <- var(popu$Outcome)
#   z <- dat$z
#   k <- dat$k
#   linear0 <- glm(Outcome ~ E, data=smpl ) ## estimate continuous model0
#   linear1 <- glm(Outcome ~ PGScore + E, data=smpl ) ## estimate continuous model1
#   probit0 <- glm(Binary ~ offset(E), data=smpl, 
#                  family=binomial(link=probit)) ## estimate probit under H0
#   probit1 <- glm(Binary ~ offset(PGScore + E), data=smpl, 
#                  family=binomial(link=probit)) ## estimate probit under H1
#   
#   h2_popu <- z^2*var(popu$E)/var(popu$PGScore+popu$E)
#   h2_smpl_obs <- (z^2)*(1 - var(probit0$linear.predictors)/var(probit1$linear.predictors))
#   h2_smpl_lia <- h2_smpl_obs*k*(1-k)/z^2
#   h2_smpl_fix <- h2_smpl_lia*(.5^2)/k*(1-k)
#   list(h2_popu_est=as.double(h2_popu), 
#        h2_obs_est=as.double(h2_smpl_obs),
#        h2_lia_est=as.double(h2_smpl_lia),
#        h2_fix=as.double(h2_smpl_fix),
#        var_popu=var_popu,
#        z=z,
#        k=k)
#   }
# 
# 
# 
# 
# h2_range <- c(.2, .5, .8)
# prevalence_range <- c(.001, .01, .1, .2, .5) ## same range as Lee et al (2011)
# # prevalence_range <- c(.001, .01, .1, .2) ## same range as Lee et al (2011)
# 
# beta_range <- list( c(20,1), c(5,1),c(1,1),c(1,5), c(1,20) )
# # sampling_grid <- expand.grid(r_range, beta_range, c("Outcome"), prevalence_range, h2_range)
# sampling_grid <- expand.grid(c(0), beta_range[3], c("Outcome"), prevalence_range, h2_range)
# 
# ###############################################################################
# 
# samples_bin <- pmap(list(sampling_grid[,1], sampling_grid[,2], 
#                          sampling_grid[,3], sampling_grid[,4], sampling_grid[,5]), 
#                     sim_bin1)
# 
# h2_bin <- do.call(rbind.data.frame, ## this stores output in df instead of list
#                   map(samples_bin, get_h2_pgs_bin))
# 
# results_bin <- cbind(tibble(r_ge=sampling_grid[,1],
#                             alpha=unname(unlist(cbind.data.frame(sampling_grid[,2])[1,])),
#                             beta=unname(unlist(cbind.data.frame(sampling_grid[,2])[2,])),
#                             prevalence_rate=sampling_grid[,4],
#                             h2_popu=sampling_grid[,5]),
#                      h2_bin)
# n_cases <- nrow(results_bin)
# print(results_bin, digits=3)
# 
# 
# 

