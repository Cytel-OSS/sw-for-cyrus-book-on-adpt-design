###########################################################################################
# This code supports the optimal Jennison and Turnbull (JT) design discussed in Section 5.4
# This adaptive design maximizes unconditional power subject to a fixed expected sample size,
# denoted by "targetn", at delta=delta_target=delta.tilde, the smallest clinically meaningful delta.
#
# Run this entire code. It will create the csv file "Delta_Power_ESS_JT.csv" first.
# (Warning. This program can take about 45 minutes to run.)
# It will then call "Generate_JT_Plots.R". This will create plots of
# unconditional power and expected sample size for JT design optimized at delta=delta.tilde
# generally the smallest clinically meaningful delta; aka delta.min in other programs
# In addition, it will create conditional plots of the optimal SSR rule and 
# the corresponding conditional power at delta=delta.tilde. 
#
# ce, c2 and cf are stage-one, stage-two and futility boundaries of the base case design
# The default values of ce and c2 are the Lan-DeMets critical values for a two-stage, equally spaced, one-sided
# level-0.025 group sequential design. You and change these critical values as needed
# cf is a non-binding futility boundary.You can change as needed. 
# If you do not want to stop for futility, choose cf=-10
###########################################################################################

rm(list=ls())
library(tidyverse)

########################################################################
# Input parameters for a base case 2-stage GSD with SSR adaptations######
alpha <- 0.025 # one sided type-1 error
ce <- 2.96258805 # Look 1 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
c2 <- 1.96859564 # Look 2 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
cf <- -1 # Non-binding futility boundary (set to -10 if no futility boundary is desired)
n1 = 85 # stage-1 sample size #########################################
n2 = 170 # stage-2 sample size ########################################
k <- 1.5 # multiplier for maximum sample size re-estimation ##############
#
delta0 <- 0 # delta under null ########################################
delta.target <- delta.tilde <- 7 # smallest clinically meaningful delta for JT optimal design
delta.true <- seq(6, 16, 1) # Range of deltas for plotting power and ESS curves of optimal design
sigma <- 20 # subject level standard deviation##########################
#
targetn <- 230  #ESS constraint for Optimal JT-design (optimized at delta=delta.target = delta.tilde) 

#
n2min <- n2     # minimum final sample size after SSR#################
n2max <- n2*k   # maximum final sample size after SSR#################
##
w1 <- sqrt(n1/n2)                # stage 1 weight for CHW combination statistic
w2 <- sqrt((n2 - n1)/n2)         # stage 2 weight for CHW combination statistic
##
####################################################################################

## Preliminaries ###################################################################

## To prevent R from creating an Rplots.pdf file when this script is executed non-interactively.
options(device = function(...) {
      grDevices::pdf(NULL)
})

# Sourcing the helper functions from the tools directory
tryCatch(
  suppressWarnings(source(file.path("tools", "helper.R"), local = .GlobalEnv)),
  error = function(first.error) {
    source(
      file.path("..", "..", "tools", "helper.R"),
      local = .GlobalEnv
    )
  }
)

## Setting up the directories
base.dir <- get.base.dir(
  cur.dir = getwd(),
  sec.dir = "Chapter 5/Sec 5.4/"
)

prog.dir <- base.dir
out.dir <- file.path(base.dir, "Results")
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

prog.in<-file.path(prog.dir, "optimal_pz_fns_v4_unified.R")
data.out<-file.path(out.dir, "Delta_Power_ESS_JT.csv")
####################################################################################

source(prog.in)

Power_JT <- rep(0,length(delta.true))
ESS_JT <- rep(0,length(delta.true))


##----------------------------------------------------------------------------------------------
### Finding gamma for JT design

gam.min<-0.000001     # min gamma (range of gamma)
gam.max<-0.003        # max gamma (range of gamma)
stepsize <- 1         # granularity for finding optimal n2 star in CJT method, if = 1 then using integer values only
search_z1_increment_jt <- 0.001 # granularity for finding z1 values where sample size is increased in CJT method
search_z1_min_jt <- -4          # search range for start of ssr region on z scale in CJT method
search_z1_max_jt <- 4           # search range for end of ssr region on z scale in CJT method
lookup_table_increments <- 0.001 # granularity for finding closest z1 value in lookup table for faster implementation of CJT rule

nsteps <- 20

################################################################################

# Check feasibility of requested expected sample size, "targetn"
Ez1 <- delta.target * sqrt(n1) / (2 * sigma)

p_continue <- pnorm(ce, mean = Ez1) -
  pnorm(cf, mean = Ez1)

ESS_max <- n1 * (1 - p_continue) +
  n2max * p_continue

cat("Requested ESS:", targetn, "\n")
cat("Theoretical maximum ESS:", ESS_max, "\n")

if (targetn > ESS_max) {
  stop(sprintf(
    "Requested ESS = %.4f exceeds maximum possible ESS = %.4f",
    targetn, ESS_max
  ))
}


## Find gamma
gamm <- find_gam(targetn=targetn, gam_min=gam.min, gam_max=gam.max, nsteps=nsteps,
                           n1, n2, n2min, n2max, bdry=c2, w1, w2, ce=ce, cf=cf, 
                           theta=delta.target,
                           sigma, theta_tilde=delta.target,
                           revenue, cost, objective, stepsize,
                           search_z1_min_jt, search_z1_max_jt,
                           search_z1_increment_jt, mc = 1e5,
                           revenue_bound = NULL, theta_revenue_bound = NULL)

## Finding Operating characteristics of JT design across a range of deltas
for(i in 1:length(delta.true)){
  
  Power_JT[i] <-uncond_pwr_jt2(n1 = n1, n2 = n2, n2min = n2min, n2max = n2max, bdry = c2,
                            w1 = w1, w2 = w2,  ce=ce, cf=cf, theta = delta.true[i],
                            sigma = sigma,
                            theta_tilde = delta.target, gam = gamm,
                            revenue = revenue, cost = cost, objective = objective,
                            stepsize = stepsize,
                            search_z1_min_jt = search_z1_min_jt,
                            search_z1_max_jt = search_z1_max_jt,
                            search_z1_increment_jt = search_z1_increment_jt,
                            revenue_bound = NULL,
                            theta_revenue_bound = NULL)
  
  ESS_JT[i] <- avgn_jt2(n1 = n1, n2 = n2, n2min = n2min, n2max = n2max, bdry = c2,
                     w1 = w1, w2 = w2,  ce=ce, cf=cf, theta = delta.true[i],
                     sigma = sigma, theta_tilde = delta.target, gam = gamm,
                     revenue = revenue, cost = cost, objective = objective, stepsize = 0.1,
                     search_z1_min_jt, search_z1_max_jt,
                     search_z1_increment_jt, mc = 1e5,
                     revenue_bound = NULL, theta_revenue_bound = NULL)
  
  
  
}

df.JT<-data.frame(delta=delta.true, gamm, ESS_JT, Power_JT)

write.table(df.JT, data.out, sep=",", row.names=FALSE)



####### dataframe of delta.true versus ESS ####################################################################
ESS_JT_df <- data.frame(
  delta.true = delta.true,
  ESS_JT = ESS_JT
)

print(ESS_JT_df)

##########################################################################################
# Now generating the JT design plots ################
prog.in<-file.path(prog.dir, "Generate_JT_Plots.R")
source(prog.in)

##########################################################################################
