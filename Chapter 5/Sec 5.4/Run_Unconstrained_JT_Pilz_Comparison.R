
## This code can be used to obtain JT and matching PILZ designs that have the same unconditional power, "power.target" at delta=delta_min
## using the "find_gam_match_pow(power.target, ...)" function as was used in Figure 1 of the the Mehta et al (2021) paper on OPZ

## Or

## It can be used to create a JT design having a desired  expected sample size "targetn"  at delta=delta_min
## by using the "find_gam(targetn, ...)" function as is used for describing the JT design in book chapter 4 

## Run this entire code first in order to create the optimal JT and matching optimal PILZ designs having the same power,"target.power"
## and saving the results in Delta_Power_ESS_JT.csv and Delta_Power_ESS_Pilz.csv files
## ## Note that it can take a long time to create Delta_Power_ESS_Pilz.csv

 ## or

## If you only want to create a JT design having some desired expected sample size, "targetn", as in book chapter 4,
## Then run this code through line 135 only. And replace "find_gam_match_pow(power.target, ...)" with "find_gam(targetn, ...)"
## Don't bother to create the PILZ design (line 136 onward)

## After that, run the "Generate_JT_PILZ_Plots.r" code. Be alert to comment or uncomment code for plotting Pilz designs as needed

###VIMP! DUE TO MONTE CARLO SEARCH THE VALUE OF GAMMA CAN CHANGE SLIGHTLY FROM RUN TO RUN

rm(list=ls())

## Paths and directories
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
# #base.dir <-file.path("D:\\Cyrus-Office\\Papers\\Adaptive\\MehtaPapers\\Optimal Promising Zone Designs\\Software\\PILZ-JT comparison")

# root <- getwd()
# base.dir<-file.path(root, "Adaptive with PILZ-JT comparison")

# source(file.path(base.dir, "Programs", "optimal_pz_fns_v4(match power).R"))
# source(file.path(base.dir, "Programs", "Optimization_functions_PilzDesigns.R"))

# Setting up the base directory for executing this code
base.dir <- get.base.dir(
  cur.dir = getwd(),
  sec.dir = "Chapter 5/Sec 5.4/"
)

source(file.path(base.dir, "optimal_pz_fns_v4(match power).R"))
source(file.path(base.dir, "Optimization_functions_PilzDesigns.R"))

## Design Inputs
sigma <- 1    

k <- 2
n1 <- 85                                         # stage 1 total sample size
n2 <- 170                                        # planned final sample size
n2min <- n2                                      # minimum final sample size after SSR
n2max <- n2*k                                  # maximum final sample size after SSR

w1 <- sqrt(n1/n2)                                # stage 1 weight for CHW combination statistic
w2 <- sqrt((n2 - n1)/n2)                         # stage 2 weight for CHW combination statistic

ce <- 2.96258805                                 # early efficacy boundary 
c2 <- 1.96859564                                 # efficacy boundary at second look
#cf <- 1
cf <- -1     

delta0 <- 0                                     # delta under null
delta.true <- seq(0.3, 0.8,0.05)                # true/simulation/response generation delta delta
delta.target <- delta.tilde <- 0.35             # target delta used for finding gamma/lambda


power.target <- 0.75
targetn= 222.5906 #230                            # desired power at the target delta

## Saving results
Power_Pilz <- rep(0,length(delta.true))
ESS_Pilz <- rep(0,length(delta.true))

Power_JT <- rep(0,length(delta.true))
ESS_JT <- rep(0,length(delta.true))


##----------------------------------------------------------------------------------------------
### Finding gamma for JT design


gam.min<-0.000001               # min gamma (range of gamma)
gam.max<-0.003                  # max gamma (range of gamma)
stepsize <- 1                   # granularity for finding optimal n2 star in CJT method, if = 1 then using integer values only
search_z1_increment_jt <- 0.001 # granularity for finding z1 values where sample size is increased in CJT method
search_z1_min_jt <- -4          # search range for start of ssr region on z scale in CJT method
search_z1_max_jt <- 4           # search range for end of ssr region on z scale in CJT method
lookup_table_increments <- 0.001 # granularity for finding closeset z1 value in lookup table for faster implementation of CJT rule

nsteps <- 20


#switch between these two functions depending on whether Fig 1 of paper (i.e. matching powers)
## or 
## JT section of Book Chapter 4 (i.e. Optimal JT while constraining expected sample size)
# gamm <- find_gam_match_pow(target.pow=power.target, gam_min=gam.min, gam_max=gam.max, nsteps=nsteps,
#                            n1, n2, n2min, n2max, bdry=c2, w1, w2, ce=ce, cf=cf, theta=delta.target,
#                            sigma, theta_tilde=delta.target,
#                            revenue, cost, objective, stepsize,
#                            search_z1_min_jt, search_z1_max_jt,
#                            search_z1_increment_jt, mc = 1e5,
#                            revenue_bound = NULL, theta_revenue_bound = NULL)

# 
gamm <- find_gam(targetn=targetn, gam_min=gam.min, gam_max=gam.max, nsteps=nsteps,
                           n1, n2, n2min, n2max, bdry=c2, w1, w2, ce=ce, cf=cf, theta=delta.target,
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
#write.table(df.JT, file.path(base.dir,"Results", "Delta_Power_ESS_JT.csv"), sep=",", row.names=FALSE)
#write.table(df.JT, file.path(base.dir,"Results.cf.-1", "Delta_Power_ESS_JT.csv"), sep=",", row.names=FALSE)
write.table(df.JT, file.path(base.dir, "Delta_Power_ESS_JT.csv"), sep=",", row.names=FALSE)

###############################################################################################################

### Finding lambda for Pilz design. NOT NEEDED FOR BOOK PROJECT. PILZ DESIGNS ARE NOT USED IN BOOK PROJECT
#### This code can be skipped to save time if we are only interested the obtaining a JT design with some desired ESS
#### However it may be necessary for a file named
#### Delta_Power_ESS_Pilz.csv to have beem created and stored in the Results.cf.-1 directory
##### from some earlier run of Run_Unconstrained_JT_Pilz_Comparison.R when the goal was to create a JT and a PILZ design
##### that match onpower at delta = delta_min

x <- get.lambda.stop(target.power=power.target, cf=cf, ce=ce, c2=c2, n1=n1, n2=n2, k=k,
                     delta0=delta0, delta.target=delta.target,
                     sigma=sigma, n.sim=100000, seed=NULL)

lambda <- x$opt.lambda

## Finding Operating characteristics of Pilz design across a range of deltas
for(i in 1:length(delta.true)){

  z1 <- get.z1(delta=delta.true[i], delta0, n1, sigma, seed=NULL, n.sim=100000)

  SS.df <- bind_rows(lapply(z1, get.n2star.stop, lambda=lambda,
                            delta.target=delta.target, delta0=delta0, delta.true=delta.true[i],
                            sigma=sigma, c2=c2, ce=ce, cf=cf,
                            n1=n1, n2=n2, k=k))

  Power_Pilz[i] <- mean(SS.df$CondProb)
  ESS_Pilz[i] <- mean(SS.df$n2star.final)

}

df.Pilz <- data.frame(delta=delta.true, lambda, ESS_Pilz, Power_Pilz)
#write.table(df.Pilz, file.path(base.dir, "Results", "Delta_Power_ESS_Pilz.csv"), sep=",", row.names = FALSE)
#write.table(df.Pilz, file.path(base.dir, "Results.cf.-1", "Delta_Power_ESS_Pilz.csv"), sep=",", row.names = FALSE)
write.table(df.Pilz, file.path(base.dir, "Delta_Power_ESS_Pilz.csv"), sep=",", row.names = FALSE)
##-----------------------------------------------------------------------------------------------------------------
#################################################################################################################


####### dataframe of delta.true versus ESS####################################################################
ESS_JT_df <- data.frame(
  delta.true = delta.true,
  ESS_JT = ESS_JT
)

print(ESS_JT_df)

