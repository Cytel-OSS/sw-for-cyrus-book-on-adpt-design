# These programs are for comparing the JT and CPZ designs. Run them in the following sequence:
# (1) Run CPZ_Run.r to get the CPZ results
# (2) Run Run_JT.r to get the JT results that match on ESS for each delta in deltavec
# (3) Run GeneratePlots.r to see the plots
# All the functions are in optimal_pz_fns_v4(match power).r

rm(list=ls())

library(tidyverse)
 
############################################################################################################
## Preliminaries ###########################################################################################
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

# Setting up the base directory for executing this code
base.dir <- get.base.dir(
      cur.dir = getwd(),
      sec.dir = "Chapter 5/Sec 5.5/"
)

prog.dir <- base.dir
out.dir <- file.path(base.dir, "Results")
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

# root <- getwd()
# base.dir<-file.path(root, "Adaptive with JT-CPZ comparison")
# prog.dir <- file.path(base.dir, "Programs")
# out.dir <- file.path(base.dir, "Results")
prog.in<-file.path(prog.dir, "optimal_pz_fns_v4(match power).R")
data.out<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
############################################################################################################

############################################################################################################
## Input files #############################################################################################
source(prog.in)
############################################################################################################

############################################################################################################
## Specify all input parameters below: #####################################################################

# Inputs for CPZ design
sigma <- 20                                        # fixed standard deviation for normal endpoint
delta.min <- 7  ### 7/20 =0.35                 # delta min of interest for power curve  
delta.max <- 10                                  # delta max of interest for power curve
delta.tilde <- 7                              # reference delta for CP calculations (smallest clinically meaningful delta)
deltavec <- seq(delta.min, delta.max, 0.01*sigma)

n1 <- 85                                         # stage 1 total sample size (base-case GSD)
n2 <- 170                                        # planned final sample size (base-case GSD)
k <- 2
n2min <- n2                                      # minimum final sample size after SSR
n2max <- n2*k                                  # maximum final sample size after SSR

w1 <- sqrt(n1/n2)                                # stage 1 weight for CHW combination statistic
w2 <- sqrt((n2 - n1)/n2)                         # stage 2 weight for CHW combination statistic

ce <- 2.96258805                            # efficacy boundary at first look
c2 <- 1.96859564                             # efficacy boundary at second look
cf <- -1

cp_max <- 0.9 #seq(0.75, 0.9, 0.05)   # max CP required by sponsor
cp_min <- seq(0.2, 0.9, 0.05)  # min CP demanded by sponsor to justify SSR 
############################################################################################################

Delta.Power.ESS.list<-list()
Delta.Power.ESS.list2<-list()


###------------------------------------------------------------------------------------------------------------------------
for(r in 1:length(cp_max)){
# for(r in 1:1){
  targetcp <- cp_max[r]
  
  for(l in 1:length(cp_min)){
  # for(l in 1:1){
    # Conditional power calculations will be performed at theta_tilde
    theta_cp <- delta.tilde
    
    # Lower end of the promising zone
    z1min <- promzone_min_z1(n1 = n1, n2x = n2max, bdry = c2, w1 = w1, w2 = w2,
                              theta_cp = theta_cp, sigma = sigma, cp_bound = cp_min[l])
    
    # conditional power at lowest theta is 0.552 at minimum sample size
    cpmin <- cp(n1 = n1, n2x = n2, z1 = z1min, bdry = c2,
                w1 = w1, w2 = w2, theta_cp = theta_cp, sigma = sigma,
                ce = ce, cf= cf)
    
    # Upper end of the promising zone
    z1max <- cp_to_z1(n1 = n1, n2x = n2, cp = cp_max[r], bdry = c2,
                      w1 = w1, w2 = w2, theta_cp = theta_cp, sigma = sigma)
    
    # Expected sample size for CPZ for each theta in range of interest
    avgnvec <- vapply(X = deltavec, FUN = avgn_ssrslope, FUN.VALUE = numeric(1),
                      n1 = n1, n2 = n2, n2min = n2min, n2max = n2max, bdry = c2,
                      w1 = w1, w2 = w2, ce=ce, cf=cf, sigma = sigma,
                      theta_tilde = delta.tilde,
                      targetcp = targetcp, cpmin = cp_min[l], cpmax = cp_max[r])
    
    
    # Unconditional power of CPZ at each theta
    ucpslopevec <- vapply(X = deltavec, FUN = uncond_pwr_ssrslope,
                          FUN.VALUE = numeric(1),
                          n1 = n1, n2 = n2, n2min = n2min, n2max = n2max,
                          bdry = c2, w1 = w1, w2 = w2, ce=ce, cf=cf, sigma = sigma,
                          theta_tilde = delta.tilde, targetcp = targetcp,
                          cpmin =  cp_min[l], cpmax = cp_max[r])
    
    Delta.Power.ESS<-data.frame(delta=deltavec,ESS=avgnvec,Power=ucpslopevec, 
                                CP.min=cp_min[l], CP.max=cp_max[r])
    
    Delta.Power.ESS.list[[l]]<-Delta.Power.ESS
    
  }
  
  Delta.Power.ESS.list2[[r]]<- bind_rows(Delta.Power.ESS.list)       ### Data frame with details require for descriptive plots
  
}

write.table(bind_rows(Delta.Power.ESS.list2), data.out, sep=",", row.names = FALSE)

