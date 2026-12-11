# These programs are for comparing the JT and CPZ designs:
# (1) Run Run_CPZ_JT_Design.r to get the CPZ results first.
# (2) It then sources Run_JT.r to get the JT results that match on ESS for each delta in deltavec.
# (3) Finally, it sources GeneratePlots.r to create the plots.
# All the functions are in optimal_pz_fns_v4_unified.r
# To avoid excess computational burden:
# (1) Reduce range (delta.min to delta.max) of  deltavec
# (2) Increase step size of delta.inc
# (3) Minimize the number of points in the cp.min sequence to only what you need

rm(list=ls())

library(tidyverse)

##################################################################################################
## Specify all input parameters below: #####################################################################

# Inputs for base case two stage GSD
alpha <- 0.025 #one sided type-1 error
ce <- 2.96258805  # Look 1 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
c2 <- 1.96859564  # Look 2 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
cf <- -1  # Non-binding futility boundary (set to -10 if no futility boundary is desired)

n1 <- 85                                         # stage 1 total sample size (base-case GSD)
n2 <- 170                                        # planned final sample size (base-case GSD)
k <- 2                                           # muliplier for maximum sample size adaptation
sigma <- 20                                      # fixed standard deviation for normal endpoint

# Adaptation parameters ####################################################################################
n2min <- n2                                      # minimum final sample size after SSR
n2max <- n2*k                                    # maximum final sample size after SSR

#######################################################################################################
delta.tilde <- 7  # reference delta at which JT design is optimized (smallest clinically meaningful delta)
#######################################################################################################

delta.min <- 6       # Lower limit for ESS and power curves
delta.max <- 10      # Upper limit for ESS and power curves
delta.inc <- 0.025    # Increment on standardized delta/sigma scale (Be careful not to make this too small
                      #so as to avoid an excess computational burden)
deltavec <- seq(delta.min, delta.max, by = delta.inc*sigma)


w1 <- sqrt(n1/n2)                                # stage 1 weight for CHW combination statistic
w2 <- sqrt((n2 - n1)/n2)                         # stage 2 weight for CHW combination statistic



cp_max <- 0.9 #seq(0.75, 0.9, 0.05)   # max CP required by sponsor for CPZ design
cp_min <- seq(0.2, 0.9, 0.05)  # min CP demanded by sponsor to justify SSR for CPZ design.
                                #(curtail this range to avoid excess computational burden)

#################################################################################################
 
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

Power.CPMin.dir <- file.path(out.dir, "ESS_Power_vs_CPMin")
Power.delta.dir <- file.path(out.dir, "ESS_Power_vs_delta")
SSR.CP.dir <- file.path(out.dir, "SSR_CP_vs_z1")

dir.create(Power.CPMin.dir, recursive = TRUE, showWarnings = FALSE)
dir.create(Power.delta.dir, recursive = TRUE, showWarnings = FALSE)
dir.create(SSR.CP.dir, recursive = TRUE, showWarnings = FALSE)

prog.in<-file.path(prog.dir, "optimal_pz_fns_v4_unified.R")
data.out<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
############################################################################################################

############################################################################################################
## Input files #############################################################################################
source(prog.in)
############################################################################################################

###########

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

############################################################################################
# Now running Run_JT.R ############
source(file.path(prog.dir, "Run_JT.R"))

############################################################################################
# Finally running GeneratePlots.R
source(file.path(prog.dir, "GeneratePlots.R"))
