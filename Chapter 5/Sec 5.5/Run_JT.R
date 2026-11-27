
#rm(list=ls())

#library(tidyverse)


#setwd("D:\\Cyrus-Office\\Papers\\Adaptive and Multiple Testing\\MehtaPapers\\Wiley StatsRef Chapter\\sw-for-cyrus-book-on-adpt-design-main\\Chapter 5\\Sec 5.5")

#root <- getwd()
# base.dir<-file.path(root, "Adaptive with JT-CPZ comparison")
# prog.dir <- file.path(base.dir, "Programs")
# out.dir <- file.path(base.dir, "Results")
# 
# prog.in<-file.path(prog.dir, "optimal_pz_fns_v4(match power).R")
data.in<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
data.out<-file.path(out.dir,"Delta.Power.ESS_JT.csv")


source(prog.in)
dat.in<-read.csv(data.in)

#------------------------------------------------------------------------------------
#------------------------------------------------------------------------------------


# Inputs for CPZ design
# sigma <- 1                                        # fixed standard deviation for normal endpoint
# delta.min <- 0.29  ### 7/20 =0.35                 # delta min of interest  for power curve
# delta.max <- 0.4                                  # delta max of interest for power curve
# delta.tilde <- 0.29                              # reference theta for CP calculations (smallest clinically meaningful delta)
# deltavec <- seq(delta.min, delta.max, 0.01)
# 
# k <- 1.5
# n1 <- 140                                         # stage 1 total sample size
# n2 <- 280                                        # planned final sample size
# n2min <- n2                                      # minimum final sample size after SSR
# n2max <- n2*k                                  # maximum final sample size after SSR
# 
# w1 <- sqrt(n1/n2)                                # stage 1 weight for CHW combination statistic
# w2 <- sqrt((n2 - n1)/n2)                         # stage 2 weight for CHW combination statistic
# 
# ce <- 2.96258805                            # efficacy boundary at first look
# c2 <- 1.96859564                             # efficacy boundary at second look
# cf <- -1

cp_max <- unique(dat.in$CP.max)                                   # upper end of promising zone on cp scale
cp_min <- unique(dat.in$CP.min) 

Delta.Power.ESS.list<-list()
Delta.Power.ESS.list2<-list()

use_intermediate_results<-FALSE
#------------------------------------------------------------------------------------

jt.list<-list()
jt.list2<-list()

start_time <- Sys.time()
for(r in 1:length(cp_max)){
# for(r in 4:4){
  
  targetcp <- cp_max[r]
  
  for(l in 1:length(cp_min)){
  # for(l in 1:1){
    
    cp_bound<-cp_min[l]
    
    # Fix true thetas for plotting
    # thetamax<-max(deltavec)
    # thetamin<-min(deltavec)
    theta_cp <- delta.tilde
    
    # Expected sample size for CPZ for each theta in range of interest
    avgnvec <- (dat.in%>%filter(CP.max == cp_max[r], CP.min == cp_min[l]))$ESS
    
    stepsize <- 1 # granularity for finding optimal n2 star in CJT method, if = 1 then using integer values only
    search_z1_increment_jt <- 0.01 # granularity for finding z1 values where sample size is increased in CJT method
    search_z1_min_jt <- -4 # search range for start of ssr region on z scale in CJT method
    search_z1_max_jt <- 4 # search range for end of ssr region on z scale in CJT method
    lookup_table_increments <- 0.01 # granularity for finding closeset z1 value in lookup table for faster implementation of CJT rule
    
    nsteps <- 15
    theta_cp_bound <- delta.tilde # theta to use for CP constraint in constrained JT design
    
    gam.min<-0.000005
    gam.max<-0.003
    
    
    # Find gamma so that JT method has same expected N as CPZ at each theta
    # where the JT design is chosen to be optimal at each theta (different JT design at each theta)
    if (use_intermediate_results) {
      gamvec <- readRDS(file.path(output.dir,"gamvec_jt.rds"))
    } else {
      # Takes a few minutes
      # set.seed(164697861)
      gamvec <- numeric(length(deltavec))
      
      for(i in 1:length(deltavec)) {
        
        gamvec[i] <-tryCatch(
          { 
            find_gam(targetn = avgnvec[i], gam_min = gam.min, gam_max = gam.max,
                     nsteps = nsteps,
                     n1 = n1, n2 = n2, n2min = n2min, n2max = n2max, bdry = c2,
                     w1 = w1, w2 = w2, ce = ce, cf = cf, theta = deltavec[i], sigma = sigma,
                     theta_tilde = deltavec[i],
                     revenue = revenue, cost = cost, objective = objective,
                     stepsize = stepsize,
                     search_z1_min_jt = search_z1_min_jt,
                     search_z1_max_jt = search_z1_max_jt,
                     search_z1_increment_jt = search_z1_increment_jt)
          },
          
          error=function(e) {
            e
            NA
          }
        )
      }
      
      # saveRDS(gamvec, file.path(output.dir,paste0("cpmin= ", cp_bound,"_gamvec_cjt.rds")))
    }
    
    # unconditional power of CJT
    set.seed(1008953297) # CJT unconditional power uses Monte Carlo integration
    ucpjtvec <- numeric(length(deltavec))
    for (i in 1:length(ucpjtvec)) {
      ucpjtvec[i] <-tryCatch(
        { 
          uncond_pwr_jt2(n1 = n1, n2 = n2, n2min = n2min, n2max = n2max, bdry = c2,
                         w1 = w1, w2 = w2, ce = ce, cf = cf, theta = deltavec[i],
                         sigma = sigma,
                         theta_tilde = deltavec[i], gam =  gamvec[i],
                         revenue = revenue, cost = cost, objective = objective,
                         stepsize = stepsize,
                         search_z1_min_jt = search_z1_min_jt,
                         search_z1_max_jt = search_z1_max_jt,
                         search_z1_increment_jt = search_z1_increment_jt)
        },
        
        # error=function(e) {
        #   e
        #   NA
        # }
        error = function(e) {
          message(
            "delta = ", deltavec[i],
            "; target ESS = ", avgnvec[i],
            "; ERROR: ", conditionMessage(e)
          )
          NA_real_
        }
      )
    }
    
    Delta.Power.ESS=data.frame(Delta=deltavec, Gamma=gamvec, ESS=avgnvec,
                               Power=ucpjtvec, CP.min=cp_min[l], CP.max=cp_max[r])
    
    jt.list[[l]]<-Delta.Power.ESS
    
  }
  
  jt.list2[[r]]<-bind_rows(jt.list)
  
}


Delta.Power.ESS.df<-bind_rows(jt.list2)

end_time <- Sys.time()
elapsed_time<-end_time-start_time

write.table(Delta.Power.ESS.df, data.out, sep=",", row.names = FALSE)

