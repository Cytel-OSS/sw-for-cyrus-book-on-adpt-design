# IMPORTANT: Do not run this code by itself. It is sourced by Run_CPZ_JT_Design.R.

###############################################################################
###############################################################################

data.in<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
data.out<-file.path(out.dir,"Delta.Power.ESS_JT.csv")


source(file.path(prog.dir, "optimal_pz_fns_v4_unified.R"))
dat.in<-read.csv(data.in)

#------------------------------------------------------------------------------------
#------------------------------------------------------------------------------------



cp_max <- unique(dat.in$CP.max)               # upper end of promising zone on cp scale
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
    
    nsteps <- 20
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
    
    # Independently verify achieved JT ESS (the original ESS column below
    # is the CPZ target ESS, NOT the JT ESS computed from gamma).
    ess_jt_actual <- vapply(seq_along(deltavec), function(i) {
      if (!is.finite(gamvec[i])) return(NA_real_)
      avgn_jt2(n1 = n1, n2 = n2, n2min = n2min, n2max = n2max,
               bdry = c2, w1 = w1, w2 = w2, ce = ce, cf = cf,
               theta = deltavec[i], sigma = sigma,
               theta_tilde = deltavec[i], gam = gamvec[i],
               revenue = revenue, cost = cost, objective = objective,
               stepsize = stepsize,
               search_z1_min_jt = search_z1_min_jt,
               search_z1_max_jt = search_z1_max_jt,
               search_z1_increment_jt = search_z1_increment_jt)
    }, numeric(1))
    cat("Maximum absolute JT minus CPZ ESS: ",
        max(abs(ess_jt_actual - avgnvec), na.rm = TRUE), "\n")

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
                               Power=ucpjtvec, CP.min=cp_min[l], CP.max=cp_max[r],
                               ESS_JT_actual=ess_jt_actual,
                               ESS_difference=ess_jt_actual-avgnvec)
    
    jt.list[[l]]<-Delta.Power.ESS
    
  }
  
  jt.list2[[r]]<-bind_rows(jt.list)
  
}


Delta.Power.ESS.df<-bind_rows(jt.list2)

end_time <- Sys.time()
elapsed_time<-end_time-start_time

write.table(Delta.Power.ESS.df, data.out, sep=",", row.names = FALSE)

