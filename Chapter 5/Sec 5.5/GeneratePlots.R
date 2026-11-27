# 
# rm(list=ls())
# 
# library(tidyverse)
# 
# 
# setwd("D:/Cyrus-Office/Papers/Adaptive and Multiple Testing/MehtaPapers/Wiley StatsRef Chapter/sw-for-cyrus-book-on-adpt-design-main/Chapter 5/Sec 5.5")
# 
# root <- getwd()
# base.dir<-file.path(root, "Adaptive with JT-CPZ comparison")
# prog.dir <- file.path(base.dir, "Programs")
# out.dir <- file.path(base.dir, "Results")
# 
# prog.in<-file.path(prog.dir, "optimal_pz_fns_v4(match power).R")
data.in1<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
data.in2<-file.path(out.dir,"Delta.Power.ESS_JT.csv")

#source(prog.in)
CPZ.dat<-read.csv(data.in1)
JT.dat<-read.csv(data.in2)

JT.dat <- JT.dat %>% filter(Delta <= delta.max)
CPZ.dat <- CPZ.dat %>% filter(delta <= delta.max)
delta.true <- unique(JT.dat$Delta)

## Design Inputs
# sigma <- 1    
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
# ce <- 2.96258805                                 # early efficacy boundary 
# c2 <- 1.96859564                                 # efficacy boundary at second look
# cf <- -1  

delta0 <- 0                                     # delta under null
delta.target <- delta.tilde #<- 0.29

pow.ess.min.cpz.delta.0.29<-CPZ.dat %>% filter(delta==delta.target)
pow.ess.min.jt.delta.0.29<-JT.dat %>% filter(Delta==delta.target)
cp.max <- unique(pow.ess.min.cpz.delta.0.29$CP.max)


#######################################################################
## ESS and Power vs CPMin Plots (Fig 5.15 of book); (Fig 7 of paper)

xlim.l <- min(pow.ess.min.cpz.delta.0.29$CP.min)
xlim.u <- max(pow.ess.min.cpz.delta.0.29$CP.min)

ylim.l1 <- floor(min (pow.ess.min.cpz.delta.0.29$ESS)/20)*20
ylim.u1 <- ceiling(max (pow.ess.min.cpz.delta.0.29$ESS)/20)*20

ylim.l2 <- floor(min (pow.ess.min.cpz.delta.0.29$Power)*10)/10
ylim.u2 <- ceiling(max (pow.ess.min.cpz.delta.0.29$Power)*10)/10

for(i in 1:length(cp.max)){
  
  png(filename = file.path(out.dir,"ESS_Power_vs_CPMin", paste0("ESS_Power_CPZ_JT_CPMin_Plots_delta= 0.29",
                                              " CPMax= ", cp.max[i], ".png")), 
    width = 1000, height = 600, units = "px")
  
 cpz.plot.dat<- pow.ess.min.cpz.delta.0.29 %>% filter(CP.max==cp.max[i])
 jt.plot.dat<- pow.ess.min.jt.delta.0.29 %>% filter(CP.max==cp.max[i])
 
par(mfrow=c(1,2))

font.main <- 2.2
font.lab  <- 2
font.axis <- 1

cex.main <- 1.5
cex.lab  <- 1.5
cex.axis <- 1.5

plot(1, type = "n",
     xlim = c(xlim.l, xlim.u), ylim = c(ylim.l2, ylim.u2),
     xlab = "CP Min", ylab = "Power",
     font.main = font.main,
     font.lab  = font.lab,
     font.axis = font.axis,
     cex.main = cex.main,
     cex.lab  = cex.lab,
     cex.axis = cex.axis,
     main = expression(paste("Unconditional Power: JT vs CPZ for increasing cp_min")))


abline(h=pretty(c(ylim.l2, ylim.u2), n=8),
       v=pretty(c(xlim.l, xlim.u), n=8),
       col="gray90", lwd=2, lty=1)
#abline(h=seq(ylim.l2, ylim.u2, 0.025), v=seq(xlim.l, xlim.u, 0.05), col = "gray90", lwd = 2, lty = 1)
lines(jt.plot.dat$CP.min, jt.plot.dat$Power, type = "l", col = "red", lwd = 3, lty = 1)
lines(cpz.plot.dat$CP.min, cpz.plot.dat$Power, type = "l", col = "black", lwd = 3, lty = 2)
legend("topleft", c("JT" ,"CPZ"), col=c("red","black"), lty = c(1, 2), lwd = 2, cex=1.2)



plot(1, type = "n",
     xlim = c(xlim.l, xlim.u), ylim = c(ylim.l1, ylim.u1),
     xlab = "CP Min", ylab = "Expected Sample Size",
     font.main = font.main,
     font.lab  = font.lab,
     font.axis = font.axis,
     cex.main = cex.main,
     cex.lab  = cex.lab,
     cex.axis = cex.axis,
     #main = expression(paste("Expected Sample Size vs CP Min at ", delta,"/",sigma, "= 0.29"))
     main = expression(paste("Expected Sample Size: JT vs CPZ for increasing cp_min")))                        
     ####Modification of Apurva's Code
     # ,sub = paste("CP Max= ", cp.max[i])
     ####End Modification
     
abline(h=pretty(c(ylim.l1, ylim.u1), n=8),
       v=pretty(c(xlim.l, xlim.u), n=8),
       col="gray90", lwd=2, lty=1)
#abline(h=seq(ylim.l1, ylim.u1, 5), v=seq(xlim.l, xlim.u, 0.05), col = "gray90", lwd = 2, lty = 1)
lines(jt.plot.dat$CP.min, jt.plot.dat$ESS, type = "l", col = "red", lwd = 3, lty = 1)
lines(cpz.plot.dat$CP.min, cpz.plot.dat$ESS, type = "l", col = "black", lwd = 3, lty = 2)
legend("topleft", c("JT" ,"CPZ"), col=c("red","black"), lty = c(1, 2), lwd = 2, cex=1.2)

dev.off()

}



######################################################################################################
## Comparison plots of JT and CPZ. (1) delta/sigma vs ESS. (2) delta/sigma vs Power. 
# Each plot is for a different CP_min where CP_min ranges from 0.2 to 0.9. CP_max=0.9 for all the plots
# Figure 5.12 of book (Figure 4 of the paper) is for CP_min=0.8
# Figure 5.14 of book (Figure 6 of the paper) is for CP_min=0.2

delta.true <- unique(JT.dat$Delta)

xlim.l <- min(JT.dat$Delta)
xlim.u <- max(JT.dat$Delta)

ylim.l_1 <- floor(min(JT.dat$ESS)/20)*20
ylim.u_1 <- ceiling(max(JT.dat$ESS)/20)*20

ylim.l_2 <- floor(min(JT.dat$Power)*10)/10
ylim.u_2 <- ceiling(max(JT.dat$Power)*10)/10

cp.max <- unique(pow.ess.min.cpz.delta.0.29$CP.max)
cp.min <- unique(pow.ess.min.cpz.delta.0.29$CP.min)

for(i in 1:length(cp.min)){
  for(j in 1:length(cp.max)){
    
    ESS_JT <- (JT.dat %>% filter(CP.min==cp.min[i], CP.max==cp.max[j]))$ESS
    Power_JT <- (JT.dat %>% filter(CP.min==cp.min[i], CP.max==cp.max[j]))$Power
    ESS_CPZ <- (CPZ.dat %>% filter(CP.min==cp.min[i], CP.max==cp.max[j]))$ESS
    Power_CPZ <- (CPZ.dat %>% filter(CP.min==cp.min[i], CP.max==cp.max[j]))$Power
    
    
    # Operating Characteristics: Power and Expected Sample Size
    png(filename = file.path(out.dir ,"ESS_Power_vs_delta",
                   paste0("Power_ESS_vs_delta at CPMin= ", cp.min[i],
                   "CPMax= ", cp.max[j], ".png")),
        width = 1000, height = 600, units = "px")
    
    par(mfrow=c(1,2))
    
   
    plot(1, type = "n",
         xlim = c(xlim.l, xlim.u),
         ylim = c(ylim.l_1, ylim.u_1),
         #xlab = expression(bold(paste(delta,"/", sigma))), 
         xlab = expression(bold(paste(delta))),
         ylab = "Expected Sample Size",
          
         main = paste0("ESS Plot: CPZ(",cp.min[i],"-",cp.max[j],") and Matching JT"),
         
         font.main=2, font.lab=2, font.axis=1, 
         cex.main=1.8, cex.lab=1.8, cex.axis=1.8)
    
    # Expected Sample Size
      abline(h=pretty(c(ylim.l_1, ylim.u_1), n=8),
           v=pretty(c(xlim.l, xlim.u), n=8),
           lwd=2, lty=1, col="gray90")
    lines(delta.true, ESS_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(delta.true, ESS_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 3, cex=1.2)
    
    
    plot(1, type = "n",
         xlim = c(xlim.l, xlim.u),
         ylim = c(ylim.l_2, ylim.u_2),
         #xlab = expression(bold(paste(delta,"/", sigma))), ylab = "Power",
         xlab = expression(bold(paste(delta))), ylab = "Power",
         main = paste0("Power Plot: CPZ(",cp.min[i],"-",cp.max[j],") and Matching JT"),
         
         font.main=2, font.lab=2, font.axis=1,
         cex.main=1.8, cex.lab=1.8, cex.axis=1.8)
    
    # Power
    abline(h=pretty(c(ylim.l_2, ylim.u_2), n=8),
           v=pretty(c(xlim.l, xlim.u), n=8),
           lwd=2, lty=1, col="gray90")
    lines(delta.true, Power_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(delta.true, Power_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 3, cex=1.2)
    
    dev.off()
    
  
    }
}  

##--------------------------------------------------------------------------------------
### Graphs of SSR and conditional power versus z1. CP_min ranges between 0.2 and 0.9 and CP_max fixed at 0.9.
# Figure 3 of the paper shows the superimposed CPZ and JT graphs optimized for delta/sigma=0.29 with CP_min=0.8
# Figure 5 of the paper shows the superimposed CPZ and JT graphs optimized for delta/sigma=0.29 with CP_min=0.2

# CPZ and JT graphs are superimposed as follows. First the optimal CPZ design at  delta/sigma=0.29 is created. 
#This is the black graph in Figure 3 (or 5) of the paper. Then the ESS of this CPZ design is computed
# Then the optimal JT graph is constructed for this same value of ESS. This is the red graph in Figure 3 (or 5)
# Then the two graphs are superimposed

cp.max <- unique(pow.ess.min.cpz.delta.0.29$CP.max)
cp.min <- unique(pow.ess.min.cpz.delta.0.29$CP.min)

for( i in 1: length(cp.min)){
  for(j in 1: length(cp.max)){
    
    # Grid of z1 values to use for plots
    xmin = -2 #-4
    xmax = 4
    z1vec <- seq(xmin, xmax, 0.001)
    
    # Conditional power calculations will be performed at delta.tilde
    theta_cp <- delta.tilde
    
    # Lower end of the promising zone
    z1min <- promzone_min_z1(n1 = n1, n2x = n2max, bdry = c2, w1 = w1, w2 = w2,
                             theta_cp = theta_cp, sigma = sigma, cp_bound = cp.min[i])
    
    # conditional power at lowest theta is 0.552 at minimum sample size
    cpmin <- cp(n1 = n1, n2x = n2, z1 = z1min, bdry = c2,
                w1 = w1, w2 = w2, theta_cp = theta_cp, sigma = sigma)
    
    # Upper end of the promising zone
    z1max <- cp_to_z1(n1 = n1, n2x = n2, cp = cp.max[j], bdry = c2,
                      w1 = w1, w2 = w2, theta_cp = theta_cp, sigma = sigma)
    
    # Re-estimated sample size calculated via the sloped SSR rule
    SSR_CPZ <- n2x_slope(z1vec, z1min = z1min, z1max = z1max,
                         n2 = n2, n2max = n2max,
                         theta_tilde = delta.tilde, sigma = sigma,
                         targetcp = cp.max[j],
                         bdry = c2, w1 = w1, w2 = w2, ce=ce, cf=cf)
    
    
    # Conditional power assuming sample size will be increased by "sloped" SSR rule
    CP_CPZ <- mapply(FUN = cp,
                     n2x = SSR_CPZ,
                     z1 = z1vec,
                     n1 = n1, bdry = c2, w1 = w1, w2 = w2,
                     theta_cp = theta_cp, sigma = sigma, ce = ce, cf = cf)
    
    
    
   gamma <-(JT.dat %>% filter(Delta==delta.tilde, CP.min==cp.min[i], CP.max==cp.max[j]))$Gamma
    
    
    SSR_JT <- vapply(X = z1vec, FUN = n2x_jt, FUN.VALUE = numeric(1),
                     n1 = n1, n2 = n2, n2min = n2min, n2max = n2max,
                     bdry = c2, w1 = w1, w2 = w2,
                     theta_tilde = delta.tilde, sigma = sigma , 
                     ce = ce, cf = cf, gam = gamma,
                     revenue = revenue, cost = cost,
                     objective = objective, stepsize = 1)
    
    CP_JT <- mapply(FUN = cp,
                    n2x = SSR_JT,
                    z1 = z1vec,
                    n1 = n1, bdry = c2, w1 = w1, w2 = w2,
                    theta_cp = delta.tilde, sigma = sigma, ce = ce, cf= cf)
    
    
    
    ylim.l <- floor(min(SSR_CPZ)/20)*20
    ylim.u <- ceiling(max(SSR_CPZ)/20)*20
    
    # Operating Characteristics: Sample Size Rule and Conditional Power
    png(filename = file.path(out.dir,"SSR_CP_vs_z1",paste0("SSR_CP_vs_z1_CPMin= ", cp.min[i],
                                                           "_CPMax= ", cp.max[j],".png")),
        width = 1000, height = 600, units = "px")
    
    par(mfrow=c(1,2))
    plot(1, type = "n",
         xlim = c(min(z1vec), max(z1vec)),
         ylim = c(ylim.l, ylim.u),
         xlab = "Interim Test Statistic Z1", ylab = "Sample Size Rule",
         #main = expression(bold(paste("Sample Size Rule at ", delta,"/", sigma, "= 0.29"))),
         main = bquote(bold("Conditional Power at " ~ delta[min] == .(delta.tilde))),
         #sub = paste0("CP Min= ",cp.min[i], " and CPMax= ", cp.max[j]),
         font.main=2, font.lab=2, font.axis=1, cex.main=2, cex.lab=2, cex.axis=1.6, cex.sub=1.3)
    
    #  Sample Size Rule
    abline(h=pretty(c(ylim.l, ylim.u), n=8),
           v=pretty(range(z1vec), n=8),
           col="gray90", lwd=2, lty=1)
    # abline(h=seq(ylim.l, ylim.u, 20),
    #        v=seq(min(z1vec), max(z1vec), 1),
    #        lwd = 2, lty = 1, col = "gray90")
    lines(z1vec, SSR_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(z1vec, SSR_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    #lines(z1vec, SSR_CPZ, type = "l", col = "black", lwd = 3, lty = 1)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 2, cex=1.2)
    
    
    plot(1, type = "n",
         xlim = c(min(z1vec), max(z1vec)),
         ylim = c(0, 1),
         xlab = "Interim Test Statistic Z1", ylab = "Conditional Power",
         main = bquote(bold("Sample Size Rule at " ~ delta[min] == .(delta.tilde))),
         #main = expression(bold(paste("Conditional Power at ", delta,"/", sigma, "= 0.29"))),
         #sub = paste("CP Min= ",cp.min[i], " and CPMax= ", cp.max[j]),
         font.main=2, font.lab=2, font.axis=1, cex.main=2, cex.lab=2, cex.axis=1.6, cex.sub=1.3)
    
    # Expected Sample Size
    abline(h=seq(0, 1, 0.1),
           v=pretty(range(z1vec), n=8),
           col="gray90", lwd=2, lty=1)
    # abline(h=seq(0,1, 0.1),
    #        v=seq(min(z1vec), max(z1vec), 1),
    #        lwd = 2, lty = 1, col = "gray90")
    lines(z1vec, CP_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(z1vec, CP_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    #lines(z1vec, CP_CPZ, type = "l", col = "black", lwd = 3, lty = 1)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 2, cex=1.2)
    
    dev.off()
    
  }
  
}
