

rm(list=ls())

library(tidyverse)


setwd("D:/Cyrus-Office/Papers/Adaptive and Multiple Testing/MehtaPapers/Wiley StatsRef Chapter/sw-for-cyrus-book-on-adpt-design-main/Chapter 5/Sec 5.5")

root <- getwd()
base.dir<-file.path(root, "Adaptive with JT-CPZ comparison")
prog.dir <- file.path(base.dir, "Programs")
out.dir <- file.path(base.dir, "Results")

prog.in<-file.path(prog.dir, "optimal_pz_fns_v4(match power).R")
data.in1<-file.path(out.dir,"Delta.Power.ESS_CPZ.csv")
data.in2<-file.path(out.dir,"Delta.Power.ESS_JT.csv")

source(prog.in)
CPZ.dat<-read.csv(data.in1)
JT.dat<-read.csv(data.in2)

JT.dat <- JT.dat %>% filter(Delta <= 0.4)
CPZ.dat <- CPZ.dat %>% filter(delta <= 0.4)
delta.true <- unique(JT.dat$delta)

## Design Inputs
sigma <- 1    

k <- 1.5
n1 <- 140                       # stage 1 total sample size
n2 <- 280                       # planned final sample size
n2min <- n2                    # minimum final sample size after SSR
n2max <- n2*k                  # maximum final sample size after SSR
w1 <- sqrt(n1/n2)              # stage 1 weight for CHW combination statistic
w2 <- sqrt((n2 - n1)/n2)       # stage 2 weight for CHW combination statistic
ce <- 2.96258805               # early efficacy boundary 
c2 <- 1.96859564               # efficacy boundary at second look
cf <- -1                       #futility boundary

delta0 <- 0                                     # delta under null
delta.target <- delta.tilde <- 0.29             # target delta used for finding gamma/lambda

#-HERE HERE------------------------------------------------------------------------------------
## Comparison plots 
pow.ess.min.cpz.delta.0.29<-CPZ.dat %>% filter(delta==0.29)
pow.ess.min.jt.delta.0.29<-JT.dat %>% filter(Delta==0.29)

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
    png(filename = file.path(out.dir, "Plots_2_by_2_Grid", paste0("Power_ESS_SSR_CP at CPMin= ", cp.min[i], " CPMax= ", cp.max[j], ".png")), width = 1000, height = 650, units = "px")
    
    par(mfrow=c(2,2))
   
    #Unconditional Power
    plot(1, type = "n",
         xlim = c(xlim.l, xlim.u),
         ylim = c(ylim.l_2, ylim.u_2),
         xlab = expression(bold(paste("Effect Size = ", delta,"/", sigma))),
         ylab = "Power",
         # main = paste0("Unconditional Power at CP Min= ",cp.min[i], 
         #               " and CPMax= ", cp.max[j]),
         main = paste0("Unconditional Power: JT vs CPZ[",cp.min[i],"]"),
         font.main=2, font.lab=2, font.axis=1,
         cex.main=1.4, cex.lab=1.4, cex.axis=1.2)
    
    abline(h=seq(ylim.l_2, ylim.u_2, 0.05),
           v=seq(xlim.l, xlim.u,  0.01),
           lwd = 2, lty = 1, col = "gray90")
    lines(delta.true, Power_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(delta.true, Power_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 3, cex=1)
    
    
    # Grid of z1 values to use for plots
    xmin = -2
    xmax = 4
    z1vec <- seq(xmin, xmax, 0.001)
    
    #Matching Expected Sample Size
    plot(1, type = "n",
         xlim = c(xlim.l, xlim.u),
         ylim = c(ylim.l_1, ylim.u_1),
         xlab = expression(bold(paste("Effect Size = ",  delta,"/", sigma ))), 
         ylab = "Expected Sample Size",
         #####Original Plot label:
         # main = paste0("Expected Sample Size at CP Min= ",cp.min[i],
         #               " and CPMax= ", cp.max[j]),
         #####Modified Plot label:
         main = paste0("Expected Sample Size: JT vs CPZ[",cp.min[i],"]"),
         font.main=2, font.lab=2, font.axis=1,
         cex.main=1.4, cex.lab=1.4, cex.axis=1.2)
    
    
    
    # Expected Sample Size
    abline(h=seq(ylim.l_1, ylim.u_1, 10),
           v=seq(xlim.l, xlim.u, 0.01),
           lwd = 2, lty = 1, col = "gray90")
    lines(delta.true, ESS_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(delta.true, ESS_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 3, cex=1)
    
    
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
    
    
    
    gamma<-(JT.dat %>% filter(Delta==0.29, CP.min==cp.min[i], CP.max==cp.max[j]))$Gamma
    
    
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
    
   #Conditional Power Plots
    plot(1, type = "n",
         xlim = c(min(z1vec), max(z1vec)),
         ylim = c(0, 1),
         xlab = "Interim Test Statistic Z1", ylab = "Conditional Power",
         #main = expression(bold(paste("Conditional Power Function at ", delta_min,"/", sigma, " = 0.29"))),
         #sub = paste("CP Min= ",cp.min[i], " and CPMax= ", cp.max[j]),
         main = paste0("Conditional Power Functions: JT vs CPZ[",cp.min[i],"]"),
         font.main=2, font.lab=2, font.axis=1, cex.main=1.4, cex.lab=1.2, cex.axis=1.2)
    
   
    abline(h=seq(0,1, 0.1),
           v=seq(min(z1vec), max(z1vec), 1),
           lwd = 2, lty = 1, col = "gray90")
    lines(z1vec, CP_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(z1vec, CP_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 2, cex=1)
    
    #Sample Size Rule Plots
    plot(1, type = "n",
         xlim = c(min(z1vec), max(z1vec)),
         ylim = c(ylim.l, ylim.u),
         xlab = "Interim Test Statistic Z1", ylab = "Sample Size Rule",
         #main = expression(bold(paste("Sample Size Rules Optimized at ", delta_min,"/", sigma, " = 0.29"))),
         #sub = paste0("CP Min= ",cp.min[i], " and CPMax= ", cp.max[j]),
         main = paste0("Sample Size Re-estimation Rules: JT vs CPZ[",cp.min[i],"]"),
         font.main=2, font.lab=2, font.axis=1, cex.main=1.4, cex.lab=1.2, cex.axis=1.2)
    
   
    abline(h=seq(ylim.l, ylim.u, 20),
           v=seq(min(z1vec), max(z1vec), 1),
           lwd = 2, lty = 1, col = "gray90")
    lines(z1vec, SSR_JT, type = "l", col = "red", lwd = 3, lty = 1)
    lines(z1vec, SSR_CPZ, type = "l", col = "black", lwd = 3, lty = 2)
    legend("topleft", c("CPZ","JT"), col=c("black","red"), lty = c(2,1), lwd = 2, cex=1)
    
    dev.off()
    
  }
}  
