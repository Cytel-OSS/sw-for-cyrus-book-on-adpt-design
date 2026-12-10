
################################################################################
## IMPORTANT: This file is sourced from "Run_JT_Design.R". DO NOT RUN IT BY ITSELF.

## This code  plots the JT optimal design used in Figures 5.9 and 5.10 of book chapter 5
## There is some optional code at the end of the file for better understanding of the
## JT optimization problem and for calculating conditional power. It can be ignored
###############################################################################

# ##############################################################################
# # To prevent R from creating an Rplots.pdf file when this script is executed non-interactively.
# options(device = function(...) {
#   grDevices::pdf(NULL)
# })
# ############################################################################

# prog.dir <- base.dir
# out.dir <- file.path(base.dir, "Results")
# dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

# prog.in1<- file.path(prog.dir, "optimal_pz_fns_v4_unified.R")
# data.in1 <- file.path(out.dir, "Delta_Power_ESS_JT.csv")


#--------------------------------------------------------------------------------------
# source(prog.in1)

JT.dat <- df.JT # read.csv(data.in1)

gamma<- unique(JT.dat$gamm)
lambda <- 1/gamma

z1vec <- seq(-4, 4, 0.001) 

ESS_JT <- JT.dat$ESS_JT
Power_JT <- JT.dat$Power_JT

#SSR of JT Optimal JT Design
SSR_JT <- vapply(X = z1vec, FUN = n2x_jt, FUN.VALUE = numeric(1),
                 n1 = n1, n2 = n2, n2min = n2min, n2max = n2max,
                 bdry = c2, w1 = w1, w2 = w2,
                 theta_tilde = delta.tilde, sigma = sigma , 
                 ce = ce, cf = cf, gam = gamma,
                 revenue = revenue, cost = cost,
                 objective = objective, stepsize = 1)

# Conditional power of optimal JT design
CP_JT <- mapply(FUN = cp,
                n2x = SSR_JT,
                z1 = z1vec,
                n1 = n1, bdry = c2, w1 = w1, w2 = w2,
                theta_cp = delta.tilde, sigma = sigma, ce = ce, cf= cf)


SS.df <- bind_rows(lapply(z1vec, get.n2star.stop, lambda=lambda,
                          delta.target=delta.target, delta0=delta0, delta.true=delta.target,
                          sigma=sigma, c2=c2, ce=ce, cf=cf,
                          n1=n1, n2=n2, k=k))




ylim.l <- floor(min(SSR_JT)/20)*20
ylim.u <- ceiling(max(SSR_JT)/20)*20


## Locate the promising-zone boundaries using a coarse grid plus bisection.
## No gamma recalibration: use the same gamma read from Delta_Power_ESS_JT.csv.
## In the continuation region, augmentation is defined by n2*(z1) > n2.
## The plot grid (0.001) brackets jumps; bisection refines them to 1e-6.
## This locates BOTH boundaries of each contiguous augmentation interval.
pz.tol <- 1e-6
pz.is.augmented <- function(z) {
  nstar <- n2x_jt(
    n1 = n1, n2 = n2, n2min = n2min, n2max = n2max,
    z1 = z, bdry = c2, w1 = w1, w2 = w2,
    theta_tilde = delta.tilde, sigma = sigma,
    ce = ce, cf = cf, gam = gamma,
    revenue = revenue, cost = cost, objective = objective,
    stepsize = 1
  )
  is.finite(nstar) & nstar > n2 + 1e-8
}

## Refine a bracket whose two endpoints have opposite augmentation statuses.
## For a jump, this estimates the switching threshold without treating the
## midpoint as an attainable sample size.
pz.refine <- function(left, right, tol = pz.tol) {
  left.flag <- pz.is.augmented(left)
  right.flag <- pz.is.augmented(right)
  if (length(left.flag) != 1L || length(right.flag) != 1L ||
      is.na(left.flag) || is.na(right.flag) || left.flag == right.flag)
    stop("Promising-zone refinement requires opposite states at its endpoints")
  while (right - left > tol) {
    middle <- (left + right) / 2
    if (pz.is.augmented(middle) == left.flag) left <- middle
    else right <- middle
  }
  (left + right) / 2
}

pz.flag <- is.finite(SSR_JT) & (SSR_JT > n2 + 1e-8)
pz.runs <- rle(pz.flag)
pz.ends <- cumsum(pz.runs$lengths)
pz.starts <- pz.ends - pz.runs$lengths + 1L
pz.index <- which(pz.runs$values)

if (length(pz.index)) {
  pz.ranges <- do.call(rbind, lapply(pz.index, function(j) {
    first <- pz.starts[j]
    last <- pz.ends[j]
    if (first == 1L || last == length(z1vec))
      stop("Promising zone reaches a z1 grid endpoint: extend z1vec")
    data.frame(
      lower = pz.refine(z1vec[first - 1L], z1vec[first]),
      upper = pz.refine(z1vec[last], z1vec[last + 1L])
    )
  }))
  rownames(pz.ranges) <- NULL
} else {
  pz.ranges <- data.frame(lower = numeric(0), upper = numeric(0))
  warning("No promising-zone interval was found on z1vec")
}

if (nrow(pz.ranges)) {
  print(pz.ranges, digits = 8)
}

## Annotate each computed promising-zone interval with its actual limits.
## The values below are derived from SSR_JT, never typed in manually.
draw.promising.zone <- function(y.fraction = 0.20) {
  if (!nrow(pz.ranges)) return(invisible(NULL))
  usr <- par("usr")
  y.lab <- usr[3] + y.fraction * (usr[4] - usr[3])
  for (j in seq_len(nrow(pz.ranges))) {
    lo <- pz.ranges$lower[j]
    hi <- pz.ranges$upper[j]
    abline(v = c(lo, hi), col = "black", lwd = 1.2, lty = 2)
    ## Keep numerical limits to three decimal places, as in the original plot.
    ## A two-line annotation is legible without hard-coding its coordinates.
    pz.lab <- sprintf("Promising Zone\n%.3f <= Z1 <= %.3f", lo, hi)
    available <- max(hi - lo - 0.06, 0)
    label.width <- max(strwidth(strsplit(pz.lab, "\n", fixed = TRUE)[[1]],
                                cex = 1.0, units = "user"))
    label.cex <- if (label.width > 0) {
      max(0.75, min(1.1, available / label.width))
    } else 1.0
    text(mean(c(lo, hi)), y.lab, labels = pz.lab, cex = label.cex)
  }
  invisible(NULL)
}

#-------------------------------------------------------------------------------------
## Plots of SSR and CP at delta = delta_min

png(filename = file.path(out.dir,"SSR_CP_vs_z1.png"),
    width = 1000, height = 600, units = "px")

par(mfrow=c(1,2))
cex.main <- 2
cex.lab  <- 1.6
cex.axis <- 1.6
lwd.curve <- 4
lwd.grid  <- 2

plot(1, type = "n",
     xlim = c(min(z1vec), max(z1vec)),
     ylim = c(ylim.l, ylim.u),
     xlab = "Interim Test Statistic Z1", ylab = "Sample Size Rule",
     main = bquote(bold(paste("Sample Size Rule at ", delta[min], " = ", .(delta.tilde)))),
     font.main=2, font.lab=2, font.axis=1,
     cex.main=cex.main, cex.lab=cex.lab, cex.axis=cex.axis,
     xaxt = "n")

axis(1, at = pretty(range(z1vec), n = 9), cex.axis = cex.axis)

#  Sample Size Rule
# Get tick positions
yticks <- axTicks(2)
xticks <- axTicks(1)

# Midpoints between existing ticks
y_mid <- (yticks[-1] + yticks[-length(yticks)]) / 2
x_mid <- (xticks[-1] + xticks[-length(xticks)]) / 2

# Extra grid lines (in between)
abline(h = y_mid, v = x_mid, col = "gray90", lwd = 2)
abline(h = yticks,
       v = xticks,
       lwd = 2, lty = 1, col = "gray90")

# Now the SSR curve
lines(z1vec, SSR_JT, type = "l", col = "red", lwd = 3, lty = 1)

# Mark dynamically calculated promising-zone limits and values.
draw.promising.zone(y.fraction = 0.25)

# Now start plotting
plot(1, type = "n",
     xlim = c(min(z1vec), max(z1vec)),
     ylim = c(0, 1),
     xlab = "Interim Test Statistic Z1", ylab = "Conditional Power",
     main = bquote(bold(paste("Conditional Power at ", delta[min], " = ", .(delta.tilde)))),
     font.main=2, font.lab=2, font.axis=1,
     cex.main=cex.main, cex.lab=cex.lab, cex.axis=cex.axis,
     xaxt = "n")

axis(1, at = pretty(range(z1vec), n = 9), cex.axis = cex.axis)

# Expected Sample Size
abline(h=seq(0,1, 0.1),
       v=seq(min(z1vec), max(z1vec), 1),
       lwd = 2, lty = 1, col = "gray90")


# Now the CP curve
lines(z1vec, CP_JT, type = "l", col = "red", lwd = 3, lty = 1)

# Mark the same data-derived promising zone in the CP panel.
draw.promising.zone(y.fraction = 0.18)


dev.off()

#-------------------------------------------------------------------------------------
## Plots of ESS and Unconditional Power across user-specified effect sizes
xlim.l <- min(JT.dat$delta)
xlim.u <- max(JT.dat$delta)

ylim.l_1 <- floor(min(JT.dat$ESS_JT)/20)*20
ylim.u_1 <- ceiling(max(JT.dat$ESS_JT)/20)*20

ylim.l_2 <- floor(min(JT.dat$Power_JT)*10)/10
ylim.u_2 <- ceiling(max(JT.dat$Power_JT)*10)/10


# Dynamic major x-grid plus one extra line halfway between consecutive ticks.
# This doubles the vertical grid density relative to the previous revision,
# while avoiding the original extremely dense 0.05/0.1 spacing.
delta.grid <- pretty(c(xlim.l, xlim.u), n = 5)
delta.grid <- delta.grid[delta.grid >= xlim.l & delta.grid <= xlim.u]
delta.grid.mid <- if (length(delta.grid) > 1L) {
  (delta.grid[-1L] + delta.grid[-length(delta.grid)]) / 2
} else numeric(0)

# Operating Characteristics: Power and Expected Sample Size
png(filename = file.path(out.dir ,"Power_ESS_vs_delta.png"),
    width = 1000, height = 600, units = "px")

cex.main <- 2
cex.lab  <- 1.6
cex.axis <- 1.6
lwd.curve <- 4
lwd.grid  <- 2

par(mfrow=c(1,2))
plot(1, type = "n",
     xlim = c(xlim.l, xlim.u),
     ylim = c(ylim.l_1, ylim.u_1),
     xlab = expression(bold(paste("Effect Size ", delta))), ylab = "Expected Sample Size",
     main = "Expected Sample Size Plot" ,
     font.main=2, font.lab=2, font.axis=1, cex.main=cex.main, cex.lab=cex.lab, cex.axis=cex.axis)

# Horizontal grid lines at the primary and mid-point y-axis ticks.
abline(h = seq(ylim.l_1, ylim.u_1, by = 20),
       v = delta.grid, col = "gray90", lwd = 2)
abline(h = seq(ylim.l_1 + 10, ylim.u_1 - 10, by = 20),
       v = delta.grid.mid, col = "gray93", lwd = 1)

lines(JT.dat$delta, ESS_JT, type = "l", col = "red", lwd = 3, lty = 1)



plot(1, type = "n",
     xlim = c(xlim.l, xlim.u),
     ylim = c(ylim.l_2, ylim.u_2),
     xlab = expression(bold(paste("Effect Size ", delta))), ylab = "Power",
     main = "Unconditional Power Plot",
     font.main=2, font.lab=2, font.axis=1, cex.main=cex.main, cex.lab=cex.lab, cex.axis=cex.axis)

# Horizontal grid lines at the primary and mid-point y-axis ticks.
abline(h = seq(ylim.l_2, ylim.u_2, by = 0.1),
       v = delta.grid, col = "gray90", lwd = 2)
abline(h = seq(ylim.l_2 + 0.05, ylim.u_2 - 0.05, by = 0.1),
       v = delta.grid.mid, col = "gray93", lwd = 1)

lines(JT.dat$delta, Power_JT, type = "l", col = "red", lwd = 3, lty = 1)

dev.off()

###############################################################################
### Create a data frame with SSR versus z1
SSR_JT.df <- data.frame(
  z1vec  = z1vec,
  SSR_JT = SSR_JT
)

write.csv(
  SSR_JT.df,
  file = file.path(out.dir, "SSR_JT_vs_z1vec.csv"),
  row.names = FALSE
)

## Save the refined promising-zone limits for inspection.
write.csv(pz.ranges, file.path(out.dir, "JT_promising_zone_limits.csv"),
          row.names = FALSE)

###############################################################################
######## Optional Code for better understanding of JT optimization problem
## This code will print the integer values of n2x (new sample size) and obj function 
## (CP minus gamma*cost of sample size increase
##  W
## and also print the best line.
z1.fixed <- -0.199

x <- seq(n2, n2max+200, by = 1)

diagnostic.df <- data.frame(
  n2x = x,
  CP = vapply(x, cp, numeric(1),
              n1 = n1,
              z1 = z1.fixed,
              bdry = c2,
              w1 = w1,
              w2 = w2,
              theta_cp = delta.tilde,
              sigma = sigma,
              ce = ce,
              cf = cf)
)

diagnostic.df$cost <- gamma * (diagnostic.df$n2x - n2)
diagnostic.df$objective <- diagnostic.df$CP - diagnostic.df$cost

best.row <- diagnostic.df[which.max(diagnostic.df$objective), ]

print(best.row)

##################################################################
##### Optional Standalone Conditional Power Calculator 

## Input values
z1.input  <- 2.294      # change as desired
n2x.input <- 170      # change as desired

## Compute Conditional Power
CP.input <- cp(
  n1       = n1,
  n2x      = n2x.input,
  z1       = z1.input,
  bdry     = c2,
  w1       = w1,
  w2       = w2,
  theta_cp = delta.tilde,
  sigma    = sigma,
  ce       = ce,
  cf       = cf
)

## Print results
cat("\n")
cat("Conditional Power Calculation\n")
cat("-----------------------------\n")
cat("z1        =", z1.input, "\n")
cat("n2x       =", n2x.input, "\n")
cat("theta_cp  =", delta.tilde, "\n")
cat("CP        =", CP.input, "\n")

#################################################################################################################

