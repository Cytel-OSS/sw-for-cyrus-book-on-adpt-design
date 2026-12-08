################################################################################
# This program implements the Chen et al. (2004) approach to sample size
# re-estimation based on the stage-1 estimate of delta.
#
# The Promising Zone is specified as the interval [cp_min, cp_max]
# If cp_min >= 0.5, the conventional cumulative Wald statistic, based on
# the actual sample sizes at Stage 1 and Stage 2, is used for testing H0.
# The type-1 error is thereby preserved conservatively.
#
# If cp_min < 0.5, the weighted Wald statistic, based on the pre-specified
# sample sizes of the base case design, is used for testing H0.
#
# In either case, the critical value for the final analysis is c2.
# The sample size re-estimation rule remains unchanged.
################################################################################

rm(list = ls())

library(ggplot2)
library(gridExtra)
library(latex2exp)

########################################################################
## Paths and directories

# Sourcing the helper functions from the tools directory
tryCatch(
  suppressWarnings(
    source(file.path("tools", "helper.R"), local = .GlobalEnv)
  ),
  error = function(first.error) {
    source(
      file.path("..", "..", "..", "tools", "helper.R"),
      local = .GlobalEnv
    )
  }
)

# Setting up the base directory for executing this code
base.dir <- get.base.dir(
  cur.dir = getwd(),
  sec.dir = "Chapter 5/Sec 5.2/Sec 5.2.1.1-chen/"
)

# Setting up the output directory
out.dir <- file.path(base.dir, "Results")
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

# Setting up the system
# Prevent creation of Rplots.pdf during non-interactive execution.
options(device = function(...) {
  grDevices::pdf(NULL)
})

########################################################################



########################################################################
# Input parameters for a base case 2-stage GSD #########################
alpha <- 0.025 # one sided type-1 error
ce <- 2.96258805 # Look 1 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
c2 <- 1.96859564 # Look 2 Lan-DeMets cut-off for equally spaced GSD at alpha=0.025 (Change if desired)
cf <- -1 # Non-binding futility boundary (set to -10 if no futility boundary is desired)
n1 = 85 # stage-1 sample size ########################################
n2 = 170 # stage-2 sample size ########################################
#######################################################################

########################################################################
# Input parameters for an Adaptive Promising Zone Design
# Based on conditional power evaluated at the stage-1 estimate of delta
sigma = 20 ############################################################
nmax = 340 ############################################################
cp_min = 0.5 ##########################################################
cp_max = 0.9 ##########################################################
cp_target = 0.9 #######################################################
########################################################################

########################################################################
# Value of delta for which you would like to have a conditional power profile
# of your adaptive design. Typically you would input the smallest 
# clinically meaning full delta here, but you can also use any other value of interest
delta.plot = 7
########################################################################


################################################################
use.conventional <- cp_min >= 0.5


# CP with n1 at interim and n2 at final

cp <- function(z1, delta, sigma, n1, n2)
{
  dA <- (c2 * sqrt(n2) - z1 * sqrt(n1))/
    sqrt(n2 - n1)
  
  dMean <- delta * sqrt(n2 - n1)/(2 * sigma)
  
  pnorm(dA - dMean, lower.tail = FALSE)
}


# CP with n1 at interim and n2star > n2 at final

cp.star <- function(z1, delta, sigma, n1, n2, n2star)
{
  pnorm(
    (c2 * sqrt(n2) - z1 * sqrt(n1))/
      sqrt(n2 - n1) -
      delta * sqrt(n2star - n1)/(2 * sigma),
    lower.tail = FALSE
  )
}


# CP after adaptation using the selected final test statistic.
# The SSR rule itself continues to use the pre-specified weights.
cp.final <- function(z1, delta, sigma, n1, n2, n2star)
{
  if (use.conventional) {
    pnorm(
      (c2 * sqrt(n2star) - z1 * sqrt(n1))/
        sqrt(n2star - n1) -
        delta * sqrt(n2star - n1)/(2 * sigma),
      lower.tail = FALSE
    )
  } else {
    cp.star(z1, delta, sigma, n1, n2, n2star)
  }
}


# CP evaluated at delta.hat with n1 at interim and n2 at final
# Equation (5.2.8)

cp.delta.hat <- function(z1, n1, n2)
{
  dA <- (c2 * sqrt(n2) - z1 * sqrt(n1))/
    sqrt(n2 - n1)

  dMean <- z1 * sqrt(n2 - n1)/sqrt(n1)

  pnorm(dA - dMean, lower.tail = FALSE)
}


# CP evaluated at delta.hat with n1 at interim and n2star > n2 at final
# Equation (5.2.9)

cp.delta.hat.star <- function(z1, n1, n2, n2star)
{
  pnorm(
    (c2 * sqrt(n2) - z1 * sqrt(n1))/
      sqrt(n2 - n1) -
      z1 * sqrt(n2star - n1)/sqrt(n1),
    lower.tail = FALSE
  )
}


# Input z1 and output cp.diff.z1 = estimated cp minus target.cp

cp.diff.z1 <- function(x, n1, n2, target.cp)
{
  cp.delta.hat(x, n1, n2) - target.cp
}


# Input n2star and output cp.diff.n2star = estimated CP minus target.cp

cp.diff.n2star <- function(
    x, n1, n2, z1, target.cp
)
{
  cp.delta.hat.star(z1, n1, n2, x) - target.cp
}


# Find ss such that estimated CP equals target.cp at a given z1
# Equations (5.2.12) and (5.2.13)

get.req.ss <- function(
    z1, n2, nmax, n1, target.cp
)
{
  if (z1 <= 0 || cp.delta.hat.star(z1, n1, n2, n2) >= target.cp)
    ss <- n2
  else if (cp.delta.hat.star(z1, n1, n2, nmax) <= target.cp)
    ss <- nmax
  else
    ss <- uniroot(
      function(x)
        cp.diff.n2star(
          x, n1, n2, z1, target.cp
        ),
      c(n2, nmax),
      tol = 1.0E-12
    )$root

  return(min(max(ss, n2), nmax))
}


Vectorize.get.req.ss <- Vectorize(
  get.req.ss,
  SIMPLIFY = FALSE
)


# Identify the promising zone (z.l and z.u)
# Solve equation (5.2.10) for z.l

z.l <- uniroot(
  function(x)
    cp.diff.z1(x, n1, n2, target.cp = cp_min),
  c(-6, 6),
  tol = 1.0E-12
)$root


# Solve equation (5.2.11) for z.u

z.u <- uniroot(
  function(x)
    cp.diff.z1(x, n1, n2, target.cp = cp_max),
  c(-6, 6),
  tol = 1.0E-12
)$root

stopifnot(cf <= z.l, z.l <= z.u, z.u < ce)




# ------------------------------------------------------------
# Promising-zone annotation settings
# ------------------------------------------------------------

# Horizontal center of the promising zone
zone.center <- (z.l + z.u) / 2

# Vertical annotation positions for the sample size plot
ss.annotation.title  <- n1 + (9/17) * (n2 - n1)
ss.annotation.limits <- n1 + (3/17) * (n2 - n1)

# Vertical annotation positions for the conditional power plot
cp.annotation.title  <- (5/18) * cp_target
cp.annotation.limits <- (3/18) * cp_target

# Promising-zone limits displayed to three decimal places.
# Unicode characters are used to avoid the parse() error.
zone.label <- sprintf(
  "%.3f \u2264 z\u2081 \u2264 %.3f",
  z.l,
  z.u
)


# Generate z1 values

z.1 <- seq(-2.5, 3.5, by = 0.001)


z.1.fut <- z.1[z.1 < cf]

Z1.Fut.Data <- as.data.frame(
  cbind(Z.1 = z.1.fut, SS = n1)
)


z.1.low <- z.1[z.1 >= cf & z.1 < z.l]

Z1.Low.Data <- as.data.frame(
  cbind(Z.1 = z.1.low, SS = n2)
)


z.1.mid <- z.1[z.1 >= z.l & z.1 <= z.u]

req.ss <- rep(n2, length(z.1.mid))

for (i in seq_along(z.1.mid))
{
  req.ss[i] <- get.req.ss(
    z.1.mid[i],
    n2,
    nmax,
    n1 = n1,
    target.cp = cp_target
  )
}

Z1.Mid.Data <- as.data.frame(
  cbind(Z.1 = z.1.mid, SS = req.ss)
)


z.1.high <- z.1[z.1 > z.u & z.1 < ce]

Z1.High.Data <- as.data.frame(
  cbind(Z.1 = z.1.high, SS = n2)
)


z.1.sup <- z.1[z.1 >= ce]

Z1.Sup.Data <- as.data.frame(
  cbind(Z.1 = z.1.sup, SS = n1)
)


Z1.SS.Plot.Data <- rbind(
  Z1.Fut.Data,
  Z1.Low.Data,
  Z1.Mid.Data,
  Z1.High.Data,
  Z1.Sup.Data
)


# ------------------------------------------------------------
# Plot sample size versus z1
# ------------------------------------------------------------

SS.Plot <- ggplot(
  data = Z1.SS.Plot.Data,
  aes(x = Z.1, y = SS)
) +
  
  geom_line(linewidth = 1.5) +
 
  coord_cartesian(
    xlim = c(-1.5, 3.5),
    ylim = c(n1, nmax) 
  ) +
  
  scale_x_continuous(
    breaks = seq(-1.5, 3.5, by = 0.5)
  ) +
  
  scale_y_continuous(
    breaks = seq(n1, nmax, by = 40)
  ) +
  
  geom_vline(
    linetype = "dashed",
    color = "red",
    linewidth = 1.5,
    xintercept = z.l
  ) +
  
  geom_vline(
    linetype = "dashed",
    color = "red",
    linewidth = 1.5,
    xintercept = z.u
  ) +
  
  xlab("Interim Test Statistic Z1") +
  
  ylab("Sample Size") +
  
  # Promising Zone: centered between the two red lines
  annotate(
    "text",
    x = zone.center,
    y = ss.annotation.title,
    label = "Promising Zone",
    size = 8.5
  ) +
  
  annotate(
    "text",
    x = zone.center,
    y = ss.annotation.limits,
    label = zone.label,
    size = 8.5,
    parse = FALSE
  ) +
  
  theme(
    axis.title.x = element_text(size = 26),
    axis.title.y = element_text(size = 26),
    axis.text.x  = element_text(size = 22),
    axis.text.y  = element_text(size = 22)
  )


SS.Plot


# ------------------------------------------------------------
# Get the conditional power in the different zones
# ------------------------------------------------------------

CP.Fut <- rep(0, length(z.1.fut))


CP.L <- sapply(
  z.1[z.1 >= cf & z.1 < z.l],
  cp,
  delta = delta.plot,
  sigma = sigma,
  n1 = n1,
  n2 = n2
)


CP.H <- sapply(
  z.1[z.1 > z.u & z.1 < ce],
  cp,
  delta = delta.plot,
  sigma = sigma,
  n1 = n1,
  n2 = n2
)


z.1.mid <- z.1[z.1 >= z.l & z.1 <= z.u]


CP.M <- cp.final(
  z1 = z.1.mid,
  delta = delta.plot,
  sigma = sigma,
  n1 = n1,
  n2 = n2,
  n2star = req.ss
)


CP.Sup <- rep(1, length(z.1.sup))


Z1.CP.Plot.Data <- as.data.frame(
  cbind(
    Z.1 = Z1.SS.Plot.Data$Z.1,
    CP = c(CP.Fut, CP.L, CP.M, CP.H, CP.Sup)
  )
)


# Dotted red curve: CP at delta.plot with NO adaptive increase
# between z_L and z_U (for reference)

z.red <- seq(z.l, z.u, by = 0.001)


Red.Curve.Data <- data.frame(
  Z.1 = z.red,
  CP = sapply(
    z.red,
    cp,
    delta = delta.plot,
    sigma = sigma,
    n1 = n1,
    n2 = n2
  )
)


# ------------------------------------------------------------
# Plot conditional power versus z1
# ------------------------------------------------------------

CP.Plot <- ggplot(
  data = Z1.CP.Plot.Data,
  aes(x = Z.1, y = CP)
) +
  
  geom_line(linewidth = 1.5) +
  
  coord_cartesian(
    xlim = c(-1.5, 3.5),
    ylim = c(0, 1)
  ) +
  
  scale_x_continuous(
    breaks = seq(-1.5, 3.5, by = 0.5)
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.1)
  ) +
  
  geom_vline(
    linetype = "dashed",
    color = "red",
    linewidth = 1.5,
    xintercept = z.l
  ) +
  
  geom_vline(
    linetype = "dashed",
    color = "red",
    linewidth = 1.5,
    xintercept = z.u
  ) +
  
  xlab("Interim Test Statistic Z1") +
  
  ylab(bquote("Conditional Power Evaluated at " ~ delta == .(delta.plot))) +
  
  # Promising Zone: centered between the two red lines
  annotate(
    "text",
    x = zone.center,
    y = cp.annotation.title,
    label = "Promising Zone",
    size = 8.5
  ) +
  
  annotate(
    "text",
    x = zone.center,
    y = cp.annotation.limits,
    label = zone.label,
    size = 8.5,
    parse = FALSE
  ) +
  geom_line(
    data = Red.Curve.Data,
    aes(x = Z.1, y = CP),
    inherit.aes = FALSE,
    color = "red",
    linetype = "dotted",
    linewidth = 1.5
  ) +
  
  theme(
    axis.title.x = element_text(size = 26),
    axis.title.y = element_text(size = 26),
    axis.text.x  = element_text(size = 22),
    axis.text.y  = element_text(size = 22)
  )


CP.Plot


# ------------------------------------------------------------
# Arrange the plots in one column
# ------------------------------------------------------------

combined_plot <- grid.arrange(
  SS.Plot,
  CP.Plot,
  ncol = 1
)

combined_plot


# Save the plot


ggsave(
  filename = file.path(
    out.dir,
    "SampleSizeRuleEstChen.png"
  ),
  plot = combined_plot,
  width = 15,
  height = 15,
  units = "in",
  dpi = 300
)

# ------------------------------------------------------------
# Display and save the promising zone boundaries
# ------------------------------------------------------------

Promising.Zone <- data.frame(
  cp_min = cp_min,
  cp_max = cp_max,
  z_L = round(z.l, 4),
  z_U = round(z.u, 4)
)

# Save the CSV. If Windows has locked the existing file (for example,
# because it is open in Excel), save a uniquely named copy in Results.
csv.file <- file.path(out.dir, "Promising Zone.csv")

tryCatch(
  suppressWarnings(write.csv(Promising.Zone, csv.file, row.names = FALSE)),
  error = function(e) {
    alternate.file <- tempfile(
      pattern = "Promising Zone_",
      tmpdir = out.dir,
      fileext = ".csv"
    )
    tryCatch(
      {
        write.csv(Promising.Zone, alternate.file, row.names = FALSE)
        message("Could not overwrite Promising Zone.csv. Saved instead to: ",
                alternate.file)
      },
      error = function(e2) {
        warning("Could not save the promising-zone CSV in ", out.dir,
                ". Close any open CSV files and check folder permissions. ",
                "Details: ", conditionMessage(e2), call. = FALSE)
      }
    )
  }
)

cat("\nPromising Zone\n\n")
print(Promising.Zone, row.names = FALSE)
