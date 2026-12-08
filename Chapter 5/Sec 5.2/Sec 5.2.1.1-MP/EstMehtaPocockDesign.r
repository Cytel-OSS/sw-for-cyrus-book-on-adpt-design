################################################################################
# Mehta-Pocock (2011) promising zone design based on the stage-1 estimate
# of delta. The promising zone is computed, not supplied by the user.
# Sample size increases are permitted only where the adjusted critical
# value c2(z1) is no greater than the base case critical value c2.
# The conventional cumulative Wald statistic is used throughout.
# The SSR rule is based on equations (5.2.12) and (5.2.13).
################################################################################

rm(list = ls())

library(ggplot2)
library(gridExtra)
library(latex2exp)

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
# Input parameters for a Mehta-Pocock Promising Zone Design
# Based on conditional power evaluated at the stage-1 estimate of delta
sigma = 20 ############################################################
nmax = 340 ############################################################
cp_target = 0.9 #######################################################
# cp_min : Computed by the Mehta-Pocock method
# cp_max : Computed by the Mehta-Pocock method
#####################################################################################

# Value of delta for which you would like to have a conditional power profile
# of your adaptive design. Typically you would input the smallest 
# clinically meaning full delta here, but you can also use any other value of interest
delta.plot = 0.29

#####################################################################################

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
  sec.dir = "Chapter 5/Sec 5.2/Sec 5.2.1.1-MP/"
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


# CP after adaptation using the conventional cumulative Wald statistic.
cp.final <- function(z1, delta, sigma, n1, n2, n2star)
{
  pnorm(
    (c2 * sqrt(n2star) - z1 * sqrt(n1))/
      sqrt(n2star - n1) -
      delta * sqrt(n2star - n1)/(2 * sigma),
    lower.tail = FALSE
  )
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


# ------------------------------------------------------------
# Identify the Mehta-Pocock promising zone
# ------------------------------------------------------------

stopifnot(n1 > 0, n2 > n1, nmax >= n2, sigma > 0,
          c2 > 0, cf < ce, cp_target > 0, cp_target < 1)
if (nmax == n2) stop("No sample size increase is possible: nmax equals n2.")

# Candidate upper boundary: estimated CP of the original design
# reaches cp_target. Above this point no increase is needed.
z.target <- (c2 * sqrt(n2) + qnorm(cp_target) * sqrt(n2-n1)) *
  sqrt(n1)/n2
z.u <- min(z.target, ce)

# Adjusted critical value for the candidate SSR rule.
c2.adjusted <- function(z1, n2star)
{
  (sqrt((n2star-n1)/(n2-n1)) *
     (c2 * sqrt(n2) - z1 * sqrt(n1)) + z1 * sqrt(n1))/sqrt(n2star)
}

# Equivalent stable form of c2(z1) <= c2 for n2star > n2.
# Unlike subtracting the critical values directly, this does not
# produce spurious zeros as the sample size approaches n2.
mp.margin <- function(z1)
{
  ss <- vapply(z1, get.req.ss, numeric(1), n2 = n2,
               nmax = nmax, n1 = n1, target.cp = cp_target)
  r <- sqrt((ss-n1)/(n2-n1))
  z1 - c2 * sqrt(n1) * (r+1)/(r*sqrt(n2)+sqrt(ss))
}

# Find the first safe crossing in the region where SSR can occur.
# The upper endpoint is the target-CP boundary or early efficacy.
z.start <- max(cf, 0)
if (z.u <= z.start) stop("No nonempty Mehta-Pocock promising zone.")
z.search <- seq(z.start, z.u, length.out = 10001)
margin <- mp.margin(z.search)
idx <- which(margin >= 0)
if (!length(idx) || idx[1] == length(z.search))
  stop("No nonempty Mehta-Pocock promising zone for these inputs.")
k <- idx[1]
if (any(margin[k:length(margin)] < -1e-10))
  stop("Safe region is not a single interval; check the design inputs.")
z.l <- if (k == 1L) z.start else uniroot(mp.margin,
  c(z.search[k-1L], z.search[k]), tol = 1e-12)$root

cp_min <- cp.delta.hat(z.l, n1, n2)
cp_max <- cp.delta.hat(z.u, n1, n2)

# Pointwise verification for each actual sample size increase.
get.mp.ss <- function(z1, n2, nmax, n1, target.cp)
{
  ss <- get.req.ss(z1, n2, nmax, n1, target.cp)
  if (ss > n2 && c2.adjusted(z1, ss) > c2 + 1e-10)
    stop("Unsafe sample size increase detected.")
  ss
}

# ------------------------------------------------------------
# Figures 5.2 and 5.3: candidate adjusted critical value
# ------------------------------------------------------------

# Diagnostic curves only: cap at nmax but allow the mathematical
# target-CP solution to fall below n2 beyond the promising zone.
# This is NOT the actual SSR rule used in Figure 5.1 or simulations.
# Equation (5.2.12) requires a nonnegative Stage 2 square root.
z.crit.limit <- (c2 * sqrt(n2) + qnorm(cp_target) * sqrt(n2-n1)) /
  sqrt(n1)

get.crit.ss <- function(z1)
{
  dA <- (c2 * sqrt(n2) - z1 * sqrt(n1))/sqrt(n2-n1)
  root <- (dA + qnorm(cp_target)) * sqrt(n1)/ifelse(z1 == 0, NA_real_, z1)
  ifelse(z1 > 0 & root >= 0,
         pmin(nmax, n1 + root^2), NA_real_)
}

# Common upper y-axis limit: adjusted critical value at z1 = 0,
# using the maximum candidate sample size (the limit as z1 -> 0+).
crit.y.max <- c2.adjusted(0, nmax)

# Find the right-hand crossing of this critical value, if it exists.
z.crit.left <- 0
z.crit.end <- z.crit.limit
crit.cross <- function(z1) c2.adjusted(z1, get.crit.ss(z1)) - crit.y.max
if (z.target < z.crit.limit && crit.cross(z.target) < 0 &&
    c2.adjusted(z.crit.limit, n1) >= crit.y.max) {
  z.crit.end <- uniroot(function(z1) {
    if (z1 >= z.crit.limit) return(c2.adjusted(z.crit.limit, n1) - crit.y.max)
    crit.cross(z1)
  }, c(z.target, z.crit.limit), tol = 1e-12)$root
}

z.crit <- sort(unique(c(seq(0, z.crit.end, by = 0.0001),
                       z.crit.end, z.l, z.u, z.target)))
z.crit <- z.crit[z.crit >= 0 & z.crit <= z.crit.end]
# At zero use nmax, the right-hand limit of the diagnostic rule.
crit.values <- function(z) {
  ss <- get.crit.ss(z)
  ss[z == 0] <- nmax
  ss[z >= z.crit.limit] <- n1
  c2.adjusted(z, ss)
}
Critical.Data <- data.frame(Z.1 = z.crit,
  CP = cp.delta.hat(z.crit, n1, n2),
  Critical = crit.values(z.crit))

# Evaluate the CP-scale curve on a uniformly spaced CP grid.
cp.crit.left <- cp.delta.hat(0, n1, n2)
cp.crit.right <- cp.delta.hat(z.crit.end, n1, n2)
cp.crit <- sort(unique(c(seq(cp.crit.left, cp.crit.right, by = 0.0001),
                        cp.crit.right, cp_min, cp_max, cp_target)))
cp.crit <- cp.crit[cp.crit >= cp.crit.left & cp.crit <= cp.crit.right]
z.from.cp <- (c2 * sqrt(n2) + qnorm(cp.crit) * sqrt(n2-n1)) *
  sqrt(n1)/n2
z.from.cp <- sort(unique(c(pmax(0, pmin(z.crit.end, z.from.cp)), z.crit)))
Critical.CP.Data <- data.frame(Z.1 = z.from.cp,
  CP = cp.delta.hat(z.from.cp, n1, n2),
  Critical = crit.values(z.from.cp))

# Keep the lower y-axis limit close to the minimum of the curves.
crit.y.min <- min(c(c2, Critical.Data$Critical, Critical.CP.Data$Critical), na.rm = TRUE)
crit.y.min <- crit.y.min - 0.03 * (crit.y.max - crit.y.min)

critical.plot <- function(xvar, lower, upper, axis.label, plot.title)
{
  if (xvar == "CP") {
    plot.data <- Critical.CP.Data
    x.limits <- c(0, cp.crit.right)
    x.breaks <- seq(0, 1, by = 0.05)
    x.minor <- seq(0, 1, by = 0.025)
    x.labels <- function(x) sprintf("%.2f", x)
  } else {
    plot.data <- Critical.Data
    x.limits <- c(0, z.crit.end)
    x.breaks <- seq(0, z.crit.end, by = 0.25)
    x.minor <- seq(0, z.crit.end, by = 0.125)
    x.labels <- function(x) sprintf("%.2f", x)
  }

  ggplot(plot.data, aes(x = .data[[xvar]], y = Critical)) +
    geom_line(linewidth = 1.2, na.rm = TRUE) +
    geom_hline(yintercept = c2, color = "red", linetype = "dashed",
               linewidth = 0.6) +
    scale_x_continuous(limits = x.limits, breaks = x.breaks,
                       minor_breaks = x.minor, labels = x.labels,
                       expand = expansion(mult = 0)) +
    scale_y_continuous(
      breaks = function(limits) seq(floor(limits[1]/0.05)*0.05,
                                    ceiling(limits[2]/0.05)*0.05, by = 0.05),
      minor_breaks = NULL,
      labels = function(y) sprintf("%.2f", y),
      expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(crit.y.min, crit.y.max), expand = FALSE) +
    geom_vline(xintercept = c(lower, upper), color = "red",
               linetype = "dashed", linewidth = 1.2) +
    annotate("text", x = (lower+upper)/2,
             y = c2 + 0.12 * (crit.y.max - c2),
             label = sprintf("Promising Zone: %.3f to %.3f", lower, upper),
             vjust = 0, size = 7.5) +
    labs(title = plot.title, x = axis.label,
         y = expression("Boundaries "*c[2]*" and "*c[2](z[1]))) +
    theme(axis.title = element_text(size = 22),
          axis.text.x = element_text(size = 15),
          axis.text.y = element_text(size = 18),
          axis.ticks = element_line(color = "grey25"),
          axis.ticks.length = grid::unit(3, "pt"),
          panel.grid.major.x = element_line(color = "grey70", linewidth = 0.5),
          panel.grid.minor.x = element_line(color = "grey85", linewidth = 0.3),
          panel.grid.major.y = element_line(color = "grey70", linewidth = 0.5),
          panel.grid.minor.y = element_blank(),
          plot.title = element_text(size = 22, hjust = 0.5))
}

Critical.Z.Plot <- critical.plot("Z.1", z.l, z.u,
  "Interim Test Statistic Z1",
  "Mehta-Pocock Restricted Promising Zone on Z-scale")
Critical.CP.Plot <- critical.plot("CP", cp_min, cp_max,
  expression(CP[hat(delta)[1]](z[1],n[2])),
  "Mehta-Pocock Restricted Promising Zone on CP Scale")

print(Critical.Z.Plot)
print(Critical.CP.Plot)
ggsave(file.path(out.dir, "MehtaPocockRestrictedZoneZScale.png"),
       Critical.Z.Plot, width = 15, height = 8, units = "in", dpi = 600)
ggsave(file.path(out.dir, "MehtaPocockRestrictedZoneCPScale.png"),
       Critical.CP.Plot, width = 15, height = 8, units = "in", dpi = 600)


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
  cbind(Z.1 = z.1.fut, SS = rep(n1, length(z.1.fut)))
)


z.1.low <- z.1[z.1 >= cf & z.1 < z.l]

Z1.Low.Data <- as.data.frame(
  cbind(Z.1 = z.1.low, SS = rep(n2, length(z.1.low)))
)


z.1.mid <- z.1[z.1 >= z.l & z.1 <= z.u & z.1 < ce]

req.ss <- rep(n2, length(z.1.mid))

for (i in seq_along(z.1.mid))
{
  req.ss[i] <- get.mp.ss(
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
  cbind(Z.1 = z.1.high, SS = rep(n2, length(z.1.high)))
)


z.1.sup <- z.1[z.1 >= ce]

Z1.Sup.Data <- as.data.frame(
  cbind(Z.1 = z.1.sup, SS = rep(n1, length(z.1.sup)))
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


z.1.mid <- z.1[z.1 >= z.l & z.1 <= z.u & z.1 < ce]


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
    CP = c(CP.Fut, unlist(CP.L), CP.M, unlist(CP.H), CP.Sup)
  )
)


# Dotted red curve: CP at delta.plot with NO adaptive increase
# from z_L to the right edge of the plot (for reference).
# The base case stops for efficacy at ce.

z.red <- sort(unique(c(seq(z.l, max(z.1), by = 0.001),
                       max(z.1), z.u, ce)))
z.red <- z.red[z.red >= z.l & z.red <= max(z.1)]


Red.Curve.Data <- data.frame(
  Z.1 = z.red,
  CP = ifelse(z.red >= ce, 1,
    cp(z.red, delta.plot, sigma, n1, n2))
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
    "SampleSizeRuleEstMehtaPocock.png"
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
  cp_min = round(cp_min, 4),
  cp_max = round(cp_max, 4),
  z_L = round(z.l, 4),
  z_U = round(z.u, 4)
)

# Save the CSV. If Windows has locked the existing file (for example,
# because it is open in Excel), save a uniquely named copy in results.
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
