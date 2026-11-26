# Render the README illustration from the packaged data; no model is fitted.
# From the package root: Rscript tools/render_wdi_showcase.R NEW_FILE.png
args <- commandArgs(TRUE)
if (length(args) != 1L || file.exists(args[1L]))
  stop("Provide one new output PNG path")
e <- new.env()
load("data/wdi_lhwr.rda", envir = e)
d <- subset(e$wdi_lhwr, year == 2024)
z <- as.matrix(d[c("z0_lorentz", "z1_lorentz", "z2_lorentz")])
p <- z[, 2:3] / (1 + z[, 1])
anchors <- c(which.min(z[, 2]), which.max(z[, 2]), which.min(rowSums(z[, 2:3]^2)))
stopifnot(nrow(d) == 141L, all(rowSums(p^2) < 1), all(is.finite(d$gdp_growth)),
          identical(as.character(d$iso3[anchors]), c("CAF", "LUX", "GAB")))
g <- d$gdp_growth
lim <- range(g)
palette <- function(x) {
  ramp <- function(cols, t) rgb(colorRamp(cols)(pmin(1, pmax(0, t))), maxColorValue = 255)
  ifelse(x < 0, ramp(c("#F1EDE5", "#385686"), x / lim[1]),
         ramp(c("#F1EDE5", "#B55028"), x / lim[2]))
}
png(args[1L], width = 920, height = 800, res = 154, type = "cairo", bg = "white")
par(mar = c(0.1, 0.1, 0.1, 0.1), family = "sans", fg = "#243C40")
plot.new()
plot.window(c(-1.12, 1.12), c(-1.40, 1.04), asp = 1, xaxs = "i", yaxs = "i")
angle <- seq(0, 2*pi, length.out = 361)
for (r in c(0.25, 0.5, 0.75, 1))
  lines(r*cos(angle), r*sin(angle), col = if (r == 1) "#197879" else "#DFE9E6",
        lwd = if (r == 1) 2 else 0.8)
segments(c(-1,0), c(0,-1), c(1,0), c(0,1), col = "#DFE9E6")
points(p, pch = 21, bg = palette(g), col = "#526166", lwd = 0.6, cex = 1.12)
offsets <- rbind(c(-0.16,-0.08), c(0.06,0.16), c(0.19,-0.09))
for (j in seq_along(anchors)) {
  i <- anchors[j]; label <- p[i,] + offsets[j,]
  segments(p[i,1], p[i,2], label[1], label[2], col = "#314C4F")
  text(label[1], label[2], d$iso3[i], pos = if (j == 1) 2 else 4,
       offset = 0.12, font = 2, cex = 0.87)
}
x <- seq(-0.73, 0.73, length.out = 241)
values <- seq(lim[1], lim[2], length.out = length(x))
rect(head(x,-1), -1.24, tail(x,-1), -1.19, border = NA,
     col = palette((head(values,-1) + tail(values,-1))/2))
text(0,-1.10,"Observed GDP growth, 2024 (%)", font=2, cex=0.86)
ticks <- c(lim[1], 0, lim[2])
text(-0.73 + 1.46*(ticks-lim[1])/diff(lim), -1.31, format(round(ticks,1),trim=TRUE), cex=0.8)
invisible(dev.off())
