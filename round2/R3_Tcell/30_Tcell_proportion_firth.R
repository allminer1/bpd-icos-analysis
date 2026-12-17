# R version of py/30_Tcell_proportion_firth.py (co-author's specification). Not run in this session (no R here);
# the Python version reproduces logistf to 4 decimals. Input: R3_Tcell/R3_Tcell_analysis_set.csv (61 infants, GSE220135 day 14).
library(logistf)
d <- read.csv("R3_Tcell/R3_Tcell_analysis_set.csv", row.names = 1)
clip <- function(p) pmin(pmax(p, 0.001), 0.999)
d$zT <- as.numeric(scale(qlogis(clip((d$cd4t + d$cd8t) / 100))))       # steps 1-2
m  <- logistf(y ~ zT + ga + bw100 + male, data = d)                       # step 3
exp(cbind(OR = coef(m), confint(m)))["zT", ]; m$prob["zT"]               # step 4: expect 0.24 (0.06-0.67), P = 0.005
m0 <- logistf(y ~ module + ga + bw100 + male, data = d)                   # step 5
m1 <- logistf(y ~ module + zT + ga + bw100 + male, data = d)
exp(coef(m0)["module"]); exp(coef(m1)["module"])                         # expect 0.33 -> 0.50
100 * (1 - coef(m1)["module"] / coef(m0)["module"])                       # % reduction in log-OR, expect 38
