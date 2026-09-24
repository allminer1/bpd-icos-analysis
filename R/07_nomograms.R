if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- Sys.getenv("BPD_PROJECT_ROOT", ".")
# =====================================================================
# Nomograms for Model 1 and Model 2.
# Built from the PENALISED (LASSO) coefficients back-transformed to the
# original expression scale.  An unpenalised refit is unstable at these
# sample sizes (Model 1 approaches complete separation).
# =====================================================================
FN <- file.path(PROJECT_ROOT, "models")
source(file.path(FN,"ml_core.R"))
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(glmnet)})

build_nomogram <- function(X, b_std, b0_std, mu, sdv, title, outfile,
                           min_points = 5, w = 9.6, h = 4.8) {
  sel <- names(b_std)[abs(b_std) > 1e-8]
  if (!length(sel)) { warning("no predictor retained; nomogram skipped"); return(NULL) }
  b_raw  <- b_std[sel]/sdv[sel]
  b0_raw <- b0_std - sum(b_std[sel]*mu[sel]/sdv[sel])
  rng <- lapply(sel, function(v) range(X[,v])); names(rng) <- sel
  lowend <- function(v) rng[[v]][ if (b_raw[v] > 0) 1 else 2 ]
  span <- sapply(sel, function(v) abs(b_raw[v])*diff(rng[[v]])); maxspan <- max(span)
  pts_of <- function(v,x) 100*(b_raw[v]*(x-lowend(v)))/maxspan
  draw <- sel[span/maxspan*100 >= min_points]; omit <- setdiff(sel, draw)

  varax <- bind_rows(lapply(draw, function(v){
    at <- pretty(rng[[v]],6); at <- at[at>=rng[[v]][1] & at<=rng[[v]][2]]
    data.frame(name=v, value=at, x=pts_of(v,at)) }))
  tot_max <- sum(sapply(draw, function(v) max(pts_of(v,rng[[v]]))))
  lp_of <- function(tp) b0_raw + sum(sapply(sel, function(v) b_raw[v]*lowend(v))) +
    (if (length(omit)) sum(sapply(omit, function(v) b_raw[v]*(mean(X[,v])-lowend(v)))) else 0) +
    tp*maxspan/100
  probs <- c(.05,.1,.25,.5,.75,.9,.95)
  tp_for_p <- sapply(probs, function(p){ f <- function(tp) plogis(lp_of(tp))-p
    if (f(0)>0 || f(tot_max)<0) return(NA_real_); uniroot(f,c(0,tot_max))$root })

  lab <- c("Points", draw, "Total points", "Probability of BPD")
  ypos <- setNames(rev(seq_along(lab)), lab)
  ta <- pretty(c(0,tot_max),8); ta <- ta[ta>=0 & ta<=tot_max]
  allax <- bind_rows(
    data.frame(name="Points", value=seq(0,100,10), x=seq(0,100,10)), varax,
    data.frame(name="Total points", value=ta, x=ta/tot_max*100),
    data.frame(name="Probability of BPD", value=probs, x=tp_for_p/tot_max*100))
  allax <- allax[is.finite(allax$x),]; allax$y <- ypos[allax$name]
  lines <- allax %>% group_by(name,y) %>% summarise(x=min(x), xend=max(x), .groups="drop")

  p <- ggplot()+
    geom_segment(data=lines, aes(x=x,xend=xend,y=y,yend=y), linewidth=.45)+
    geom_segment(data=allax, aes(x=x,xend=x,y=y,yend=y+.14), linewidth=.4)+
    geom_text(data=allax, aes(x=x,y=y+.20,
      label=ifelse(name=="Probability of BPD", sprintf("%.2f",value),
                   format(round(value,2), trim=TRUE))), size=2.9, vjust=0)+
    geom_text(data=data.frame(name=names(ypos), y=as.numeric(ypos)),
              aes(x=-8,y=y,label=name), hjust=1, size=3.4)+
    scale_y_continuous(limits=c(.6,length(lab)+.7))+scale_x_continuous(limits=c(-46,105))+
    labs(title=title, caption=if (length(omit)) sprintf(
      "%s was retained by LASSO but contributes <%d points across its observed range and is held at its mean.",
      paste(omit,collapse=", "), min_points) else NULL)+
    theme_void(base_size=12)+
    theme(plot.title=element_text(hjust=.5,size=13,margin=margin(b=14)),
          plot.caption=element_text(hjust=.5,size=8.5,colour="grey35",margin=margin(t=12)),
          plot.margin=margin(14,18,14,10))
  ggsave(outfile, p, width=w, height=h, dpi=300)
  tp_i <- sapply(seq_len(nrow(X)), function(i) sum(sapply(draw, function(v) pts_of(v,X[i,v]))))
  list(p_nom=plogis(lp_of(tp_i)),
       tab=data.frame(Variable=sel, coef_standardised=round(as.numeric(b_std[sel]),4),
                      coef_original_scale=round(as.numeric(b_raw),4),
                      OR_per_SD=round(exp(as.numeric(b_std[sel])),3),
                      points_range=round(as.numeric(span/maxspan*100),1)))
}

for (cfg in list(
  list(tag="model1", fig="Fig6_nomogram_model1.png", tab="Table_15_nomogram_model1.csv",
       title="Nomogram for predicting BPD from the microRNA model"),
  list(tag="model2", fig="Fig14_nomogram_model2.png", tab="Table_25_nomogram_model2.csv",
       title="Nomogram for predicting BPD from the gene expression model"))) {
  rf <- file.path(FN,"results",paste0(cfg$tag,".rds"))
  if (!file.exists(rf)) { cat(sprintf("[skipped] %s -- results not found\n", cfg$tag)); next }
  M <- readRDS(rf)
  cf <- as.numeric(coef(M$cvfit, s=M$lambda))
  nm <- build_nomogram(M$X, setNames(cf[-1], M$vars), cf[1], M$mu, M$sdv,
                       cfg$title, file.path(FN,"figures",cfg$fig))
  if (is.null(nm)) next
  pm <- as.numeric(predict(M$cvfit, newx=M$Z, s=M$lambda, type="response"))
  cat(sprintf("\n%s\n  nomogram vs model: max |diff| = %.4f, r = %.5f\n",
              cfg$title, max(abs(nm$p_nom-pm)), cor(nm$p_nom,pm)))
  print(nm$tab, row.names=FALSE)
  write.csv(nm$tab, file.path(FN,"tables",cfg$tab), row.names=FALSE)
}
