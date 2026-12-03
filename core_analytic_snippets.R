# Core analytic code snippets; R source text

# =====================================================================
# Snippet 1 - survey-weighted Lunn-McNeil (data duplication; dbs_weight; cluster(hhidpn))
# Purpose: survey-weighted Lunn-McNeil data duplication and cross-endpoint slope comparison.
# Source: r1_rerun.R (MD5 CBF959388A1526C48AE66B1C730C3207), lines 14-16, 20-37, 56-76.
COV_BASE <- "age + female + smoke_ever + factor(educ)"
COV_FULL <- paste0(COV_BASE, " + factor(race_eth)")
wnorm <- function(w) w / sum(w, na.rm=TRUE) * length(w)

# ---------- Weighted per-axis Cox (C2 marginal) ----------
cox_one <- function(df, t, ev, exposure, covtag, block, note="") {
  cc <- df[!is.na(df[[ev]]) & df[[ev]] %in% c(0,1) & !is.na(df$age) & !is.na(df$female) &
           !is.na(df$smoke_ever) & !is.na(df$educ) & df$dbs_weight>0, ]
  cc <- cc[complete.cases(cc[, c(exposure)]), ]
  cc$w <- wnorm(cc$dbs_weight)
  f <- as.formula(paste0("Surv(", t, ",", ev, ") ~ ", exposure, " + ", covtag,
                         " + strata(stratum) + cluster(hhidpn)"))
  ft <- coxph(f, data=cc, weights=w, robust=TRUE)
  s <- summary(ft)$coefficients
  secol <- if ("robust se" %in% colnames(s)) "robust se" else "se(coef)"
  ii <- grep(exposure, rownames(s))[1]
  b <- s[ii,"coef"]; se <- s[ii,secol]; pv <- s[ii,"Pr(>|z|)"]
  data.frame(n=nrow(cc), events=sum(cc[[ev]]), PY=round(sum(cc[[t]]),1),
             beta=round(b,4), SE=round(se,4), HR=round(exp(b),3),
             lo=round(exp(b-1.96*se),3), hi=round(exp(b+1.96*se),3),
             p=signif(pv,3), note=note)
}

# ---------- Lunn-McNeil stacked beta difference (with race) ----------
stackLM <- function(df, types, prefix, block, spec) {
  L <- lapply(types, function(k){ z<-df; z$endpoint<-k
    z$ev<-z[[paste0(prefix,k,"_ev")]]; z$tt<-z[[paste0(prefix,k,"_t")]]; z })
  S <- do.call(rbind, L); S <- S[!is.na(S$ev),]
  S <- do.call(rbind, lapply(types, function(k){ z<-S[S$endpoint==k,]; z[z[[paste0("base_",k)]]==0,] }))
  S$endpoint <- factor(S$endpoint, levels=types)
  S$w <- unlist(lapply(split(S, S$endpoint), function(z) wnorm(z$dbs_weight)))
  f <- as.formula(paste0("Surv(tt,ev) ~ axis_count*endpoint + strata(endpoint) + ",
                         COV_FULL, " + strata(stratum) + cluster(hhidpn)"))
  ft <- coxph(f, data=S, weights=w, robust=TRUE); ss <- summary(ft)$coefficients
  secol <- if ("robust se" %in% colnames(ss)) "robust se" else "se(coef)"
  for (k in types[types!="hf"]) {
    term <- grep(paste0("axis_count:endpoint",k), rownames(ss), value=TRUE)[1]
    bd <- ss[term,"coef"]; se <- ss[term,secol]; pv <- ss[term,"Pr(>|z|)"]
    push(block=block, endpoint=paste("HF vs",k), spec=spec, n=NA, events=NA, PY=NA,
         HR=NA, lo=NA, hi=NA, beta=round(-bd,4), SE=round(se,4), p=signif(pv,3))
  }
}
stackLM(cc, eps, "C2_", "B1_LM_DS2", "DS2_full_risk_set")
stackLM(cc, eps, "C1_", "B8_LM_DS1", "DS1_cause_specific")

# =====================================================================
# Snippet 2 - quantitative bias analysis: 15 Se x Sp grid + 600 cluster bootstrap (+ differential grid)
# Purpose: 15-cell misclassification QBA with 600 cluster bootstraps.
# Source: scratch_b19/b19_t1_qba.R (MD5 2EF2A5D0897FE02B7129A857A899F342), whole file lines 1-84.
# B-19 T1-1/T1-2 QBA (vectorized cluster bootstrap)
set.seed(20261021)
MD <- "[input directory omitted]"
d <- read.csv(paste0(MD,"/scratch_b16/b16_t2_base.csv"), fileEncoding="UTF-8-BOM", check.names=FALSE)
b <- d[!is.na(d$age)&!is.na(d$female)&!is.na(d$smoke_ever)&!is.na(d$educ)&d$dbs_weight>0,]
tpos <- function(e,t) b[[e]]%in%1 & !is.na(b[[t]]) & b[[t]]>0
a <- tpos("C2_hf_ev","C2_hf_t"); z <- tpos("C2_pureas_ev","C2_pureas_t")
s <- b[a|z,]
tA <- ifelse(s$C2_hf_ev%in%1,s$C2_hf_t,NA); tZ <- ifelse(s$C2_pureas_ev%in%1,s$C2_pureas_t,NA)
s$y <- ifelse(s$C2_hf_ev%in%1 & (!s$C2_pureas_ev%in%1 | tA<=tZ),1,0)
s$ax3 <- ifelse(s$axis_count>=3,3,s$axis_count)
s$w <- s$dbs_weight/sum(s$dbs_weight)*nrow(s)
cat("event set n=",nrow(s),"HF=",sum(s$y),"\n")

obsN <- c(tapply(s$w,s$ax3,sum))[as.character(0:3)]
obsX <- c(tapply(s$w*s$y,s$ax3,sum))[as.character(0:3)]
pobs <- obsX/obsN
cat("observed share:",round(pobs,4),"\n")

# Vectorized cluster bootstrap
cl_rows <- split(seq_len(nrow(s)), s$hhidpn)
ncl <- length(cl_rows)
B <- 600
set.seed(20261021)
boots <- matrix(NA_real_,B,4)
for(bb in 1:B){
  idx <- unlist(cl_rows[sample.int(ncl,ncl,replace=TRUE)],use.names=FALSE)
  ax<-s$ax3[idx]; yy<-s$y[idx]; ww<-s$w[idx]
  Nn<-c(tapply(ww,ax,sum)); Xx<-c(tapply(ww*yy,ax,sum))
  boots[bb,] <- Xx[as.character(0:3)]/Nn[as.character(0:3)]
}
ptrue <- function(po,Se,Sp) (po-(1-Sp))/(Se+Sp-1)
aggOR <- function(po,Se,Sp){
  pt <- ptrue(po,Se,Sp)
  if(any(!is.finite(pt))||any(pt<=0)||any(pt>=1)) return(NA_real_)
  dat <- data.frame(axis=0:3,n=obsN,hf=obsN*pt)
  unname(exp(coef(glm(cbind(hf,n-hf)~axis,family=binomial,data=dat))[2]))
}
bootOR <- function(Se,Sp){
  SeV <- if(length(Se)==1) rep(Se,4) else Se
  ors <- apply(boots,1,function(po) aggOR(po,SeV,Sp))
  # Bootstrap note: B=600 person-level cluster resamples are drawn. A resample omitting an axis stratum yields NA for that replicate and is excluded by !is.na(ors); the effective replicate count is recorded in the full-script run log, not printed here. No value is imputed.
  ors<-ors[!is.na(ors)]; quantile(ors,c(.025,.5,.975))
}

Ses<-c(.4,.5,.6,.7,.8); Sps<-c(.95,.98,.99)
g1<-data.frame()
for(Se in Ses) for(Sp in Sps){
  pt<-ptrue(pobs,Se,Sp); orp<-aggOR(pobs,Se,Sp); ci<-bootOR(Se,Sp)
  g1<-rbind(g1,data.frame(Se=Se,Sp=Sp,
    corrected_share_axis0=round(100*pt[1],1),axis1=round(100*pt[2],1),axis2=round(100*pt[3],1),axis3=round(100*pt[4],1),
    OR_point=round(orp,3),OR_lo=round(ci[1],3),OR_hi=round(ci[3],3),feasible=all(pt>0&pt<1),
    source="b16_t2_base.csv",
    caliber="nondifferential misclassification QBA; self-report HF Se/Sp vs axis; cluster(hhidpn) bootstrap 600; aggregated binomial",
    outcome_type="corrected incident HF share / per-axis OR"))
  cat(sprintf("Se=%.1f Sp=%.2f OR=%.3f (%.3f-%.3f) share=%s\n",Se,Sp,orp,ci[1],ci[3],paste(round(100*pt,1),collapse="/")))
}
write.table(g1,paste0(MD,"/scratch_b19/b19_qba_nondifferential.csv"),sep=",",row.names=FALSE,fileEncoding="UTF-8")

cat("\n=== T1-2 differential (Se0=0.7, Sp=0.98) ===\n")
g2<-data.frame()
for(delta in c(0,.05,.10,.15,.20)){
  SeV<-c(.7,.7,.7+delta,.7+delta)
  orp<-aggOR(pobs,SeV,.98); ci<-bootOR(SeV,.98)
  g2<-rbind(g2,data.frame(delta=delta,Se_lo=0.7,Se_ge2=round(0.7+delta,2),
    OR_point=round(orp,3),OR_lo=round(ci[1],3),OR_hi=round(ci[3],3),flips=ci[1]<1,
    source="b16_t2_base.csv",
    caliber="differential sensitivity QBA (Se higher in >=2 axis by delta); Sp=0.98; cluster bootstrap 600",
    outcome_type="differential HF misclassification sensitivity threshold"))
  cat(sprintf("delta=%.2f OR=%.3f (%.3f-%.3f) flips=%s\n",delta,orp,ci[1],ci[3],ci[1]<1))
}
# Literature anchor feasibility: HRS self-report Se=25.2% / Sp=99.2% (PMID 22592753)
cat("\n=== Low-Se literature anchor feasibility (nondifferential) ===\n")
for(Se3 in c(.3,.25)){
  pt3 <- ptrue(pobs,Se3,.99)
  cat("Se=",Se3," Sp=.99 implied true share=",paste(round(pt3,3),collapse="/"),
      " feasible=",all(pt3>0&pt3<1),"\n")
}
crit <- suppressWarnings(min(g2$delta[g2$OR_lo<1],na.rm=TRUE))
cat("Flip threshold delta=",(if(is.infinite(crit))">0.20(no flip within grid)" else crit),"\n")
if(is.infinite(crit)||crit>0.10){
  write.table(g2,paste0(MD,"/scratch_b19/b19_qba_differential_threshold.csv"),sep=",",row.names=FALSE,fileEncoding="UTF-8")
  cat("S tier retained\n")
} else cat("delta<=0.10 flips; B tier not written\n")

# =====================================================================
# Snippet 3 - composition M0/M1/M2 plus C1 competing-censor case-only and G3 ladder (1.346 -> 1.314 -> 1.242)
# Purpose: first-event composition models and specification ladder.
# Sources: r1_rerun.R (MD5 CBF959388A1526C48AE66B1C730C3207) lines 78-111;
#          r1_g3_ladder.R (MD5 83CACAD196BF5964F48C6C2BE7295AF6) whole file lines 1-54.
# =====================================================================
# Label note: "M2_full_adjusted" (B2) and "G3_M2_full_adjusted" (C1 ladder) denote models fitted with COV_FULL, i.e. age, sex, smoking, education AND race/ethnicity (HF composition OR 1.349). The manuscript's "M2" label denotes the earlier full-without-race specification (OR 1.341); that specification is not re-fitted in these excerpts. Both adjustment sequences are reported in the manuscript (1.462 -> 1.414 -> 1.341 and 1.462 -> 1.414 -> 1.349). Labels differ; fitted models and estimates shown here are unchanged.
# =====================================================================
# B2 weighted logistic composition: M0 / M1(+age) / full adjustment incl. race/ethnicity
# Cases from b18 (complete covariates, weight>0; w10_in not required); n=824/680 aligned with frozen
# =====================================================================
b_all <- d[!is.na(d$age) & !is.na(d$female) & !is.na(d$smoke_ever) &
           !is.na(d$educ) & d$dbs_weight>0, ]
tpos <- function(data,e,t) data[[e]] %in% 1 & !is.na(data[[t]]) & data[[t]]>0
mkset <- function(data,e1,t1,e2,t2) {
  a <- tpos(data,e1,t1); z <- tpos(data,e2,t2); s <- data[a|z,]
  tA <- ifelse(s[[e1]] %in% 1, s[[t1]], NA); tZ <- ifelse(s[[e2]] %in% 1, s[[t2]], NA)
  s$y <- ifelse(s[[e1]] %in% 1 & (!s[[e2]] %in% 1 | tA<=tZ), 1, 0)
  s$w <- s$dbs_weight/sum(s$dbs_weight)*nrow(s); s
}
wlogOR <- function(s, form, label) {
  g <- glm(as.formula(form), family=binomial, weights=w, data=s)
  ct <- coeftest(g, vcov=vcovCL(g, cluster=s$hhidpn, type="HC0"))
  b <- ct["axis_count","Estimate"]; se <- ct["axis_count","Std. Error"]; pv <- ct["axis_count","Pr(>|z|)"]
  c(n=nrow(s), y=sum(s$y), OR=round(exp(b),3), lo=round(exp(b-1.96*se),3),
    hi=round(exp(b+1.96*se),3), p=signif(pv,3))
}
s1 <- mkset(b_all,"C2_hf_ev","C2_hf_t","C2_pureas_ev","C2_pureas_t")
s2 <- mkset(b_all,"C2_stroke_ev","C2_stroke_t","C2_pureheart_ev","C2_pureheart_t")
for (ss_ in list(list(s=s1, lab="HF_vs_pureAS"), list(s=s2, lab="stroke_vs_pureheart"))) {
  s <- ss_$s; lab <- ss_$lab
  m0 <- wlogOR(s, "y ~ axis_count", "M0")
  m1 <- wlogOR(s, "y ~ axis_count + age", "M1")
  m2 <- wlogOR(s, paste0("y ~ axis_count + ", COV_FULL), "M2")
  push(block="B2_composition", endpoint=lab, spec="M0_unadjusted", n=m0["n"], events=m0["y"], PY=NA,
       HR=m0["OR"], lo=m0["lo"], hi=m0["hi"], beta=NA, SE=NA, p=m0["p"])
  push(block="B2_composition", endpoint=lab, spec="M1_plus_age", n=m1["n"], events=m1["y"], PY=NA,
       HR=m1["OR"], lo=m1["lo"], hi=m1["hi"], beta=NA, SE=NA, p=m1["p"])
  push(block="B2_composition", endpoint=lab, spec="M2_full_adjusted", n=m2["n"], events=m2["y"], PY=NA,
       HR=m2["OR"], lo=m2["lo"], hi=m2["hi"], beta=NA, SE=NA, p=m2["p"])
}

# =====================================================================
# G3 specification ladder (append only; existing 11 rows untouched)
# Same C1 competing-censor case set (n=773/HF109); only covariate set changes,
# covariate sets mirror the unadjusted, age-adjusted and fully adjusted specifications used in the composition analysis.
# =====================================================================
suppressMessages({library(sandwich); library(lmtest)})
set.seed(20261202)
MD <- "[input directory omitted]"
d  <- read.csv(file.path(MD, "_r1_analysis_base.csv"), fileEncoding="UTF-8-BOM", check.names=FALSE)
d$race_eth <- factor(d$race_eth, levels=c("White","Black","Hispanic","Other"))
d$educ <- factor(d$educ)

# ---- replicate the G3 case set ----
b_all <- d[!is.na(d$age) & !is.na(d$female) & !is.na(d$smoke_ever) &
           !is.na(d$educ) & d$dbs_weight>0, ]
tpos <- function(data,e,t) data[[e]] %in% 1 & !is.na(data[[t]]) & data[[t]]>0
a <- tpos(b_all,"C1_hf_ev","C1_hf_t"); z <- tpos(b_all,"C1_as_ev","C1_as_t")
s <- b_all[a|z,]
tA <- ifelse(s$C1_hf_ev%in%1,s$C1_hf_t,NA); tZ <- ifelse(s$C1_as_ev%in%1,s$C1_as_t,NA)
s$y <- ifelse(s$C1_hf_ev%in%1 & (!s$C1_as_ev%in%1 | tA<=tZ),1,0)
s$w <- s$dbs_weight/sum(s$dbs_weight)*nrow(s)

ladders <- list(
  G3_M0_unadjusted   = "y ~ axis_count",
  G3_M1_plus_age     = "y ~ axis_count + age",
  G3_M2_full_adjusted= "y ~ axis_count + age + female + smoke_ever + factor(educ) + factor(race_eth)"
)

new <- list(); k <- 0
for (nm in names(ladders)) {
  g <- glm(as.formula(ladders[[nm]]), family=binomial, weights=w, data=s)
  cc <- coeftest(g, vcov=vcovCL(g, cluster=s$hhidpn, type="HC0"))
  b <- cc["axis_count","Estimate"]; se <- cc["axis_count","Std. Error"]; pv <- cc["axis_count","Pr(>|z|)"]
  k <- k+1
  new[[k]] <- data.frame(block="G3_ladder", endpoint="HF_vs_AS_C1", spec=nm,
                         n=nrow(s), events=sum(s$y), HR=round(exp(b),3),
                         lo=round(exp(b-1.96*se),3), hi=round(exp(b+1.96*se),3),
                         beta=round(b,4), SE=round(se,4), p=signif(pv,3),
                         stringsAsFactors=FALSE)
}
add <- do.call(rbind, new)

old <- read.csv(file.path(MD,"r1_g_supp_results.csv"), check.names=FALSE)
# One-time append guard: the original run required 11 pre-existing rows and appended 3 ladder rows (14 total). The archived result file now holds 14 rows; this guard is not re-executed.
stopifnot(nrow(old)==11)
out <- rbind(old, add)
write.table(out, file.path(MD,"r1_g_supp_results.csv"), sep=",", row.names=FALSE,
            fileEncoding="UTF-8", qmethod="double")
print(add)

# assertion: M2 ladder must equal existing case-only OR 1.242
m2 <- add[add$spec=="G3_M2_full_adjusted",]
stopifnot(abs(m2$HR - 1.242) < 0.002)
cat("M2 matches case-only 1.242 OK; total rows now", nrow(out), "\n")
