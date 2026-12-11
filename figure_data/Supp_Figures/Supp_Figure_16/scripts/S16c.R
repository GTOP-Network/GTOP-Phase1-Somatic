# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'S16c'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
mae_scaled <- TRUE
if (mae_scaled) source(file.path(PACKAGE, "input/shared/age_gap_figure_mae.R"))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
#!/usr/bin/env Rscript
# No-mito refitted model; original statistic, covariates, robust inference and visual layout retained.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(sandwich)})
arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)[1]
source_dir<-input_dir
source_dir<-input_dir
packaged <- file.path(source_dir,'analysis_donors.csv')
primary <- fread(packaged)
outcome <- if (mae_scaled) "sd_gap_mae" else "sd_gap_rmse"
if (mae_scaled) primary <- add_mae_scaled_outcome(primary)
controls <-
  c("n_tissues", "pred_mae", "median_vaf", "n_snv_per_tissue")
stopifnot(nrow(primary)==63L,uniqueN(primary$donor)==63L,
          all(primary$prediction_source=='new_raw'),
          all(complete.cases(primary[,c('age','age10',outcome,controls),with=FALSE])))
primary[,age_group:=factor(age_group,levels=c('<50','50-59','>=60'))]
formula_orig <- paste(outcome, "~ age10 + n_tissues")
formula_full <- paste(outcome, "~", paste(c("age10", controls), collapse = " + "))
fit_age <- function(formula_str,name) {
 fit <- lm(as.formula(formula_str),data=primary);cov <- vcovHC(fit,type='HC3')
 b <- coef(fit)[['age10']];se <- sqrt(cov['age10','age10']);df <- df.residual(fit)
 list(fit=fit,cov=cov,row=data.table(model=name,formula=formula_str,n_donors=nrow(primary),
      n_covariates=length(coef(fit))-1L,estimate=b,se=se,ci_low=b-qt(.975,df)*se,
      ci_high=b+qt(.975,df)*se,p=2*pt(-abs(b/se),df),df=df))
}
orig <- fit_age(formula_orig,'original_tissue_coverage')
full <- fit_age(formula_full,'fully_adjusted')
audit <- rbind(orig$row,full$row)
reference <- file.path(source_dir,'not_applicable.csv')
if(!mae_scaled && file.exists(reference)) {
 ref <- fread(reference)[model=='tissue_RMSE_scaled']
 stopifnot(abs(ref$estimate-full$row$estimate)<1e-10,abs(ref$p-full$row$p)<1e-10)
}

ages <- seq(min(primary$age),max(primary$age),length.out=100)
grid <- data.frame(age=ages,age10=(ages-55)/10)
for(v in controls)grid[[v]]<-median(primary[[v]])
X <- model.matrix(delete.response(terms(full$fit)),grid)
grid$fit <- drop(X%*%coef(full$fit))
critical <- qt(.975,df.residual(full$fit))
uncertainty <- critical*sqrt(rowSums((X%*%full$cov)*X))
grid$lo <- grid$fit-uncertainty;grid$hi <- grid$fit+uncertainty

# Covariate-adjusted scatter: shift each donor to median covariate values using the fitted model.
# The age coefficient, slope and HC3 inference are unchanged.
beta <- coef(full$fit)
cov_medians <- vapply(controls,function(v)median(primary[[v]]),numeric(1))
adjusted_outcome <- paste0(outcome, "_adjusted")
primary[,(adjusted_outcome):=get(outcome)-
          rowSums(sapply(controls,function(v)beta[[v]]*(primary[[v]]-cov_medians[[v]])))]

colors <- c('<50'='#56B4E9','50-59'='#8F8495','>=60'='#D46A48')
labels <- c('<50'='<=49','50-59'='50–59','>=60'='>=60')
annot_label <- sprintf('P = %.4f', full$row$p)
p <- ggplot(primary,aes(age,.data[[adjusted_outcome]]))+
 geom_point(aes(colour=age_group),size=1.6,alpha=.85)+
 scale_colour_manual(values=colors,breaks=names(colors),labels=labels)+
 scale_y_continuous(expand=expansion(mult=c(.05,.08)))+
 labs(x='Age (years)',y="Adjusted intra-individual SD",
      title='Intra-individual heterogeneity',colour=NULL)+
 theme_classic(base_size=9)+
 theme(plot.title=element_text(face='plain',size=10,colour='black'),
       plot.subtitle=element_text(face='plain',size=8,hjust=0,colour='black',margin=margin(b=4)),
       axis.title=element_text(face='plain',size=9,colour='black'),
       axis.text=element_text(face='plain',size=8,colour='black'),
       axis.line=element_line(linewidth=.35,colour='black'),
       axis.ticks=element_line(linewidth=.35,colour='black'),
       legend.position='bottom',legend.direction='horizontal',legend.title=element_blank(),
       legend.text=element_text(size=8,colour='black'),legend.key.size=grid::unit(8,'pt'),
       legend.box.margin=margin(t=1),plot.margin=margin(6,7,4,6))
points_dir <- out_dir
grDevices::pdf(file.path(points_dir,'S16c.pdf'),width=2.95,height=2.20,useDingbats=FALSE,
               encoding='WinAnsi.enc')
print(p);dev.off()
