# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(code_file));KEY<-'11_Sul25c'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-file.path(PACKAGE);result_dir<-file.path(PACKAGE,'validation_results')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
#!/usr/bin/env Rscript
# No-mito refitted model; original statistic, covariates, robust inference and visual layout retained.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(sandwich)})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)[1]
source_dir<-input_dir
source_dir<-input_dir
packaged <- file.path(source_dir,'analysis_donors.csv')
primary <- fread(packaged)
controls <- c('n_tissues','pred_mae','median_vaf','n_snv_per_tissue')
stopifnot(nrow(primary)==63L,uniqueN(primary$donor)==63L,
          all(primary$prediction_source=='new_raw'),
          all(complete.cases(primary[,c('age','age10','sd_gap_rmse',controls),with=FALSE])))
primary[,age_group:=factor(age_group,levels=c('<50','50-59','>=60'))]
formula_orig <- 'sd_gap_rmse ~ age10 + n_tissues'
formula_full <- 'sd_gap_rmse ~ age10 + n_tissues + pred_mae + median_vaf + n_snv_per_tissue'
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
if(file.exists(reference)) {
 ref <- fread(reference)[model=='tissue_RMSE_scaled']
 stopifnot(abs(ref$estimate-full$row$estimate)<1e-10,abs(ref$p-full$row$p)<1e-10)
}
fwrite(audit,file.path(result_dir,'new_model_adjustment_models.csv'))
ages <- seq(min(primary$age),max(primary$age),length.out=100)
grid <- data.frame(age=ages,age10=(ages-55)/10)
for(v in controls)grid[[v]]<-median(primary[[v]])
X <- model.matrix(delete.response(terms(full$fit)),grid)
grid$fit <- drop(X%*%coef(full$fit))
critical <- qt(.975,df.residual(full$fit))
uncertainty <- critical*sqrt(rowSums((X%*%full$cov)*X))
grid$lo <- grid$fit-uncertainty;grid$hi <- grid$fit+uncertainty
fwrite(as.data.table(grid),file.path(result_dir,'panel_c_regression_lines.csv'))
# Covariate-adjusted scatter: shift each donor to median covariate values using the fitted model.
# The age coefficient, slope and HC3 inference are unchanged.
beta <- coef(full$fit)
cov_medians <- vapply(controls,function(v)median(primary[[v]]),numeric(1))
primary[,sd_gap_rmse_adjusted:=sd_gap_rmse-
          rowSums(sapply(controls,function(v)beta[[v]]*(primary[[v]]-cov_medians[[v]])))]
fwrite(primary,file.path(result_dir,'plotted_donor_metrics.csv'))
colors <- c('<50'='#56B4E9','50-59'='#8F8495','>=60'='#D46A48')
labels <- c('<50'='<50 years','50-59'='50-59 years','>=60'='60+ years')
annot_label <- sprintf('P = %.4f', full$row$p)
p <- ggplot(primary,aes(age,sd_gap_rmse_adjusted))+
 geom_ribbon(data=grid,aes(x=age,ymin=lo,ymax=hi),inherit.aes=FALSE,
             fill='grey60',alpha=.25,colour=NA)+
 geom_line(data=grid,aes(age,fit),inherit.aes=FALSE,linewidth=.6,colour='black')+
 geom_point(aes(colour=age_group),size=1.6,alpha=.85)+
 scale_colour_manual(values=colors,breaks=names(colors),labels=labels)+
 scale_y_continuous(expand=expansion(mult=c(.05,.08)))+
 labs(x='Age (years)',y='Adjusted intra-individual SD',
      title='Intra-individual heterogeneity',subtitle=annot_label,colour=NULL)+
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
grDevices::pdf(file.path(out_dir,'Supp_Figure_25c.pdf'),width=2.95,height=2.20,useDingbats=FALSE)
print(p);dev.off()
caption <- sprintf(paste0('Figure S4a | No-mito refitted model. Intra-individual heterogeneity of RMSE-standardized age gaps. ',
 'For each tissue, donor-LODO RMSE is calculated from predicted minus true age across available donors. ',
 'Sample LOWESS age-gap residuals are averaged within donor/tissue, divided by that tissue RMSE, ',
 'then summarized as the sample SD across tissues per donor, with no further tissue z standardization. ',
 'The y-axis is the adjusted intra-individual SD (LOWESS-detrended age gaps divided by tissue RMSE); ',
 'scatter values are shifted to median covariate values using the fitted model; ',
 'the black line and grey band are the fitted mean and its 95%% HC3 confidence interval at median covariates. ',
 'All 63 donors with at least two tissues contribute. Model: %s. Sex is not included. ',
 'The age slope per decade is %.6f (HC3 95%% CI %.6f to %.6f, two-sided P = %.4f). ',
 'Estimated RMSE scales are treated as fixed; RMSE includes prediction error and biological variation. ',
 'This was selected after exploratory sensitivity analyses and is not an independent confirmatory test.'),
 formula_full,full$row$estimate,full$row$ci_low,full$row$ci_high,full$row$p)
writeLines(caption,file.path(out_dir,'FigS4a_caption.md'))
writeLines(caption,file.path(input_dir,'README.md'))
cat(annot_label,'\n')
