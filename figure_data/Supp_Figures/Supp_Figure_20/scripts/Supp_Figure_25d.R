# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(code_file));KEY<-'12_Sul25d'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-file.path(PACKAGE);result_dir<-file.path(PACKAGE,'validation_results')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
set.seed(20261103)
suppressPackageStartupMessages({library(data.table);library(ggplot2)})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
set.seed(20261103)

d <- fread(file.path(input_dir, 'rolling_input.csv'))
stopifnot(nrow(d)==63L,uniqueN(d$donor)==63L,all(is.finite(d$sd_gap_rmse)))
fit <- lm(sd_gap_rmse ~ age10 + n_tissues + pred_mae + median_vaf + n_snv_per_tissue,data=d)
d[,adjusted_residual:=resid(fit)]
fwrite(d,file.path(result_dir,'rolling_15_adjusted_residuals.csv'))

ci <- function(x,B=3000L){s <- replicate(B,sd(sample(x,length(x),replace=TRUE)));as.numeric(quantile(s,c(.025,.975)))}
setorder(d,age,donor_order)
k <- 15L
roll <- rbindlist(lapply(seq_len(nrow(d)-k+1L),function(i){
  z <- d[i:(i+k-1L)];ci_x <- ci(z$adjusted_residual)
  data.table(window=i,age_center=mean(z$age),age_min=min(z$age),age_max=max(z$age),
             n=.N,adjusted_sd=sd(z$adjusted_residual),ci_low=ci_x[1],ci_high=ci_x[2])
}))
stopifnot(nrow(roll)==49L,all(roll$n==15L),all(diff(roll$age_center)>=0))
fwrite(roll,file.path(result_dir,'rolling_15_donors.csv'))

p <- ggplot(roll,aes(age_center,adjusted_sd)) +
  geom_ribbon(aes(ymin=ci_low,ymax=ci_high),fill='#A9BBC0',alpha=.4) +
  geom_line(colour='#1B2F33',linewidth=.8) +
  scale_x_continuous(breaks=c(45,50,55,60,65),limits=c(43,67),expand=expansion(mult=c(.01,.01))) +
  scale_y_continuous(limits=c(0,max(roll$ci_high)*1.04),expand=expansion(mult=c(0,0))) +
  labs(x='Window mean age (years)',y='Adjusted inter-individual SD',title='Donor sliding window') +
  theme_classic(base_size=10) +
  theme(plot.title=element_text(face='plain',size=10.5),
        axis.text=element_text(colour='black',size=9.5),
        axis.title=element_text(colour='black',face='plain',size=10),
        plot.margin=margin(7,9,7,7))
grDevices::pdf(file.path(out_dir,'Supp_Figure_25d.pdf'),width=3.15,height=2.25,useDingbats=FALSE)
print(p)
dev.off()

caption <- paste0('Figure S4b | 15-donor moving-window inter-individual SD. ',
 'The outcome is each donor\'s across-tissue sample SD of RMSE-standardized age gaps (sd_gap_rmse); ',
 'adjusted residuals are from sd_gap_rmse ~ age10 + n_tissues + pred_mae + median_vaf + n_snv_per_tissue. ',
 'Donors are ordered by age; each point is the SD of adjusted residuals in a block of 15 consecutive donors ',
 '(49 overlapping windows), plotted at the window mean age. Ribbons are pointwise 95% bootstrap percentile ',
 'intervals from 3,000 within-window donor resamples (seed 20261103); they do not account for overlapping ',
 'windows or estimation of the clock, LOWESS, tissue RMSE and nuisance coefficients and are not a test for a peak. ',
 'Window mean ages span 44.7-65.6 years; the underlying 63 donors span 31-71 years. ',
 'This is an exploratory descriptive visualization, not a confirmatory test.')
writeLines(caption,file.path(out_dir,'FigS4d_caption.md'))
cat('wrote',file.path(out_dir,'Supp_Figure_25d.pdf'),'\n')
