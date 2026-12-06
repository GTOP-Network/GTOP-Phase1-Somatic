# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(code_file));KEY<-'02_Fig4c'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'validation_results')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
model <- input_dir
out <- out_dir
d <- fread(file.path(model,'clock_feature_matrix_updated_clr.csv'))
d[,donor:=sub('-[^-]+$','',sample)]
f <- fread(file.path(model,'tissue_feature_contributions_foldaggregated.csv'))
f[,direction:=fifelse(enet_coef_mean>0,'Positive coefficient','Negative coefficient')]
f <- f[enet_coef_mean!=0]
stopifnot(!anyDuplicated(f[,.(tissue,feature)]))
order_t <- fread(file.path(model,'donor_level_model_summary.csv'))$tissue
long <- rbindlist(lapply(order_t,function(ti) {
 features <- f[tissue==ti,feature]
 x <- copy(d[tissue==ti]);x[,(features):=lapply(.SD,as.numeric),.SDcols=features]
 dt <- melt(x,id.vars=c('tissue','donor','age'),measure.vars=features,variable.name='feature',value.name='value',variable.factor=FALSE)
 dt <- dt[,.(age=first(age),value=mean(value)),by=.(tissue,donor,feature)]
 dt[,z:=if(sd(value)>0) (value-mean(value))/sd(value) else 0,by=.(tissue,feature)]
 dt
}))
long <- merge(long,f[,.(tissue,feature,direction,enet_coef_mean,enet_sign_consistency)],by=c('tissue','feature'))
long[,age_group:=cut(age,c(-Inf,45,64,Inf),labels=c('<=45','46-64','>=65'),right=TRUE)]
score <- long[,.(age=first(age),age_group=first(age_group),score=mean(z),n_features=.N),by=.(tissue,donor,direction)]
summary <- score[,.(mean_z=mean(score),se=if(.N>1) sd(score)/sqrt(.N) else NA_real_,n_donor=.N,n_features=first(n_features)),by=.(tissue,direction,age_group)]
summary[,tissue:=factor(tissue,levels=order_t)]
summary[,direction:=factor(direction,levels=c('Positive coefficient','Negative coefficient'))]
fwrite(f[,.(tissue,feature,enet_coef_mean,direction,enet_sign_consistency)],file.path(result_dir, 'selected_features_coefficient_direction.csv'))
fwrite(score,file.path(result_dir, 'direction_feature_donor_scores.csv'))
fwrite(summary,file.path(result_dir, 'direction_feature_age_group_summary.csv'))
counts <- unique(score[,.(tissue,donor,age_group)])[,.(n_donor=.N),by=.(tissue,age_group)]
fwrite(counts,file.path(result_dir, 'age_group_donor_counts_45_64.csv'))
dodge <- position_dodge(width=.6)
p <- ggplot(summary,aes(tissue,mean_z,colour=age_group,group=age_group))+
 geom_errorbar(aes(ymin=mean_z-se,ymax=mean_z+se),position=dodge,width=.15,linewidth=.4,na.rm=TRUE)+
 geom_point(position=dodge,size=2)+
 facet_wrap(~direction,ncol=1,labeller=labeller(direction=setNames(
   sprintf('%s (n = %d selections)',c('Positive coefficient','Negative coefficient'),
     c(sum(f$enet_coef_mean>0),sum(f$enet_coef_mean<0))),
   c('Positive coefficient','Negative coefficient'))))+
 scale_x_discrete(labels=function(x)tissue_abbreviate(gsub('_',' ',x)))+
 scale_colour_manual(values=c('<=45'='#50A2A7','46-64'='#E9B44C','>=65'='#9B2915'),
   labels=c('≤45','46–64','≥65'),name='Age group (years)')+
 labs(x=NULL,y='Mean feature z-score',caption=NULL)+
 theme_bw(base_size=9)+theme(panel.grid=element_blank(),strip.background=element_rect(fill='white'),
   plot.background=element_rect(fill='white',colour=NA),panel.background=element_rect(fill='white'),
   strip.text=element_text(face='plain',size=10),axis.text=element_text(colour='black'),
   axis.text.x=element_text(angle=30,hjust=1,size=10),
   axis.text.y=element_text(size=10,colour='black'),
   axis.title=element_text(face='plain',colour='black'),
   axis.title.y=element_text(size=10,face='plain',colour='black'),
   legend.position='top',legend.text=element_text(size=10),legend.title=element_text(face='plain',size=10),
   plot.caption=element_text(size=6.5,hjust=0))
# Use portable ASCII age labels on the ordinary PDF device.
p <- p+scale_colour_manual(values=c('<=45'='#50A2A7','46-64'='#E9B44C','>=65'='#9B2915'),
 name='Age group (years)')
grDevices::pdf(file.path(out,'02_Fig4c.pdf'),width=5.6,height=2.8,bg='white')
print(p);dev.off()
jsonlite::write_json(list(age_groups=c('<=45','46-64','>=65'),classification='sign of mean LODO Elastic Net coefficient',
  aggregation='sample means within donor-tissue, then within-tissue feature z-scores; unweighted donor mean within sign class',
  display='group mean and standard error across donors',features=nrow(f),zero_coefficients=0,
  unstable_sign_features=sum(f$enet_sign_consistency<0.8),all_features_retained=TRUE),file.path(result_dir, 'direction_analysis_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(counts)
