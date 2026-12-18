#!/usr/bin/env Rscript
# Visualizacao dos resultados 13b/14 ja existentes. Sem re-ajuste, GLS ou FDR novos.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source('scripts/visualization/00_plot_style.R')
if (!exists('tcc_ggsave', mode='function')) stop('Modulo 00_plot_style.R precisa disponibilizar tcc_ggsave com PNG e PDF')
PRE <- 'results/phase02/transdiagnostic_inference/13_14_preflight.tsv'
if (!file.exists(PRE) || any(fread(PRE)$status!='PASS')) stop('Execute auditoria 13_14_preflight_inference.py primeiro')
BASE <- 'results/deconvolution/Integrated_Comparison'
FIG <- 'results/phase02/transdiagnostic_inference/figures'
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
required <- c('scenario','AD_dataset','method','family','endpoint','status','gls_effect_pp','gls_ci_low_pp','gls_ci_high_pp','fdr_gls','fdr_conjunction','fdr_by_conjunction','p_conjunction','p_gls','corr_HD_PD')
path <- file.path(BASE,'14_joint','14_joint_inference_with_classification.tsv')
J <- fread(path,na.strings=c('NA','','NaN'))
if (!all(required%in%names(J))) stop('14 table has missing columns')
if (nrow(J)!=66L) stop('14 inference unexpectedly incomplete')
C <- fread(file.path(BASE,'14_joint','14_HD_PD_shared_control_covariance.tsv'))
A <- fread(file.path(BASE,'11_adjusted','11_adjusted_pp_HC3.tsv'),na.strings=c('NA','','NaN'))
B <- fread(file.path(BASE,'11b_grouped','11b_grouped_adjusted_pp_HC3.tsv'),na.strings=c('NA','','NaN'))
if (!all(c('dataset','method','cell_type','status','effect','ci_low','ci_high','scale')%in%names(A))) stop('Incomplete 11')
if (!all(c('dataset','method','group_type','status','effect','ci_low','ci_high','scale')%in%names(B))) stop('Incomplete 11b')
TYPES<-c('Ex','In','Ast','Oli','Opc','Mic','End','Per')
GROUPS<-c('Neuronios','Oligodendroglia','Vascular')
METHODS<-c('dtangle','BisqueRNA','MuSiC2')
DS<-c('GSE125583','GSE64810','GSE68719','ROSMAP')
DNAME<-c(GSE125583='AD — GSE125583 (principal)',GSE64810='HD — GSE64810',GSE68719='PD — GSE68719',ROSMAP='AD — ROSMAP (validação)')
CELL_COL<-PLOT_PALETTES$cell
GROUP_COL<-PLOT_PALETTES$cell_group
if (length(CELL_COL)!=8L || length(GROUP_COL)!=3L) stop('Missing central palettes')
THEME <- tcc_theme(14)+theme(
  axis.text=element_text(size=12),axis.title=element_text(size=13),
  plot.title=element_text(size=16,face='bold'),plot.subtitle=element_text(size=12),
  panel.spacing=grid::unit(0.9,'lines'),
  plot.margin=margin(18,24,18,24),
  legend.position='bottom',legend.box='vertical')
manifest<-list()
save_plot<-function(p,name,w=15,h=9){
  path<-file.path(FIG,paste0(name,'.png'))
  tcc_ggsave(path,plot=p,width=w,height=h,units='in',dpi=600,save_pdf=TRUE)
  pdf<-sub('[.]png$','.pdf',path)
  if (!all(file.exists(c(path,pdf))) || any(file.info(c(path,pdf))$size<100)) stop('Missing figure pair ',name)
  manifest[[length(manifest)+1L]] <<- data.table(figure=name,png=path,pdf=pdf,export_dpi=600L)
  cat('PASS FIGURE: ',name,'\n',sep='')
}
conj_label<-function(x) ifelse(!is.na(x) & x<.05,'Conjunção BH < 0,05','Sem conjunção BH')
# Forester plot using same endpoint color, no redundant 8-color legend. A small shape key
# denotes conjunction significance; shape choice never changes GLS error bars.
forest<-function(sc,fam,name,w,h){
  z<-copy(J[scenario==sc & method=='dtangle' & family==fam & status=='PASS_GLS_AND_CONJUNCTION'])
  if (nrow(z)!=(if(fam=='cell')8L else 3L)) stop('Missing primary dtangle endpoint(s) for ',sc,'/',fam)
  lev<-if(fam=='cell')TYPES else GROUPS
  z[,item:=factor(endpoint,levels=rev(lev))]
  z[,sig:=factor(conj_label(fdr_conjunction),levels=c('Sem conjunção BH','Conjunção BH < 0,05'))]
  colors<-if(fam=='cell')CELL_COL else GROUP_COL
  scenario<-if(sc=='principal')'AD principal: GSE125583' else 'AD validação: ROSMAP'
  p<-ggplot(z,aes(x=gls_effect_pp,y=item,color=endpoint))+
    geom_vline(xintercept=0,linetype='dashed',color='#7A7A7A',linewidth=.4)+
    geom_segment(aes(x=gls_ci_low_pp,xend=gls_ci_high_pp,yend=item),linewidth=.8)+
    geom_point(aes(shape=sig),size=3.2,stroke=.85)+
    scale_color_manual(values=colors)+
    scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
    scale_shape_manual(values=c('Sem conjunção BH'=1,'Conjunção BH < 0,05'=16),drop=FALSE)+
    labs(title=paste('Efeito conjunto AD–HD–PD |',scenario),
      subtitle='GLS de efeito comum (IC 95%) com dependência HD–PD. A conjunção direcional BH é um teste distinto.',
      x='Efeito médio GLS (pontos percentuais de RNA relativo)',
      y=if(fam=='cell')'Tipo celular' else 'Agrupamento celular',shape='Teste de conjunção')+
    guides(color='none')+THEME
  save_plot(p,name,w,h)
}
forest('principal','cell','14_01_primary_dtangle_cell_GLS',15.5,8.5)
forest('principal','cell_group','14_02_primary_dtangle_group_GLS',15.5,7)
forest('validacao','cell','14_03_ROSMAP_dtangle_cell_GLS',15.5,8.5)
forest('validacao','cell_group','14_04_ROSMAP_dtangle_group_GLS',15.5,7)
# Across algorithms: emphasize separate GLS average and conjunction test.
z<-copy(J[scenario=='principal' & status=='PASS_GLS_AND_CONJUNCTION'])
z[,endpoint_label:=factor(endpoint,levels=rev(c(TYPES,GROUPS)))]
z[,method:=factor(method,levels=METHODS)]
p<-ggplot(z,aes(x=gls_effect_pp,y=endpoint_label,color=method))+
  geom_vline(xintercept=0,linetype='dashed',color='grey60')+
  geom_segment(aes(x=gls_ci_low_pp,xend=gls_ci_high_pp,yend=endpoint_label),
    position=position_dodge(width=.6),linewidth=.65)+
  geom_point(position=position_dodge(width=.6),size=2.1)+
  facet_grid(family~method,scales='free_y',space='free_y',
    labeller=labeller(family=c(cell='Tipos celulares',cell_group='Agrupamentos celulares')))+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  scale_color_manual(values=PLOT_PALETTES$method)+
  labs(title='Inferência GLS por método — coortes principais',
    subtitle='Estimativas médias com covariância HD–PD. Não implicam efeito na mesma direção nas três doenças.',
    x='Efeito GLS médio (pontos percentuais)',y='Tipo/agrupamento celular',color='Método')+
  guides(color='none')+THEME+theme(strip.text=element_text(size=11))
save_plot(p,'14_05_primary_all_methods_GLS',20,13)
# Conjunction BH/BY distinctions; values are adjusted q, not raw p.
z<-copy(J[status=='PASS_GLS_AND_CONJUNCTION' & method=='dtangle'])
z[,scenario_label:=factor(scenario,levels=c('principal','validacao'),labels=c('GSE125583 principal','ROSMAP validação'))]
z[,endpoint_label:=factor(endpoint,levels=rev(c(TYPES,GROUPS)))]
u<-melt(z,id.vars=c('scenario_label','endpoint_label','family'),measure.vars=c('fdr_conjunction','fdr_by_conjunction'),
  variable.name='correction',value.name='q')
u[,correction:=factor(correction,levels=c('fdr_conjunction','fdr_by_conjunction'),labels=c('BH','BY'))]
u[,neglog10q:=-log10(pmax(q,1e-16))]
p<-ggplot(u,aes(x=neglog10q,y=endpoint_label,shape=correction))+
  geom_vline(xintercept=-log10(.05),linetype='dashed',color='#B91C1C')+
  geom_point(size=2.9,position=position_identity())+
  facet_grid(family~scenario_label,scales='free_y',space='free_y',
    labeller=labeller(family=c(cell='Tipos celulares',cell_group='Agrupamentos celulares')))+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  scale_shape_manual(values=c(BH=16,BY=1))+
  labs(title='Conjunção direcional nas três doenças — dtangle',
    subtitle='BH e BY por família de testes. Linha indica FDR = 0,05, não o valor de p do GLS.',
    x='−log10(FDR do teste de conjunção)',y='Tipo/agrupamento celular',shape='Correção')+
  THEME
save_plot(p,'14_06_directional_conjunction_BH_BY',17,12)
# Correlation HD / PD from shared controls; nothing recomputed.
cz<-copy(C[scenario=='principal' & method=='dtangle'])
if (nrow(cz)!=11L) stop('Expected 11 covariance entries dtangle principal')
cz[,endpoint_label:=factor(endpoint,levels=rev(c(TYPES,GROUPS)))]
p<-ggplot(cz,aes(x=correlation_HD_PD,y=endpoint_label))+
  geom_vline(xintercept=0,linetype='dashed',color='grey55')+
  geom_segment(aes(x=0,xend=correlation_HD_PD,yend=endpoint_label),color='#5F6470',linewidth=.75)+
  geom_point(color='#264653',size=3)+
  facet_grid(family~.,scales='free_y',space='free_y',
    labeller=labeller(family=c(cell='Tipos celulares',cell_group='Agrupamentos celulares')))+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  labs(title='Dependência HD–PD induzida por controles compartilhados',
    subtitle='Correlação entre componentes HC3 dos efeitos (44 controles compartilhados).',
    x='Correlação dos efeitos estimados HD–PD',y='Tipo/agrupamento celular')+THEME
save_plot(p,'14_07_shared_control_correlation',14,9)
# AD scenario sensitivity (same HD/PD), only comparable within same endpoint.
z<-copy(J[method=='dtangle' & status=='PASS_GLS_AND_CONJUNCTION'])
q<-dcast(z,family+endpoint~scenario,value.var='gls_effect_pp')
if (nrow(q)!=11L || anyNA(q$principal) || anyNA(q$validacao))stop('Missing paired scenarios')
q[,difference:=validacao-principal]
q[,endpoint_label:=factor(endpoint,levels=rev(c(TYPES,GROUPS)))]
p<-ggplot(q,aes(x=difference,y=endpoint_label))+
  geom_vline(xintercept=0,linetype='dashed',color='grey60')+
  geom_segment(aes(x=0,xend=difference,yend=endpoint_label),color='#777777',linewidth=.7)+
  geom_point(size=3,color='#7B2CBF')+
  facet_grid(family~.,scales='free_y',space='free_y',
    labeller=labeller(family=c(cell='Tipos celulares',cell_group='Agrupamentos celulares')))+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  labs(title='Sensibilidade à troca da coorte de Alzheimer — dtangle',
    subtitle='Diferença descritiva entre GLS com ROSMAP e com GSE125583. Não é teste formal entre cenários.',
    x='GLS com ROSMAP − GLS com GSE125583 (pontos percentuais)',
    y='Tipo/agrupamento celular')+THEME
save_plot(p,'14_08_ad_scenario_shift',15,9)
# Descriptive adjusted coorts, not joint inference. Source 11/11b frozen.
for(kind in c('cell','cell_group')){
  h<-if(kind=='cell')copy(A[scale=='percentage' & method=='dtangle' & status=='PASS']) else copy(B[scale=='percentage' & method=='dtangle' & status=='PASS'])
  if(!nrow(h))stop('No adjusted data for ',kind)
  key<-if(kind=='cell')'cell_type' else 'group_type'
  h[,endpoint:=get(key)]
  h[,item:=factor(endpoint,levels=rev(if(kind=='cell')TYPES else GROUPS))]
  h[,cohort:=factor(DNAME[dataset],levels=unname(DNAME[DS]))]
  if(anyNA(h$cohort) || anyNA(h$item))stop('Unexpected dataset or endpoint')
  pal<-if(kind=='cell')CELL_COL else GROUP_COL
  p<-ggplot(h,aes(x=effect,y=item,color=endpoint))+
    geom_vline(xintercept=0,linetype='dashed',color='grey60')+
    geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.7)+
    geom_point(size=2.7)+facet_wrap(~cohort,ncol=2,scales='free_x')+
    scale_color_manual(values=pal)+
    scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
    labs(title=if(kind=='cell')'Efeitos ajustados por coorte — tipos celulares' else 'Efeitos ajustados por coorte — agrupamentos',
      subtitle='Resultados 11/11b: estimativas individuais HC3. Não equivalem a GLS ou teste de conjunção.',
      x='Efeito caso − controle (pontos percentuais)',y='Tipo/agrupamento celular')+
    guides(color='none')+THEME
  save_plot(p,paste0(if(kind=='cell')'13b_01_adjusted_cohorts_cells' else '13b_02_adjusted_cohorts_groups'),17,10)
}
MAN<-rbindlist(manifest)
if(nrow(MAN)!=10L)stop('Expected 10 figure pairs; produced ',nrow(MAN))
fwrite(MAN,file.path(FIG,'13_14_figure_manifest.tsv'),sep='\t')
cat('PASS: ',nrow(MAN),' PNG/PDF pairs; historical outputs untouched.\n',sep='')
