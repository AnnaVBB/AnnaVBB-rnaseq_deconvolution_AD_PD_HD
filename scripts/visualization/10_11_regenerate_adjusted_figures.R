#!/usr/bin/env Rscript
# FASE 02 | BLOCO 10-11b | VISUALIZACAO DE RESULTADOS JA AJUSTADOS
# NAO executa regressao, NAO recalcula FDR, NAO modifica TSVs historicos.
# Fonte cientifica: resultados originais 11/11b validados antes da renderizacao.
# 11: estimativas HC3 em pontos percentuais; CLR apresentado separadamente.
# 11b: modelos reajustados para grupos (nao soma de efeitos/p-valores).
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source('scripts/visualization/00_plot_style.R')
if (!exists('tcc_ggsave', mode='function'))
  stop('00_plot_style.R precisa disponibilizar tcc_ggsave (PNG+PDF).')
if (is.null(PLOT_PALETTES$cell) || is.null(PLOT_PALETTES$method) ||
    is.null(PLOT_PALETTES$cell_group)) stop('Paletas centrais incompletas')

BASE <- 'results/deconvolution/Integrated_Comparison'
OUT <- 'results/phase02/adjusted_models'
FIG <- file.path(OUT, 'figures')
dir.create(FIG, recursive=TRUE, showWarnings=FALSE)
CHECK <- file.path(OUT, '10_11_preflight.tsv')
if (!file.exists(CHECK)) stop('Primeiro execute a auditoria 10_11_preflight_adjusted.py')
QC <- fread(CHECK)
if (!nrow(QC) || !all(QC$status=='PASS')) stop('Auditoria 10-11 possui falhas; nao renderizar')

DS <- c('GSE125583','GSE64810','GSE68719','ROSMAP')
PRIMARY <- DS[1:3]
TYPES <- c('Ex','In','Ast','Oli','Opc','Mic','End','Per')
GROUPS <- c('Neuronios','Oligodendroglia','Vascular')
METHODS <- c('dtangle','BisqueRNA','MuSiC2')
LABELS <- c(GSE125583='AD — GSE125583 (principal)',
            GSE64810='HD — GSE64810',
            GSE68719='PD — GSE68719',
            ROSMAP='AD — ROSMAP (validação)')
DISEASE_COLORS <- c(Control='#64748B', AD='#7B2CBF', PD='#E75480', HD='#277DA1')
THEME <- tcc_theme(14)+theme(
  axis.text=element_text(size=12),
  strip.text=element_text(size=12,face='bold'),
  legend.position='bottom',
  panel.spacing=grid::unit(.8,'lines'),
  plot.margin=margin(16,20,16,20))

read_hist <- function(rel,fields) {
  p <- file.path(BASE,rel)
  if (!file.exists(p)) stop('Tabela historica obrigatoria ausente: ',p)
  x <- fread(p,na.strings=c('NA','NaN',''))
  absent <- setdiff(fields,names(x))
  if (length(absent))stop('Colunas ausentes em ',p,': ',paste(absent,collapse=', '))
  if (!nrow(x))stop('Tabela vazia: ',p)
  x
}
A <- read_hist('11_adjusted/11_adjusted_pp_HC3.tsv',
               c('dataset','method','cell_type','scale','status','effect','ci_low','ci_high',
                 'n_used','n_control','n_case'))
B <- read_hist('11b_grouped/11b_grouped_adjusted_pp_HC3.tsv',
               c('dataset','method','group_type','scale','status','effect','ci_low','ci_high'))
AC <- read_hist('11_adjusted/11_clr_sensitivity.tsv',
                c('dataset','method','cell_type','scale','status','effect','ci_low','ci_high'))
BC <- read_hist('11b_grouped/11b_grouped_clr_sensitivity.tsv',
                c('dataset','method','group_type','scale','status','effect','ci_low','ci_high'))
A <- A[scale=='percentage']; B <- B[scale=='percentage']
if (nrow(A)!=96L || nrow(B)!=36L) stop('Tabelas cientificas 11/11b incompletas')

fmt <- function(x, type) {
  d <- copy(x)
  d[, cohort := factor(LABELS[as.character(dataset)], levels=unname(LABELS[DS]))]
  if (anyNA(d$cohort)) stop('Coorte inesperada')
  if(type=='cell') {
    d[, item:=factor(as.character(cell_type),levels=rev(TYPES))]
  } else {
    d[, item:=factor(as.character(group_type),levels=rev(GROUPS))]
  }
  d[,method:=factor(as.character(method),levels=METHODS)]
  if(anyNA(d$item) || anyNA(d$method)) stop('Tipos ou metodos inesperados')
  d
}

manifest <- list()
save_plot <- function(p, stem, width=15, height=9) {
  if (!inherits(p,'ggplot')) stop('Tentativa de salvar objeto nao ggplot: ',stem)
  dest <- file.path(FIG,paste0(stem,'.png'))
  tcc_ggsave(dest,plot=p,width=width,height=height,units='in',dpi=600,save_pdf=TRUE)
  pdf <- sub('[.]png$','.pdf',dest)
  if (!file.exists(dest) || !file.exists(pdf) || any(file.info(c(dest,pdf))$size<100))
    stop('PNG/PDF faltante ou vazio: ',stem)
  manifest[[length(manifest)+1L]] <<- data.table(figure=stem,png=dest,pdf=pdf,export_dpi=600L)
  cat('PASS FIGURE: ',stem,'\n',sep='')
}

add_foreground <- function(p, kind) {
  colors <- if(kind=='cell') PLOT_PALETTES$cell else PLOT_PALETTES$cell_group
  p+scale_color_manual(values=colors,drop=FALSE)+
    scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+THEME
}

forest <- function(x, kind, title, subtitle, facets=2L, xlab='Diferença ajustada (pontos percentuais)') {
  if (!nrow(x)) stop('Sem estimativas PASS para figura: ',title)
  z <- fmt(x,kind)
  z <- z[status=='PASS' & is.finite(effect) & is.finite(ci_low) & is.finite(ci_high)]
  if (!nrow(z)) stop('Sem estimativas validas: ',title)
  original_col <- if(kind=='cell') 'cell_type' else 'group_type'
  p <- ggplot(z,aes(x=effect,y=item,color=.data[[original_col]]))+
    geom_vline(xintercept=0,linetype='dashed',color='#6B7280',linewidth=.4)+
    geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.8)+
    geom_point(size=2.8)+
    facet_wrap(~cohort,ncol=facets,scales='free_x')+
    labs(title=title,subtitle=subtitle,x=xlab,y=if(kind=='cell')'Tipo celular' else 'Agrupamento celular')+
    guides(color='none')
  add_foreground(p,kind)
}

# 10: descritivo de tamanhos por coorte; nao sao modelos nem testes.
ns <- unique(A[,.(dataset,n_used,n_control,n_case)])
if (nrow(ns)!=4L) stop('Inconsistencia em tamanhos amostrais das tabelas 11')
ns[,disease:=fifelse(dataset%in%c('ROSMAP','GSE125583'),'AD',
                     fifelse(dataset=='GSE64810','HD','PD'))]
long <- melt(ns,id.vars=c('dataset','disease'),measure.vars=c('n_control','n_case'),
             variable.name='case_status',value.name='n')
long[,group_color:=fifelse(case_status=='n_control','Control',disease)]
long[,sample_label:=factor(LABELS[dataset],levels=unname(LABELS[DS]))]
p <- ggplot(long,aes(x=sample_label,y=n,fill=group_color,group=case_status))+
  geom_col(position=position_dodge(width=.75),width=.63,color='#343434',linewidth=.22)+
  geom_text(aes(label=n),position=position_dodge(width=.75),vjust=-.4,size=4.3)+
  scale_fill_manual(values=DISEASE_COLORS,drop=FALSE,labels=function(x) ifelse(x=='Control','Controle',x))+
  scale_y_continuous(expand=expansion(mult=c(0,.13)))+
  labs(title='Amostras utilizadas nos modelos ajustados',
       subtitle='GSE125583: 288 amostras nos modelos. ROSMAP: coorte de validação.',
       x='Coorte',y='Número de amostras',fill='Grupo')+
  THEME+theme(axis.text.x=element_text(angle=20,hjust=1))
save_plot(p,'10_01_adjusted_sample_sizes',15.5,7.5)

# 11: OLS HC3 em pp, excluindo status de tipos colapsados.
Apass <- A[status=='PASS']
p <- forest(Apass[method=='dtangle' & dataset%in%PRIMARY], 'cell',
  'dtangle (08e) — tipos celulares nas coortes principais',
  'OLS ajustado com EP HC3 e IC de 95%. Frações relativas de RNA, não contagem absoluta de células.',3L)
save_plot(p,'11_01_dtangle_primary',18,8.5)
p <- forest(Apass[method=='dtangle' & dataset%in%c('GSE125583','ROSMAP')], 'cell',
  'Alzheimer — coorte principal e validação',
  'GSE125583 (giro fusiforme) e ROSMAP (DLPFC): regiões/coortes distintas.',2L)
save_plot(p,'11_02_dtangle_ad_validation',16,8.5)

z <- fmt(Apass,'cell')
z[,panel:=factor(paste(as.character(method),as.character(cohort),sep=' | '),
   levels=as.vector(outer(METHODS,unname(LABELS[DS]),paste,sep=' | ')))]
p <- ggplot(z,aes(x=effect,y=item,color=cell_type))+
  geom_vline(xintercept=0,linetype='dashed',color='#6B7280')+
  geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.65)+
  geom_point(size=1.9)+
  facet_wrap(~panel,ncol=4,scales='free_x')+
  scale_color_manual(values=PLOT_PALETTES$cell)+
  labs(title='Efeitos ajustados por algoritmo, coorte e tipo celular',
       subtitle='Estimativas e IC de 95% com HC3. Tipos colapsados não são mostrados como efeitos válidos.',
       x='Casos − controles (pontos percentuais)',y='Tipo celular')+
  guides(color='none')+THEME
save_plot(p,'11_03_all_methods_adjusted',21,14)

# CLR: exibir COEFICIENTES CLR (nao pp), painéis por pseudocontagem.
zc <- fmt(AC[method=='dtangle' & dataset%in%PRIMARY & status=='PASS'],'cell')
if (!nrow(zc)) stop('Sem CLR valido para dtangle')
p <- ggplot(zc,aes(x=effect,y=item,color=cell_type))+
  geom_vline(xintercept=0,linetype='dashed',color='#6B7280')+
  geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.7)+
  geom_point(size=2.2)+
  facet_grid(scale~cohort,scales='free_x',
    labeller=labeller(scale=c('clr_1e-4'='CLR (10⁻⁴)','clr_1e-5'='CLR (10⁻⁵)')))+
  scale_color_manual(values=PLOT_PALETTES$cell)+
  labs(title='Sensibilidade CLR do dtangle — tipos celulares',
       subtitle='Coeficientes em escala logarítmica de razões, não em pontos percentuais. Pseudocontagens avaliadas separadamente.',
       x='Coeficiente ajustado CLR (logaritmo de razões)',y='Tipo celular')+
  guides(color='none')+THEME
save_plot(p,'11_04_dtangle_clr_sensitivity',19,11.5)

# 11b: cinco compartimentos usados no CLR; 3 agregados em pp.
Bpass <- B[status=='PASS']
p <- forest(Bpass[method=='dtangle' & dataset%in%PRIMARY], 'group',
            'dtangle (08e) — agrupamentos celulares, coortes principais',
            'Grupos reajustados diretamente: Ex+In, Oli+Opc e End+Per (EP HC3 e IC de 95%).',3L)
save_plot(p,'11b_01_grouped_dtangle_primary',18,7.2)
p <- forest(Bpass[method=='dtangle' & dataset%in%c('GSE125583','ROSMAP')], 'group',
            'Alzheimer — agrupamentos celulares: principal versus validação',
            'Coortes e regiões distintas. Avaliar consistência, não apenas significância.',2L)
save_plot(p,'11b_02_grouped_ad_validation',16,7.2)

z <- fmt(Bpass,'group')
z[,panel:=factor(paste(as.character(method),as.character(cohort),sep=' | '),
   levels=as.vector(outer(METHODS,unname(LABELS[DS]),paste,sep=' | ')))]
p <- ggplot(z,aes(x=effect,y=item,color=group_type))+
  geom_vline(xintercept=0,linetype='dashed',color='#6B7280')+
  geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.7)+
  geom_point(size=2.3)+
  facet_wrap(~panel,ncol=4,scales='free_x')+
  scale_color_manual(values=PLOT_PALETTES$cell_group)+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  labs(title='Agrupamentos celulares — modelos ajustados por método',
       subtitle='Agrupamentos somados por amostra e modelos reajustados. Não somar p-valores ou efeitos individuais.',
       x='Casos − controles (pontos percentuais)',y='Agrupamento')+
  guides(color='none')+THEME
save_plot(p,'11b_03_grouped_all_methods',21,13)

z <- fmt(BC[method=='dtangle' & dataset%in%PRIMARY & status=='PASS'],'group')
if (!nrow(z)) stop('Sem CLR agrupado valido')
p <- ggplot(z,aes(x=effect,y=item,color=group_type))+
  geom_vline(xintercept=0,linetype='dashed',color='#6B7280')+
  geom_segment(aes(x=ci_low,xend=ci_high,yend=item),linewidth=.8)+
  geom_point(size=2.4)+
  facet_grid(scale~cohort,scales='free_x',
    labeller=labeller(scale=c('clr_1e-4'='CLR (10⁻⁴)','clr_1e-5'='CLR (10⁻⁵)')))+
  scale_color_manual(values=PLOT_PALETTES$cell_group)+
  scale_y_discrete(labels=function(x) ifelse(x=='Neuronios','Neurônios',x))+
  labs(title='Sensibilidade CLR — agrupamentos celulares (dtangle)',
       subtitle='Coeficientes CLR em escala logarítmica de razões, não em pontos percentuais. Cinco compartimentos, incluindo Ast e Mic.',
       x='Coeficiente ajustado CLR (logaritmo de razões)',y='Agrupamento')+
  guides(color='none')+THEME
save_plot(p,'11b_04_grouped_clr_sensitivity',18,10)

M <- rbindlist(manifest)
if (nrow(M)!=9L || anyDuplicated(M$figure)) stop('Manifest deve conter 9 figuras distintas')
fwrite(M,file.path(FIG,'10_11_figure_manifest.tsv'),sep='\t',quote=FALSE)
cat('PASS: 9 figuras geradas, PNG 600 dpi e PDF. Numeros cientificos historicos inalterados.\n')
