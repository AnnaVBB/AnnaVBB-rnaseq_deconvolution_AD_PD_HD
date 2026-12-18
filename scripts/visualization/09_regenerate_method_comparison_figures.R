#!/usr/bin/env Rscript
# Fase 02 / 09: figuras e auditoria de origem usando resultados historicos.
# NAO reestima MuSiC2, BisqueRNA ou dtangle; NAO modifica tabelas 09 historicas.
# 08e pooled_counts e dtangle PRINCIPAL; 08g donor_pseudobulk_mean_cpm e sensibilidade.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
# Os rótulos científicos são UTF-8; não aceitar uma sessão com codificação incompatível.
if (!isTRUE(l10n_info()[["UTF-8"]]) || !capabilities("cairo")) {
  stop("As figuras em português exigem uma sessão UTF-8 e suporte a Cairo.")
}
source('scripts/visualization/00_plot_style.R', encoding='UTF-8')
if (!exists('tcc_ggsave', mode='function') || is.null(PLOT_PALETTES$cell) ||
    is.null(PLOT_PALETTES$method)) {
  stop('Necessario 00_plot_style.R com tcc_ggsave e paletas do TCC')
}

HIST <- 'results/deconvolution/Integrated_Comparison/09'
DTANGLE <- 'results/deconvolution/dtangle'
OUT <- 'results/phase02/method_comparison'
FIG <- file.path(OUT,'figures')
dir.create(FIG,recursive=TRUE,showWarnings=FALSE)
TYPES <- c('Ex','In','Ast','Oli','Opc','Mic','End','Per')
SETS <- c('GSE125583','ROSMAP','GSE64810','GSE68719')
METHODS <- c('MuSiC2','BisqueRNA','dtangle')
DISP <- c(GSE125583='GSE125583 — AD principal',
          ROSMAP='ROSMAP — AD validação',
          GSE64810='GSE64810 — HD', GSE68719='GSE68719 — PD')
THEME <- tcc_theme(13) + theme(
  axis.text=element_text(size=11),strip.text=element_text(size=12,face='bold'),
  legend.position='bottom', panel.spacing=grid::unit(0.9,'lines'))
manifest <- list()
record <- function(name,status,detail='') {
  manifest[[length(manifest)+1L]] <<- data.table(figure=name,status=status,detail=detail)
}
require_tsv <- function(path,cols,label) {
  if (!file.exists(path)) stop(label,': arquivo ausente: ',path)
  x <- fread(path)
  if (!nrow(x)) stop(label,': tabela vazia: ',path)
  missing <- setdiff(cols,names(x))
  if (length(missing)) stop(label,': colunas ausentes: ',paste(missing,collapse=', '))
  x
}
read_09 <- function(stem,cols) require_tsv(file.path(HIST,stem),cols,stem)
write_output <- function(x,name) {
  data.table::fwrite(x,file.path(OUT,name),sep='\t',quote=FALSE,na='NA')
}
save <- function(p,stem,width=13.5,height=8.5) {
  png <- file.path(FIG,paste0(stem,'.png'))
  pdf <- sub('[.]png$','.pdf',png)
  ggplot2::ggsave(png,plot=p,width=width,height=height,units='in',dpi=600,
                  device='png',type='cairo',bg='white',limitsize=FALSE)
  ggplot2::ggsave(pdf,plot=p,width=width,height=height,units='in',
                  device=grDevices::cairo_pdf,bg='white',limitsize=FALSE)
  if (!file.exists(png) || !file.exists(pdf) ||
      any(file.info(c(png,pdf))$size<=0)) stop('PNG/PDF invalido: ',stem)
  record(stem,'PASS','600 dpi PNG; PDF vetorial')
}
fmt_ds <- function(x) factor(as.character(x),levels=SETS,labels=unname(DISP[SETS]))
fmt_cell <- function(x) factor(as.character(x),levels=TYPES)
fmt_method <- function(x) factor(as.character(x),levels=METHODS)
check_factor <- function(x,expected,label) {
  if (!setequal(unique(as.character(x)),expected))
    stop(label,': valores inesperados: ',paste(unique(as.character(x)),collapse=', '))
}

# 1. Proveniencia: tabela harmonizada do 09 deve usar exatamente 08e pooled_counts.
h <- read_09('09_proportions_long_harmonized.tsv',
             c('dataset','method','sample_id','group','cell_type','proportion'))
check_factor(h$dataset,SETS,'coortes 09')
check_factor(h$method,METHODS,'metodos 09')
check_factor(h$cell_type,TYPES,'tipos 09')
if (anyNA(h$proportion) || any(!is.finite(h$proportion)))
  stop('09: proporcoes invalidas')
if (anyDuplicated(h,by=c('dataset','method','sample_id','cell_type')))
  stop('09: combinacoes duplicadas de amostra/metodo/tipo')
counts <- h[,.(n_types=.N,total=sum(proportion)),
            by=.(dataset,method,sample_id)]
if (any(counts$n_types!=8L) || any(abs(counts$total-1)>1e-5))
  stop('09: as fracoes nao fecham em 1 para algumas amostras/metodos')
shared <- intersect(
  h[method=='dtangle' & dataset=='GSE64810' & group=='Control',unique(sample_id)],
  h[method=='dtangle' & dataset=='GSE68719' & group=='Control',unique(sample_id)])
if (length(shared)!=44L) stop('09 historico nao identifica 44 controles HD/PD: ',length(shared))

p08e <- file.path(DTANGLE,'08e_replicacao_orientador','08e_proportions_long_all.tsv')
p08g <- file.path(DTANGLE,'08g_media_por_doador','08g_proportions_long_all.tsv')
cols <- c('dataset','reference_mode','sample_id','group','cell_type','proportion')
e_all <- require_tsv(p08e,cols,'dtangle 08e')
g_all <- require_tsv(p08g,cols,'dtangle 08g')
e <- copy(e_all[reference_mode=='pooled_counts',
                 .(dataset,sample_id,group,cell_type,pooled=proportion)])
g <- copy(g_all[reference_mode=='donor_pseudobulk_mean_cpm',
                 .(dataset,sample_id,group,cell_type,donor_mean=proportion)])
if (!nrow(e) || !nrow(g)) stop('Modo principal 08e ou sensibilidade 08g ausente')
key <- c('dataset','sample_id','group','cell_type')
if (anyDuplicated(e,by=key) || anyDuplicated(g,by=key))
  stop('dtangle 08e/08g: chaves duplicadas')
main09 <- copy(h[method=='dtangle',
                  .(dataset,sample_id,group,cell_type,historical=proportion)])
audit <- merge(main09,e,by=key,all=TRUE,sort=FALSE)
if (nrow(audit)!=nrow(main09) || nrow(audit)!=nrow(e) ||
    anyNA(audit$historical) || anyNA(audit$pooled))
  stop('09 historico e 08e pooled_counts: amostras/tipos nao coincidem')
audit[,abs_delta:=abs(historical-pooled)]
parity <- audit[,.(n_rows=.N,max_abs_diff=max(abs_delta),
                   n_mismatch=sum(abs_delta>1e-12)),by=dataset]
parity[,`:=`(reference='08e pooled_counts',source_09='09 harmonized',
             status=ifelse(n_mismatch==0,'PASS','FAIL'))]
write_output(parity,'09_dtangle_primary_provenance.tsv')
if (any(parity$status!='PASS')) stop('09 principal NAO coincide com dtangle 08e; nao gerar figuras')

# Comparacao DESCRITIVA 08e x 08g, nao a antiga alternativa mean_nucleus_cpm de 08e.
paired <- merge(e,g,by=key,all=TRUE,sort=FALSE)
if (nrow(paired)!=nrow(e) || nrow(paired)!=nrow(g) ||
    anyNA(paired$pooled) || anyNA(paired$donor_mean))
  stop('08e vs 08g: pareamento incompleto por ID, grupo e tipo')
paired[,delta_pp:=100*(donor_mean-pooled)]
summary <- paired[,.(n_samples=.N,mean_delta_pp=mean(delta_pp),
                       mae_pp=mean(abs(delta_pp)),max_abs_diff_pp=max(abs(delta_pp))),
                  by=.(dataset,cell_type)]
write_output(summary,'09_dtangle_08e_vs_08g_summary.tsv')
# Controle de identidade: quatro coortes x oito tipos.
if (nrow(summary)!=32L || !setequal(summary$dataset,SETS) ||
    !setequal(summary$cell_type,TYPES)) stop('08e/08g: combinacoes coorte/tipo incompletas')
cat('PASS: 09 principal coincide numericamente com dtangle 08e.\n')
cat('PASS: 08e vs 08g pareados, 4 coortes, 8 tipos.\n')

# 2. Concordancia entre os TRES metodos. Correlacao indefinida permanece NA.
m <- read_09('09_concordancia_metodos.tsv',
             c('dataset','cell_type','method_a','method_b','spearman','mae_pp'))
check_factor(m$dataset,SETS,'coortes concordancia')
check_factor(m$cell_type,TYPES,'tipos concordancia')
if (any(m$mae_pp<0,na.rm=TRUE)) stop('MAE 09 negativo')
m[,`:=`(dataset=fmt_ds(dataset),cell_type=fmt_cell(cell_type),
        pair=paste(method_a,'vs',method_b))]
p <- ggplot(m,aes(x=cell_type,y=pair,fill=spearman))+
  geom_tile(color='white',linewidth=.45)+
  geom_text(aes(label=ifelse(is.finite(spearman),sprintf('%.2f',spearman),'NA')),
            size=3.5)+
  facet_wrap(~dataset,ncol=2)+
  scale_fill_gradient2(low='#A93A46',mid='#F4F5F7',high='#19796C',
                       limits=c(-1,1),midpoint=0,na.value='#D5D5D5')+
  labs(title='Concordância de Spearman entre métodos',
       subtitle='Amostras pareadas. NA indica correlação indefinida. Concordância não valida acurácia.',
       x='Tipo celular',y='Par de métodos',fill='Spearman')+THEME
save(p,'09_01_spearman_concordance',16,10.5)

pair_cols <- c('MuSiC2 vs BisqueRNA'='#36656B',
               'MuSiC2 vs dtangle'='#B38338',
               'BisqueRNA vs dtangle'='#805B87')
if (!setequal(unique(m$pair),names(pair_cols)))
  stop('Pares de algoritmos inesperados: ',paste(unique(m$pair),collapse=', '))
p <- ggplot(m,aes(x=cell_type,y=mae_pp,fill=pair))+
  geom_col(position=position_dodge(width=.82),width=.73,color='#383838',linewidth=.15)+
  facet_wrap(~dataset,ncol=2,scales='free_y')+
  scale_fill_manual(values=pair_cols)+
  labs(title='Diferença média absoluta entre métodos',
       subtitle='Distância entre estimativas das mesmas amostras, não erro perante uma verdade conhecida.',
       x='Tipo celular',y='Diferença absoluta média (pontos percentuais)',fill='Comparação')+
  THEME+theme(axis.text.x=element_text(angle=25,hjust=1))
save(p,'09_02_between_method_mae',16,10)

# 3. Diagnosticos de zero e variabilidade por algoritmo.
v <- read_09('09_celltype_variability_quality.tsv',
             c('dataset','method','cell_type','zero_fraction','sd_pp'))
if (any(v$zero_fraction<0|v$zero_fraction>1,na.rm=TRUE)) stop('zero_fraction fora de [0,1]')
# Figura de variabilidade histórica (antiga 09_02_heatmap_sd.png).
# Usar SD já armazenado, sem recalcular as proporções ou modelos.
v_sd <- copy(v)
if (nrow(v_sd)!=96L || anyDuplicated(v_sd,by=c('dataset','method','cell_type')) ||
    any(!is.finite(v_sd$sd_pp)) || any(v_sd$sd_pp<0)) {
  stop('Tabela de variabilidade incompleta ou inválida')
}
check_factor(v_sd$dataset,SETS,'coortes da variabilidade')
check_factor(v_sd$method,METHODS,'métodos da variabilidade')
check_factor(v_sd$cell_type,TYPES,'tipos celulares da variabilidade')
v_sd[,`:=`(dataset=factor(dataset,levels=c('ROSMAP','GSE125583','GSE64810','GSE68719')),
           method=fmt_method(method),cell_type=fmt_cell(cell_type))]
p_sd <- ggplot(v_sd,aes(x=cell_type,y=method,fill=sd_pp))+
  geom_tile(color='white',linewidth=.4)+
  geom_text(aes(label=sprintf('%.1f',sd_pp),
                colour=ifelse(sd_pp >= 0.80 * max(sd_pp,na.rm=TRUE),'white','black')),size=3)+
  scale_colour_identity()+
  facet_wrap(~dataset,ncol=2)+
  scale_fill_gradient(low='#F8FAFC',high='#176B73')+
  labs(title='Variabilidade entre indivíduos',
       subtitle='Desvio-padrão das proporções em pontos percentuais',
       x='Tipos celulares',y='Método',fill='DP (pp)')+
  theme_minimal(base_size=12)+theme(plot.title=element_text(face='bold',size=16),
    plot.subtitle=element_text(size=11),strip.text=element_text(face='bold'),
    panel.grid.minor=element_blank(),axis.text.x=element_text(size=10),
    legend.position='bottom',plot.margin=margin(20,30,25,25))
save(p_sd,'09_07_heatmap_sd',15,9)
v[,`:=`(dataset=fmt_ds(dataset),method=fmt_method(method),
        cell_type=fmt_cell(cell_type),zero_pct=100*zero_fraction)]
p <- ggplot(v,aes(x=cell_type,y=zero_pct,fill=method))+
  geom_col(position=position_dodge(width=.8),width=.7,
           color='#353535',linewidth=.14)+
  facet_wrap(~dataset,ncol=2)+
  scale_fill_manual(values=PLOT_PALETTES$method,drop=FALSE)+
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100,25),
                     expand=expansion(mult=c(0,.04)))+
  labs(title='Frações estimadas como zero por método',
       subtitle='Zeros computacionais não significam ausência biológica.',
       x='Tipo celular',y='Amostras com estimativa zero (%)',fill='Método')+
  THEME+theme(axis.text.x=element_text(angle=20,hjust=1))
save(p,'09_03_zero_fraction',16,10)

# 4. Efeitos caso-controle EXPLORATORIOS, sem ajuste nem inferencia entre doencas.
cc <- read_09('09_case_control_exploratory.tsv',
             c('dataset','method','cell_type','delta_mean_pp','boot_ci_low_pp',
               'boot_ci_high_pp','technical_flag'))
cc[,`:=`(dataset=fmt_ds(dataset),method=fmt_method(method),
        cell_type=fmt_cell(cell_type))]
p <- ggplot(cc,aes(x=cell_type,y=delta_mean_pp,color=method))+
  geom_hline(yintercept=0,linetype='dashed',color='#747474')+
  geom_linerange(aes(ymin=boot_ci_low_pp,ymax=boot_ci_high_pp),
                 position=position_dodge(width=.6),linewidth=.65)+
  geom_point(aes(shape=as.factor(technical_flag)),
             position=position_dodge(width=.6),size=2.2)+
  facet_wrap(~dataset,ncol=2,scales='free_y')+
  scale_color_manual(values=PLOT_PALETTES$method,drop=FALSE)+
  scale_shape_manual(values=c('FALSE'=16,'TRUE'=4),
                     labels=c('FALSE'='Sem alerta simples','TRUE'='Alerta técnico'))+
  labs(title='Diferença média entre casos e controles',
       subtitle='IC bootstrap descritivo, sem ajuste de covariáveis. Não equivale à inferência 11–14.',
       x='Tipo celular',y='Casos − controles (pontos percentuais)',
       color='Método',shape='Diagnóstico')+THEME
save(p,'09_04_unadjusted_case_control',17,11)

# 5. Principal 08e vs sensibilidade 08g, analise separada (nao quarto metodo).
s <- copy(summary)
s[,`:=`(dataset=fmt_ds(dataset),cell_type=fmt_cell(cell_type))]
p <- ggplot(s,aes(x=cell_type,y=mean_delta_pp,fill=cell_type))+
  geom_hline(yintercept=0,linetype='dashed',color='#646464')+
  geom_col(color='#353535',linewidth=.17,width=.7,show.legend=FALSE)+
  facet_wrap(~dataset,ncol=2,scales='free_y')+
  scale_fill_manual(values=PLOT_PALETTES$cell)+
  labs(title='dtangle — sensibilidade da referência (08g versus 08e)',
       subtitle='08e: contagens agregadas (principal). 08g: média de pseudobulks por doador (sensibilidade).',
       x='Tipo celular',y='08g − 08e (pontos percentuais)')+THEME
save(p,'09_05_dtangle_08g_minus_08e',15,9.5)

# 6. Concordancia direcional; registros historicos, nao votacao independente.
r <- read_09('09_directional_robustness_descriptive.tsv',
             c('dataset','cell_type','direction_status','n_increase','n_decrease'))
r[,`:=`(dataset=fmt_ds(dataset),cell_type=fmt_cell(cell_type))]
colors_dir <- c(ALL_INCREASE='#56A38D',ALL_DECREASE='#D7787A',
                DISCORDANT_OR_ZERO='#C8CED7')
if (!all(unique(r$direction_status)%in%names(colors_dir)))
  stop('Status de direcao inesperado')
p <- ggplot(r,aes(x=cell_type,y=dataset,fill=direction_status))+
  geom_tile(color='white',linewidth=.65)+
  geom_text(aes(label=paste0(n_increase,'↑ / ',n_decrease,'↓')),size=4)+
  scale_fill_manual(values=colors_dir,
    breaks=names(colors_dir),
    labels=c('Aumento nos 3','Redução nos 3','Discordante/zero'))+
  labs(title='Concordância descritiva das direções por método',
       subtitle='Os algoritmos usam as mesmas amostras e não representam três replicações independentes.',
       x='Tipo celular',y='Coorte',fill='Direção')+THEME
save(p,'09_06_direction_agreement',15,6.5)

manifest_dt <- rbindlist(manifest)
if (nrow(manifest_dt)!=7L || any(manifest_dt$status!='PASS'))
  stop('Manifesto inesperado: devem existir sete figuras obrigatórias')
write_output(manifest_dt,'figures/09_figure_manifest.tsv')
cat('PASS: 7 figuras de comparação 09 geradas em PNG 600 dpi + PDF.\n')
cat('Auditoria de proveniencia: ',file.path(OUT,'09_dtangle_primary_provenance.tsv'),'\n')
