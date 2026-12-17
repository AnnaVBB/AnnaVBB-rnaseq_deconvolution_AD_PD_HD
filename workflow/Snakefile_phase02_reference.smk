# Reproducible Mathys 2019 reference stages 00-04.
# This file is separate from the historical, read-only phase02 deconvolution
# audit workflow. Use it ONLY when raw Mathys files are available.
# Existing valid outputs are reused by Snakemake; NEVER force rerun lightly.

SC = 'scripts/phase02_deconvolution'
RAW = 'data/reference/mathys2019/raw'
PREP = 'data/reference/mathys2019/phase02_prepared'
RSLT = 'results/phase02/mathys2019'

rule mathys_reference:
    input:
        RSLT + '/marker_derivation/04_marker_derivation_status.tsv',
        PREP + '/reference/mathys2019_pathology_free_geneid_counts_sparse.rds',
        PREP + '/markers/mathys2019_top300_markers.tsv'

rule mathys_audit:
    input:
        script=SC + '/00_audit_Mathys2019.R',
        matrix=RAW + '/filtered_count_matrix.mtx',
        genes=RAW + '/filtered_gene_row_names.txt',
        columns=RAW + '/filtered_column_metadata.txt'
    output:
        RSLT + '/audit/00_audit_status.tsv'
    log: 'logs/phase02/reference/00_mathys.log'
    shell:
        'mkdir -p logs/phase02/reference && Rscript {input.script:q} > {log:q} 2>&1 '
        '&& test -s {output:q}'

rule mathys_metadata:
    input:
        script=SC + '/01_prepare_metadata_Mathys2019.R',
        audit=RSLT + '/audit/00_audit_status.tsv',
        columns=RAW + '/filtered_column_metadata.txt',
        idmap=RAW + '/snRNAseqPFC_BA10_id_mapping.csv',
        biospecimen=RAW + '/snRNAseqPFC_BA10_biospecimen_metadata.csv',
        supplementary1=RAW + '/41586_2019_1195_MOESM3_ESM.xlsx',
        supplementary3=RAW + '/41586_2019_1195_MOESM5_ESM.xlsx',
        rosmap='results/phase01/ROSMAP/metadata/metadata_ROSMAP.tsv'
    output:
        status=RSLT + '/metadata/01_prepare_metadata_status.tsv',
        donors=PREP + '/mathys2019_pathology_free_donor_metadata.tsv',
        cells=PREP + '/mathys2019_pathology_free_cell_metadata.tsv',
        columns=PREP + '/mathys2019_pathology_free_matrix_columns.rds'
    log: 'logs/phase02/reference/01_mathys.log'
    shell:
        'mkdir -p logs/phase02/reference && Rscript {input.script:q} > {log:q} 2>&1 '
        '&& for f in {output:q}; do test -s "$f" || exit 1; done'

rule mathys_gene_harmonization:
    input:
        script=SC + '/02_harmonize_genes_Mathys2019.R',
        metadata=RSLT + '/metadata/01_prepare_metadata_status.tsv',
        genes=RAW + '/filtered_gene_row_names.txt'
    output:
        status=RSLT + '/gene_harmonization/02_harmonization_status.tsv',
        mapping=PREP + '/gene_harmonization/mathys2019_gene_mapping.tsv',
        resolved=PREP + '/gene_harmonization/mathys2019_resolved_gene_rows.rds'
    log: 'logs/phase02/reference/02_mathys.log'
    shell:
        'mkdir -p logs/phase02/reference && Rscript {input.script:q} > {log:q} 2>&1 '
        '&& for f in {output:q}; do test -s "$f" || exit 1; done'

rule mathys_build_reference:
    input:
        script=SC + '/03_build_reference_Mathys2019.R',
        audit=RSLT + '/audit/00_audit_status.tsv',
        metadata=RSLT + '/metadata/01_prepare_metadata_status.tsv',
        genes=RSLT + '/gene_harmonization/02_harmonization_status.tsv',
        matrix=RAW + '/filtered_count_matrix.mtx',
        nuclei=PREP + '/mathys2019_pathology_free_matrix_columns.rds',
        mapping=PREP + '/gene_harmonization/mathys2019_gene_mapping.tsv'
    output:
        status=RSLT + '/reference_build/03_reference_build_status.tsv',
        cells=PREP + '/reference/mathys2019_pathology_free_cell_metadata_aligned.tsv',
        counts=PREP + '/reference/mathys2019_pathology_free_geneid_counts_sparse.rds',
        pseudobulk=PREP + '/reference/mathys2019_pathology_free_pseudobulk_cpm_sparse.rds',
        pseudobulk_metadata=PREP + '/reference/mathys2019_pathology_free_pseudobulk_metadata.tsv'
    log: 'logs/phase02/reference/03_mathys.log'
    shell:
        'mkdir -p logs/phase02/reference && Rscript {input.script:q} > {log:q} 2>&1 '
        '&& for f in {output:q}; do test -s "$f" || exit 1; done'

rule mathys_markers:
    input:
        script=SC + '/04_derive_markers_Mathys2019.R',
        reference=RSLT + '/reference_build/03_reference_build_status.tsv',
        pseudobulk=PREP + '/reference/mathys2019_pathology_free_pseudobulk_cpm_sparse.rds',
        metadata=PREP + '/reference/mathys2019_pathology_free_pseudobulk_metadata.tsv'
    output:
        status=RSLT + '/marker_derivation/04_marker_derivation_status.tsv',
        top100=PREP + '/markers/mathys2019_top100_markers.tsv',
        top300=PREP + '/markers/mathys2019_top300_markers.tsv',
        top500=PREP + '/markers/mathys2019_top500_markers.tsv',
        signature100=PREP + '/markers/mathys2019_signature_top100_mean_cpm.tsv',
        signature300=PREP + '/markers/mathys2019_signature_top300_mean_cpm.tsv',
        signature500=PREP + '/markers/mathys2019_signature_top500_mean_cpm.tsv'
    log: 'logs/phase02/reference/04_mathys.log'
    shell:
        'mkdir -p logs/phase02/reference && Rscript {input.script:q} > {log:q} 2>&1 '
        '&& for f in {output:q}; do test -s "$f" || exit 1; done'
