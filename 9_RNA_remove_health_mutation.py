import pandas as pd
import os
import glob

VARRNA_DIR = '/path/to/your/varrna_results'
OUT_DIR    = '/path/to/your/varrna_mutation'
os.makedirs(OUT_DIR, exist_ok=True)

# Step 1: Build HPDE baseline from all Healthy samples
hpde_samples = [os.path.basename(d) for d in glob.glob(f'{VARRNA_DIR}/H*')]
print(f'Healthy samples found: {hpde_samples}')

hpde_rna_variants = set()
for s in hpde_samples:
    rna_file = f'{VARRNA_DIR}/{s}/Predictions/{s}.annotated_predictions.csv'
    if not os.path.exists(rna_file):
        print(f'WARNING: {s} not found, skipping')
        continue
    rna_df = pd.read_csv(rna_file)
    rna_df['key'] = (rna_df['CHROM'] + '_' +
                     rna_df['POS'].astype(str) + '_' +
                     rna_df['REF'] + '_' +
                     rna_df['ALT'])
    hpde_rna_variants.update(set(rna_df['key']))
    print(f'  {s}: {len(rna_df)} variants added to baseline')

print(f'\nTotal HPDE RNA baseline: {len(hpde_rna_variants)} variants')

# Step 2: Extract cancer RNA variants and filter
# Map sample prefix to cell line label
cancer_prefix_map = {
}

# Get all cancer samples (non-H samples)
cancer_samples = [os.path.basename(d) for d in glob.glob(f'{VARRNA_DIR}/[PBCS]*')
                  if not os.path.basename(d).startswith('H')]
print(f'\nCancer samples found: {cancer_samples}')

all_somatic_rna = []
for sample in sorted(cancer_samples):
    rna_file = f'{VARRNA_DIR}/{sample}/Predictions/{sample}.annotated_predictions.csv'
    if not os.path.exists(rna_file):
        print(f'WARNING: {sample} not found, skipping')
        continue

    # Get cell line label from prefix
    prefix = sample[:2]
    label = cancer_prefix_map.get(prefix, prefix)

    rna_df = pd.read_csv(rna_file)
    rna_df['key'] = (rna_df['CHROM'] + '_' +
                     rna_df['POS'].astype(str) + '_' +
                     rna_df['REF'] + '_' +
                     rna_df['ALT'])

    before = len(rna_df)

    # Filter 1: Remove variants present in HPDE baseline
    rna_df = rna_df[~rna_df['key'].isin(hpde_rna_variants)]
    after_hpde = len(rna_df)

    # Filter 2: Remove common germline variants using gnomAD AF_raw >= 0.1%
    rna_df['INFO/AF_raw'] = pd.to_numeric(rna_df['INFO/AF_raw'], errors='coerce')
    rna_df = rna_df[(rna_df['INFO/AF_raw'] < 0.001) | (rna_df['INFO/AF_raw'].isna())]
    after_gnomad = len(rna_df)

    rna_df['rna_sample'] = sample
    rna_df['cell_line_label'] = label
    rna_df['replicate'] = sample.split('_')[-1] 

    print(f'{sample} ({label}): {before} total -> {after_hpde} after HPDE -> {after_gnomad} after gnomAD')
    all_somatic_rna.append(rna_df)

somatic_rna_df = pd.concat(all_somatic_rna, ignore_index=True)
print(f'\nTotal somatic candidates: {len(somatic_rna_df)}')

# Step 3: Save results
cols_to_save = [
    'rna_sample', 'cell_line_label', 'replicate',
    'CHROM', 'POS', 'REF', 'ALT',
    'AF', 'INFO/AF_raw',
    'INFO/Func.refGene',
    'INFO/Gene.refGene',
    'INFO/ExonicFunc.refGene',
    'INFO/AAChange.refGene',
    'INFO/CLNSIG',
    'INFO/CADD_phred',
    'INFO/SIFT_pred',
    'INFO/Polyphen2_HDIV_pred',
    'Model_Label', 'Model_Prob'
]
cols_to_save = [c for c in cols_to_save if c in somatic_rna_df.columns]
somatic_rna_df[cols_to_save].to_csv(f'{OUT_DIR}/somatic_rna_all.csv', index=False)
print(f'Saved: {OUT_DIR}/somatic_rna_all.csv ({len(somatic_rna_df)} variants)')

# Step 4: Driver mutation results
driver_genes = ['KRAS', 'SMAD4', 'CDKN2A', 'TP53']
driver_df = somatic_rna_df[somatic_rna_df['INFO/Gene.refGene'].isin(driver_genes)]
driver_df[cols_to_save].to_csv(f'{OUT_DIR}/driver_mutations_rna.csv', index=False)
print(f'Saved: {OUT_DIR}/driver_mutations_rna.csv ({len(driver_df)} driver variants)')

print('\n=== Driver mutations summary ===')
print(driver_df[['rna_sample', 'cell_line_label', 'replicate',
                  'INFO/Gene.refGene',
                  'INFO/AAChange.refGene',
                  'AF', 'INFO/AF_raw',
                  'Model_Label']].to_string())

# Step 5: Summary by cell line (combining replicates)
print('\n=== Somatic variants per cell line ===')
summary = somatic_rna_df.groupby('cell_line_label').size().reset_index(name='variant_count')
print(summary.to_string())