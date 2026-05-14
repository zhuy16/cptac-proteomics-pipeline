"""
Prepare DIABLO input files (proteomics_matrix.tsv + clinical.tsv)
from existing pipeline outputs for LUAD and BRCA.

LUAD: outcome = Survival status (1=dead, 0=alive)
BRCA: outcome = tumor stage (1=Stage III advanced, 0=Stage I/II early)
      (Survival is too imbalanced: only 2 deaths among 101 BRCA patients)
"""
import pandas as pd
import os

# --- LUAD: survival outcome ---
cohort = 'luad'
base = f'outputs/processed/{cohort}'
prot = pd.read_csv(f'{base}/proteomics_normalized.tsv', sep='\t', index_col=0)
surv = pd.read_csv(f'{base}/survival_table.tsv', sep='\t', index_col=0)
common = prot.index.intersection(surv.index)
prot = prot.loc[common]; surv = surv.loc[common]
outcome_col = 'Survival status (1, dead; 0, alive)'
clin = surv[[outcome_col]].dropna()
prot = prot.loc[clin.index]
out = f'{base}/diablo'
os.makedirs(out, exist_ok=True)
prot.to_csv(f'{out}/proteomics_matrix.tsv', sep='\t')
clin.to_csv(f'{out}/clinical.tsv', sep='\t')
print(f'LUAD: {prot.shape[0]} patients, {prot.shape[1]} proteins, '
      f'outcome: {clin[outcome_col].value_counts().to_dict()}')

# --- BRCA: tumor stage stratification (Stage III=1 vs Stage I/II=0) ---
cohort = 'brca'
base = f'outputs/processed/{cohort}'
prot = pd.read_csv(f'{base}/proteomics_normalized.tsv', sep='\t', index_col=0)
surv = pd.read_csv(f'{base}/survival_table.tsv', sep='\t', index_col=0)
common = prot.index.intersection(surv.index)
prot = prot.loc[common]; surv = surv.loc[common]
stage = surv['tumor_stage_pathological']
stage_bin = stage.map(lambda x: 1 if isinstance(x, str) and 'III' in x else
                                 (0 if isinstance(x, str) and ('I ' in x or x.startswith('Stage I') or 'II' in x) else None))
clin = stage_bin.dropna().rename('tumor_stage_binary').to_frame()
clin['tumor_stage_binary'] = clin['tumor_stage_binary'].astype(int)
prot = prot.loc[clin.index]
out = f'{base}/diablo'
os.makedirs(out, exist_ok=True)
prot.to_csv(f'{out}/proteomics_matrix.tsv', sep='\t')
clin.to_csv(f'{out}/clinical.tsv', sep='\t')
print(f'BRCA: {prot.shape[0]} patients, {prot.shape[1]} proteins, '
      f'outcome: {clin["tumor_stage_binary"].value_counts().to_dict()}')
