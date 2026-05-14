import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from adjustText import adjust_text

# Volcano plot for DE results
def plot_volcano(de_path, cohort, out_path):
    df = pd.read_csv(de_path, sep='\t')
    df['-log10(adj.P.Val)'] = -np.log10(df['adj.P.Val'])
    plt.figure(figsize=(7, 6))
    ax = sns.scatterplot(
        x='logFC', y='-log10(adj.P.Val)',
        data=df, edgecolor=None, alpha=0.7,
        hue=(df['adj.P.Val'] < 0.05), palette={True: 'red', False: 'grey'}, legend=False
    )
    plt.axhline(-np.log10(0.05), color='blue', linestyle='--', lw=1)
    plt.axvline(0, color='black', linestyle=':', lw=1)
    plt.title(f'{cohort.upper()} Differential Expression')
    plt.xlabel('log2 Fold Change')
    plt.ylabel('-log10(adj.P.Val)')

    # Label top 5 by lowest adj.P.Val and top 5 by highest |logFC| (union)
    top_pval = df.nsmallest(5, 'adj.P.Val')
    top_fc = df.reindex(df['logFC'].abs().sort_values(ascending=False).index).head(5)
    label_df = pd.concat([top_pval, top_fc]).drop_duplicates()

    # Add hub proteins from WGCNA modules (if provided)
    hub_proteins_path = None
    if cohort.upper() == 'LUAD':
        hub_proteins_path = 'outputs/processed/luad/wgcna/hub_proteins.tsv'
    elif cohort.upper() == 'BRCA':
        hub_proteins_path = 'outputs/processed/brca/wgcna/hub_proteins.tsv'
    hub_labels = set()
    if hub_proteins_path:
        try:
            hub_df = pd.read_csv(hub_proteins_path, sep='\t')
            # Take top hub protein from each module (by score)
            top_hubs = hub_df.sort_values('score', ascending=False).drop_duplicates('eigengene')
            for _, row in top_hubs.iterrows():
                hub_labels.add(row['protein_id'])
        except Exception as e:
            pass

    # Add hub proteins to label_df if present in DE results
    if hub_labels:
        hub_rows = df[df['protein_id'].isin(hub_labels)]
        label_df = pd.concat([label_df, hub_rows]).drop_duplicates()

    texts = []
    for _, row in label_df.iterrows():
        # Use gene symbol (before first underscore) as label
        label = row['protein_id'].split('_')[0] if 'protein_id' in row and isinstance(row['protein_id'], str) else ''
        color = 'darkgreen' if row['protein_id'] in hub_labels else 'black'
        weight = 'bold' if row['protein_id'] in hub_labels else 'normal'
        texts.append(
            ax.text(row['logFC'], row['-log10(adj.P.Val)'], label,
                    fontsize=8, ha='right', va='bottom', color=color, fontweight=weight, rotation=30, clip_on=True)
        )
    if texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle='-', color='grey', lw=0.5), only_move={'points':'y', 'texts':'y'})

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close()

# WGCNA module-trait heatmap (top 10 modules/traits)

def plot_wgcna_heatmap(corr_path, cohort, out_path, height=6):
    df = pd.read_csv(corr_path, sep='\t', index_col=0)
    # Only keep numeric columns (traits)
    df = df.select_dtypes(include=[np.number])
    # Top 10 modules/traits by variance
    top_mods = df.var(axis=1).sort_values(ascending=False).head(10).index
    top_traits = df.var(axis=0).sort_values(ascending=False).head(10).index
    df = df.loc[top_mods, top_traits]
    plt.figure(figsize=(8, height))
    ax = sns.heatmap(df, cmap='RdBu_r', center=0, annot=False, cbar_kws={'shrink': 0.8})
    plt.title(f'{cohort.upper()} WGCNA Module-Trait Correlations', fontsize=16)
    # If few traits, use horizontal labels; else, angled
    if df.shape[1] <= 5:
        plt.xticks(rotation=0, ha='center', fontsize=12)
    else:
        plt.xticks(rotation=45, ha='right', fontsize=12)
    plt.yticks(fontsize=12)
    plt.subplots_adjust(bottom=0.3)
    plt.tight_layout()
    plt.savefig(out_path, bbox_inches='tight')
    plt.close()

if __name__ == '__main__':
    plot_volcano('outputs/processed/luad/differential_expression_results.tsv', 'LUAD', 'outputs/figures/luad_volcano.png')
    plot_volcano('outputs/processed/brca/differential_expression_results.tsv', 'BRCA', 'outputs/figures/brca_volcano.png')
    plot_wgcna_heatmap('outputs/processed/luad/wgcna/module_trait_correlations.tsv', 'LUAD', 'outputs/figures/luad_wgcna_heatmap.png', height=6)
    plot_wgcna_heatmap('outputs/processed/brca/wgcna/module_trait_correlations.tsv', 'BRCA', 'outputs/figures/brca_wgcna_heatmap.png', height=12)
