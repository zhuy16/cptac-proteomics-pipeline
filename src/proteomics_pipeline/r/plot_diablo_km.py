"""
Draw KM survival curves comparing DIABLO Strategy A (variable proteins)
vs Strategy B (WGCNA-informed) for LUAD and BRCA cohorts.
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

def km_panel(ax, df, group_col, title, palette=('#E7298A', '#1B9E77')):
    """Draw a KM curve on ax, return log-rank p-value."""
    groups = sorted(df[group_col].unique())
    kmfs = {}
    for g, col in zip(groups, palette):
        kmf = KaplanMeierFitter()
        mask = df[group_col] == g
        kmf.fit(df.loc[mask, 'os_days'], df.loc[mask, 'os_status'],
                label=f'{g} (n={mask.sum()})')
        kmf.plot_survival_function(ax=ax, ci_show=True, color=col, linewidth=2)
        kmfs[g] = (df.loc[mask, 'os_days'], df.loc[mask, 'os_status'])

    # Log-rank test
    g0, g1 = groups[0], groups[1]
    lr = logrank_test(kmfs[g0][0], kmfs[g1][0], kmfs[g0][1], kmfs[g1][1])
    p = lr.p_value
    ax.set_title(title, fontsize=12, fontweight='bold', pad=8)
    ax.set_xlabel('Overall Survival (days)', fontsize=10)
    ax.set_ylabel('Survival Probability', fontsize=10)
    ax.legend(fontsize=9, loc='upper right')
    ptext = f'p = {p:.4f}' if p >= 0.0001 else 'p < 0.0001'
    ax.text(0.98, 0.50, ptext, transform=ax.transAxes,
            ha='right', va='bottom', fontsize=11,
            color='red' if p < 0.05 else 'black',
            fontweight='bold' if p < 0.05 else 'normal')
    ax.set_ylim(0, 1.05)
    return p

def add_risk_table(ax_risk, df, group_col, palette=('#E7298A', '#1B9E77')):
    """Add a simple risk-at-time table below the KM plot."""
    groups = sorted(df[group_col].unique())
    timepoints = np.linspace(0, df['os_days'].max(), 6).astype(int)
    ax_risk.set_xlim(ax_risk.get_xlim() if hasattr(ax_risk, '_xlim') else (0, df['os_days'].max()))
    ax_risk.axis('off')
    for i, (g, col) in enumerate(zip(groups, palette)):
        mask = df[group_col] == g
        at_risk = [((df.loc[mask, 'os_days'] >= t)).sum() for t in timepoints]
        row = '   '.join(str(n) for n in at_risk)
        ax_risk.text(0.02, 0.8 - i * 0.4,
                     f'{g}: {row}',
                     transform=ax_risk.transAxes,
                     fontsize=8, color=col, va='top')
    ax_risk.text(0.02, 1.0, 'At risk:', transform=ax_risk.transAxes,
                 fontsize=8, va='top', fontweight='bold')

for cohort, label_outcome in [('luad', 'Survival (dead=1)'), ('brca', 'Stage (advanced=1)')]:
    scores_path = f'outputs/processed/{cohort}/diablo/diablo_scores_comparison.tsv'
    df = pd.read_csv(scores_path, sep='\t', index_col=0)
    df = df.dropna(subset=['os_days', 'os_status'])
    df['os_days'] = pd.to_numeric(df['os_days'], errors='coerce')
    df['os_status'] = pd.to_numeric(df['os_status'], errors='coerce')
    df = df.dropna(subset=['os_days', 'os_status'])

    # For BRCA, survival is heavily censored (only 1-2 events) — note this
    n_events = int(df['os_status'].sum())
    n_total  = len(df)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10),
                              gridspec_kw={'height_ratios': [4, 1]})
    fig.suptitle(
        f'{cohort.upper()} — DIABLO Strategy Comparison\n'
        f'Strategy A: Top variable proteins  |  Strategy B: WGCNA module-informed\n'
        f'n={n_total} patients, {n_events} events (KM endpoint: overall survival)',
        fontsize=13, fontweight='bold', y=1.01
    )

    p_A = km_panel(axes[0, 0], df, 'group_A',
                   'Strategy A: Variable proteins\n(DIABLO Comp 1, median split)')
    p_B = km_panel(axes[0, 1], df, 'group_B',
                   'Strategy B: WGCNA-informed\n(DIABLO Comp 1, median split)')

    add_risk_table(axes[1, 0], df, 'group_A')
    add_risk_table(axes[1, 1], df, 'group_B')

    # Annotation comparing strategies
    winner = 'Strategy B (WGCNA-informed)' if p_B < p_A else 'Strategy A (Variable)'
    axes[0, 0].set_facecolor('#fff9f9' if p_A < 0.05 else 'white')
    axes[0, 1].set_facecolor('#f9fff9' if p_B < 0.05 else 'white')

    fig.tight_layout()
    out_path = f'outputs/figures/{cohort}_diablo_km_comparison.png'
    plt.savefig(out_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'{cohort.upper()}: Strategy A p={p_A:.4f}  |  Strategy B (WGCNA) p={p_B:.4f}  → Better: {winner}')
    print(f'  Saved: {out_path}')
