# 6d. Neighborhoods per sample and per timepoint (neighborhoods are the joint ones from step 6b/6c)
tp_of_img = SAMPLE_INFO['timepoint']
tps = [t for t in tp_order if t in set(tp_of_img.loc[images])]
img_label = {i: f"{Path(i).stem.replace('_Overlay.ome', '')} ({tp_of_img[i]})" for i in images}
types = list(adata_k.obs['phenotype'].cat.categories)

for nh_col in [c for c in [NH, 'neighborhood_sub'] if c in adata_k.obs]:
    obs = adata_k.obs[adata_k.obs[nh_col] != 'Sparse']
    img = obs['imageid'].astype(str)
    nhs = [c for c in adata_k.obs[nh_col].cat.categories if c != 'Sparse']

    # 1) How much of each liver is in each neighborhood: per mouse, and mean per timepoint
    frac = pd.crosstab(img, obs[nh_col].astype(str), normalize='index').reindex(index=images, columns=nhs).fillna(0)
    by_tp = frac.groupby(tp_of_img.loc[frac.index].values).mean().reindex(tps)
    by_tp.to_csv(OUT_DIR / f"{nh_col}_fraction_by_timepoint_mean.csv")
    fig, axes = plt.subplots(1, 2, figsize=(16, 5), gridspec_kw={'width_ratios': [len(images), len(tps) + 1]})
    frac.rename(index=img_label).plot(kind='bar', stacked=True, width=0.85, colormap='tab10', ax=axes[0], legend=False,
                                      edgecolor='white', linewidth=0.5)
    axes[0].set(title='Each mouse', ylabel='fraction of classified cells', xlabel='')
    by_tp.plot(kind='bar', stacked=True, width=0.7, colormap='tab10', ax=axes[1], edgecolor='white', linewidth=0.5)
    axes[1].set(title='Mean per timepoint', xlabel=''); axes[1].tick_params(axis='x', rotation=0)
    axes[1].legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
    plt.tight_layout(); plt.savefig(OUT_DIR / f"{nh_col}_fraction_by_sample_and_timepoint.pdf", bbox_inches='tight'); plt.show()

    # 2) Cell-type mix of each neighborhood: per mouse (CSV), and mean of mice per timepoint (heatmaps)
    comp = (pd.crosstab([img, obs[nh_col].astype(str)], obs['phenotype'].astype(str), normalize='index')
              .reindex(columns=types).fillna(0))
    comp.index.names = ['imageid', nh_col]
    comp.to_csv(OUT_DIR / f"{nh_col}_composition_by_image.csv")
    n_cells = obs.groupby([img, obs[nh_col].astype(str)]).size()
    MIN_CELLS = 200   # a mouse's neighborhood with fewer cells is too small to describe; left out of the mean
    fig, axes = plt.subplots(1, len(tps), figsize=(0.55 * len(types) * len(tps) + 2, 0.5 * len(nhs) + 2.5), squeeze=False)
    for ax, t in zip(axes.ravel(), tps):
        rows = [(i, n) for (i, n) in comp.index if tp_of_img[i] == t and n_cells.get((i, n), 0) >= MIN_CELLS]
        m = comp.loc[rows].groupby(level=nh_col).mean().reindex(index=nhs, columns=types)
        n_mice = pd.Series([n for _, n in rows]).value_counts().reindex(nhs).fillna(0).astype(int)
        m.to_csv(OUT_DIR / f"{nh_col}_composition_{t}.csv")
        sns.heatmap(m, cmap='Reds', vmin=0, vmax=0.6, annot=m.round(2), fmt='', annot_kws={'size': 7},
                    cbar=ax is axes.ravel()[-1], cbar_kws={'label': 'fraction of the neighborhood'}, ax=ax)
        ax.set_yticklabels([f"{n} (n={n_mice[n]})" for n in nhs], rotation=0)
        ax.set(title=f"{t}: mean of mice", xlabel='', ylabel='' if ax is not axes.ravel()[0] else nh_col)
    fig.suptitle(f"Cell-type mix of each {nh_col} by timepoint (n = mice with ≥{MIN_CELLS} cells in it)", y=1.02)
    plt.tight_layout(); plt.savefig(OUT_DIR / f"{nh_col}_composition_by_timepoint.pdf", bbox_inches='tight'); plt.show()
