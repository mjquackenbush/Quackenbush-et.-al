# 5b. Distance and interaction summarised PER TIMEPOINT (each mouse weighted equally)
types = list(adata_k.obs['phenotype'].cat.categories)
img_k = adata_k.obs['imageid'].astype(str)
tp_of_img = SAMPLE_INFO['timepoint']

# --- Distance: mean nearest distance (µm) from each row type to each column type, per image, then mean of replicates
dist = adata_k.uns['spatial_distance'].reindex(adata_k.obs_names)[types]
per_img = dist.groupby([img_k.values, adata_k.obs['phenotype'].astype(str).values]).mean()
per_img.index.names = ['imageid', 'phenotype']
per_img.to_csv(OUT_DIR / "distance_mean_by_image.csv")

tps = [t for t in tp_order if t in set(tp_of_img.loc[images])]
vals = []
for t in tps:
    imgs = [i for i in images if tp_of_img[i] == t]
    m = per_img.loc[imgs].groupby(level='phenotype').mean().reindex(index=types, columns=types)
    m.to_csv(OUT_DIR / f"distance_mean_{t}.csv")
    vals.append(m)
vmin = np.nanpercentile(np.log10(pd.concat(vals).to_numpy(dtype=float)), 2)
vmax = np.nanpercentile(np.log10(pd.concat(vals).to_numpy(dtype=float)), 98)
fig, axes = plt.subplots(1, len(tps), figsize=(7.5 * len(tps), 7), squeeze=False)
for ax, t, m in zip(axes.ravel(), tps, vals):
    n = sum(tp_of_img[i] == t for i in images)
    sns.heatmap(np.log10(m), cmap='vlag_r', vmin=vmin, vmax=vmax, square=True, ax=ax,
                cbar_kws={'label': 'log10 mean nearest distance (µm)', 'shrink': 0.6})
    ax.set(title=f"{t}  (mean of {n} mice)", xlabel='to nearest', ylabel='from')
plt.tight_layout(); plt.savefig(OUT_DIR / "distance_by_timepoint.pdf", bbox_inches='tight'); plt.show()

# --- Interaction: mean scimap interaction score (-1 avoid ... +1 attract) across replicates; dot = significant (p < 0.05) in at least MIN_REPLICATES mice
MIN_REPLICATES = 2
si = adata_k.uns['spatial_interaction_radius']
z_list, s_list = [], []
for t in tps:
    imgs = [i for i in images if tp_of_img[i] == t and i in si.columns]
    z = si[imgs].mean(axis=1)
    nsig = (si[[f'pvalue_{i}' for i in imgs]] < 0.05).sum(axis=1)
    sign_ok = np.sign(si[imgs]).eq(np.sign(z), axis=0).sum(axis=1)   # significant AND same direction as the mean
    sig = (nsig >= MIN_REPLICATES) & (sign_ok >= MIN_REPLICATES)
    key = [si['phenotype'], si['neighbour_phenotype']]
    z_list.append(z.groupby(key).mean().unstack().reindex(index=types, columns=types))
    s_list.append(sig.groupby(key).max().unstack().reindex(index=types, columns=types).fillna(False))
    z_list[-1].to_csv(OUT_DIR / f"interaction_meanZ_{t}_r{INTERACTION_RADIUS}.csv")
lim = 1
fig, axes = plt.subplots(1, len(tps), figsize=(7.5 * len(tps), 7), squeeze=False)
for ax, t, z, s in zip(axes.ravel(), tps, z_list, s_list):
    n = sum(tp_of_img[i] == t for i in images)
    sns.heatmap(z, cmap='vlag', center=0, vmin=-lim, vmax=lim, square=True, ax=ax,
                cbar_kws={'label': 'mean interaction score (+ = together, - = apart)', 'shrink': 0.6})
    yy, xx = np.where(s.to_numpy(dtype=bool))
    ax.scatter(xx + 0.5, yy + 0.5, s=12, color='black')
    ax.set(title=f"{t}  (mean of {n} mice; dot = significant, same direction in ≥{MIN_REPLICATES} mice)", xlabel='neighbour', ylabel='phenotype')
plt.tight_layout(); plt.savefig(OUT_DIR / f"interaction_by_timepoint_r{INTERACTION_RADIUS}.pdf", bbox_inches='tight'); plt.show()
