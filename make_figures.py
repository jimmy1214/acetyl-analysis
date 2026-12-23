# 以 Python 重現 analysis.R 的圖與檢定（limma 的 eBayes，非 robust 版）
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats, special, optimize

d = pd.read_excel("20260326_DYL-Acetyl_peptides_OS_更新版.xlsx", sheet_name=0)
samples = ["5_DYL-Con", "5_DYL-OS", "6_DYL-Con", "6_DYL-OS"]
x = d.iloc[:, 50:54].astype(float); assert list(x.columns) == ["Intensity " + s for s in samples]
x.columns = samples
x.index = d["Gene names"].str.split(";").str[0] + "_K" + d["Positions within proteins"].astype(str).str.split(";").str[0]
y = np.log2(x[(x > 0).all(axis=1)])
y = y - (y.median() - y.median().median())

# MDS
v = y.values.T
D2 = np.array([[np.mean((a - b) ** 2) for b in v] for a in v])
J = np.eye(4) - 0.25
w, V = np.linalg.eigh(-0.5 * J @ D2 @ J)
xy = V[:, ::-1][:, :2] * np.sqrt(w[::-1][:2])
plt.figure(figsize=(6, 5))
for s, p in zip(samples, xy):
    plt.scatter(*p, c="red" if "OS" in s else "blue"); plt.annotate(s, p)
plt.margins(0.2); plt.xlabel("Dim 1"); plt.ylabel("Dim 2"); plt.title("MDS")
plt.tight_layout(); plt.savefig("MDS.png", dpi=180); plt.close()

# 線性模型 ~ batch + group，加上 eBayes 變異收縮
X = np.array([[1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]])
B = np.linalg.lstsq(X, y.values.T, rcond=None)[0]
df = 1
s2 = ((y.values.T - X @ B) ** 2).sum(0) / df
z = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
ev = z.var(ddof=1) - special.polygamma(1, df / 2)
if ev > 0:
    d0 = 2 * optimize.brentq(lambda a: special.polygamma(1, a) - ev, 1e-6, 1e6)
    s02 = np.exp(z.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
    post, dft = (d0 * s02 + df * s2) / (d0 + df), min(df + d0, df * len(s2))
else:
    post, dft = np.full_like(s2, np.exp(z.mean())), df * len(s2)
se = np.sqrt(post * np.linalg.inv(X.T @ X)[2, 2])
p = 2 * stats.t.sf(np.abs(B[2] / se), dft)
res = pd.DataFrame({"logFC": B[2], "AveExpr": y.mean(axis=1).values, "P.Value": p,
                    "adj.P.Val": stats.false_discovery_control(p)}, index=y.index).sort_values("P.Value")
res.to_csv("OS_vs_Con.csv"); print(res.to_string())

# MD plot
plt.figure(figsize=(6.5, 5))
plt.scatter(res.AveExpr, res.logFC, c="black")
for n, r in res.iterrows(): plt.annotate(n, (r.AveExpr, r.logFC), fontsize=8)
plt.axhline(0, c="red", ls="--"); plt.margins(0.15)
plt.xlabel("Average log2 intensity"); plt.ylabel("log2 FC (OS / Con)"); plt.title("MD plot: OS vs Con")
plt.tight_layout(); plt.savefig("MDplot.png", dpi=180); plt.close()

# Heatmap
g = sns.clustermap(y, z_score=0, cmap="bwr", center=0, figsize=(6, 7), method="complete")
g.savefig("heatmap.png", dpi=180)
