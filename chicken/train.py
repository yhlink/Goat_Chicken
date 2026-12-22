from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error
import numpy as np

seed = 10
np.random.seed(seed)
keep_samples = []

with open('keep_samples.txt', 'r') as f:
    lines = f.readlines()
    for line in lines:
        keep_samples.append(line.strip())

chicken_phenotype_dict = {}
with open('chicken_phenotype.txt', 'r', encoding='utf-8') as f:
    lines = f.readlines()
    for line in lines[1:]:
        parts = line.strip().split('\t')
        if len(parts) < 2:
            continue
        sample, phenotype = parts[0], parts[1]
        if sample in keep_samples:
            chicken_phenotype_dict[sample] = float(phenotype)

p = "1e-3"
X, y = [], []
with open(f'chicken_total_egg_production_188d_gwas.p{p}.raw', 'r', encoding='utf-8') as f:
    header = next(f)
    for line in f:
        parts = line.strip().split()
        sample = parts[1]

        if sample not in chicken_phenotype_dict:
            continue

        snps = parts[6:]
        print(sample, len(snps))
        X.append([-1 if s == 'NA' else int(s) for s in snps])
        y.append(chicken_phenotype_dict[sample])

X = np.asarray(X, dtype=np.float32)
y = np.asarray(y, dtype=np.float32)

model = RidgeCV(alphas=[0.1, 1, 10, 100, 1000])

cv = KFold(n_splits=5, shuffle=True, random_state=1)
y_pred = cross_val_predict(model, X, y, cv=cv)

r2 = r2_score(y, y_pred)
rmse = mean_squared_error(y, y_pred) ** 0.5
from scipy.stats import pearsonr
pcc, pval = pearsonr(y, y_pred)

print(f"SNP: {X.shape[1]}")
print(f"R2: {r2:.3f}")
print(f"RMSE: {rmse:.3f}")
print(f"Correlation: {pcc:.3f}")

import matplotlib.pyplot as plt
import seaborn as sns

plt.figure(figsize=(5, 4))

sns.regplot(
    x=y,
    y=y_pred,
    scatter_kws={"s": 35, "alpha": 0.85, "color": "#0072B2"},
    line_kws={"color": "lightgray", "linewidth": 2},
    ci=None
)

plt.xlabel(f"Observed\nModel (R$^2$ = {r2:.2f}, PCC = {pcc:.2f})")
plt.ylabel("Predicted")
plt.title(f"Total egg production 188d (p: {p}, SNP: {X.shape[1]})")

plt.tight_layout()

out = f"Total_egg_production_188d_{p}.png"
plt.savefig(out, dpi=300)
print("Saved:", out)
