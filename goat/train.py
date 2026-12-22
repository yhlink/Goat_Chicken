import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error


GWAS_P = "1e-3"

trait_cols = [
    "chest_girth",
    "height",
    "length",
    "widthofpinbones",
]

pheno = pd.read_csv(
    "phenotypes.txt",
    sep=r"\s+",
    header=None,
    names=[
        "FID",
        "IID",
        "chest_girth",
        "height",
        "length",
        "widthofpinbones",
    ],
)

cv = KFold(
    n_splits=5,
    shuffle=True,
    random_state=1
)

results = []


for col in trait_cols:
    print(f"\n{'=' * 70}")
    print(f"Processing trait: {col}")

    genotype_file = f"{col}.p{GWAS_P}.raw"
    geno = pd.read_csv(genotype_file, sep=r"\s+")

    print(f"Genotype file: {genotype_file}")
    print(f"Genotype samples: {geno.shape[0]}")
    print(f"Genotype columns: {geno.shape[1]}")

    df = geno.merge(pheno[["FID", "IID", col]], on=["FID", "IID"], how="inner")

    snp_cols = [
        c for c in geno.columns
        if c not in ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"]
    ]
    X = df[snp_cols].copy()
    X = X.apply(pd.to_numeric, errors="coerce")
    X = X.fillna(X.mean())

    y = pd.to_numeric(df[col], errors="coerce")
    valid_mask = y.notna()

    X = X.loc[valid_mask]
    y = y.loc[valid_mask]

    if len(X) < 5:
        print(f"Skip {col}: valid sample size is less than 5.")
        continue

    if X.shape[1] == 0:
        print(f"Skip {col}: no SNP features found.")
        continue

    model = RidgeCV(alphas=[0.1, 1, 10, 100, 1000])

    y_pred = cross_val_predict(
        model,
        X,
        y,
        cv=cv
    )

    r2 = r2_score(y, y_pred)
    mse = mean_squared_error(y, y_pred)
    rmse = np.sqrt(mse)
    r, p_value = stats.pearsonr(y, y_pred)

    print(f"Samples: {X.shape[0]}")
    print(f"SNP: {X.shape[1]}")
    print(f"R2: {r2:.3f}")
    print(f"RMSE: {rmse:.3f}")
    print(f"Correlation: {r:.3f}")
    print(f"P value: {p_value:.3g}")

    results.append({
        "trait": col,
        "gwas_threshold": f"p < {GWAS_P}",
        "samples": X.shape[0],
        "snps": X.shape[1],
        "r2": r2,
        "rmse": rmse,
        "pearson_r": r,
        "pearson_p": p_value,
    })

    plt.figure(figsize=(10, 9))

    sns.scatterplot(
        x=y,
        y=y_pred,
        color="#6495ED",
        alpha=0.7,
        s=40
    )

    sns.regplot(
        x=y,
        y=y_pred,
        color="#FF4500",
        line_kws={"lw": 2.5},
        scatter=False,
        ci=95
    )

    plt.text(
        0.05,
        0.95,
        f"Pearson R = {r:.3f} (p={p_value:.3g})",
        fontsize=14,
        fontweight="bold",
        color="black",
        transform=plt.gca().transAxes
    )

    plt.xlabel(
        "True Value",
        fontsize=14,
        labelpad=10,
        fontweight="medium"
    )

    plt.ylabel(
        "Predicted Value",
        fontsize=14,
        labelpad=10,
        fontweight="medium"
    )

    plt.title(
        f"Correlation between Predicted and True Values of Goat {col}",
        fontsize=16,
        fontweight="bold",
        pad=20
    )

    plt.grid(alpha=0.3, linestyle="--", color="gray")
    plt.tight_layout()

    figure_file = f"pearsonr_correlation_ridge_{col}.png"
    plt.savefig(figure_file, dpi=200, bbox_inches="tight")
    plt.close()

    print(f"Saved figure: {figure_file}")
