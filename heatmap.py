import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

# File paths
files = {
    "COX1": r"C:\Users\parke\OneDrive\Desktop\BIO Project\COX1\figures\Distance Matrix.csv",
    "CYTB": r"C:\Users\parke\OneDrive\Desktop\BIO Project\CYTB\figures\Distance Matrix.csv",
    "RAG1": r"C:\Users\parke\OneDrive\Desktop\BIO Project\RAG1\figures\Distance Matrix.csv",
}

# Output folder
output_dir = r"C:\Users\parke\OneDrive\Desktop\BIO Project\heatmaps"
os.makedirs(output_dir, exist_ok=True)

def load_matrix(path):
    df = pd.read_csv(path, index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    return df

for gene, path in files.items():
    df = load_matrix(path)
    data = df.to_numpy(dtype=float)

    # Mask NaN values so diagonal stays blank
    masked = np.ma.masked_invalid(data)

    # Use only real values for color scale
    real_vals = data[~np.isnan(data)]
    vmin = np.min(real_vals)
    vmax = np.max(real_vals)

    plt.figure(figsize=(7, 6))
    im = plt.imshow(masked, vmin=vmin, vmax=vmax, aspect="equal")

    plt.title(f"{gene} Pairwise Matrix", fontsize=18)
    plt.xticks(range(len(df.columns)), df.columns, rotation=45, ha="right", fontsize=10)
    plt.yticks(range(len(df.index)), df.index, fontsize=10)

    # Add cell values
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if np.isnan(data[i, j]):
                continue
            plt.text(j, i, f"{data[i, j]:.1f}", ha="center", va="center", fontsize=9)

    cbar = plt.colorbar(im, shrink=0.85)
    cbar.set_label("Percent Identity", fontsize=12)  # change if these are true distances

    plt.tight_layout()

    out_path = os.path.join(output_dir, f"{gene}_heatmap.png")
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Saved: {out_path}")