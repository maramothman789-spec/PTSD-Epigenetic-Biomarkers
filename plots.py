import pandas as pd 
import numpy as np 
import matplotlib.pyplot as plt
#read the results
res = pd.read_csv("ptsd_methylation_results.csv")
#calculating the -log10(p-value) for the y-axis
res["log10_p"] = -np.log10(res["P_value"])
#1 figure
plt.figure(figsize=(8,6))
plt.scatter(res["Delta_Beta"], res["log10_p"], color="gray", alpha=0.5, s=15)
top6 = res.head(6)
plt.scatter(top6["Delta_Beta"], top6["log10_p"], color="red", s=40)
for i,row in top6.iterrows():
    plt.text(row["Delta_Beta"], row["log10_p"] + 0.08, row["Symbol"], fontsize=9, fontweight="bold")
#titles
plt.title("Epigenetic Changes in PTSD (volcano plot)", fontsize= 12, fontweight="bold")
plt.xlabel("Delta_Beta (PTSD - controls)")
plt.ylabel("-log10(P-value)")
plt.tight_layout()
plt.savefig("volcano_plot.png", dpi=300)

print("volcano plot saved ")