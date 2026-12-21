import pandas as pd 
from scipy import stats
#read the methylation table 
df = pd.read_csv("GSE21282_series_matrix.txt",sep="\t",comment="!",index_col=0)
# get the sample titles from the metadata
titles =[]
with open("GSE21282_series_matrix.txt","r",encoding="utf-8",errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            parts = line.split("\t")[1:]
            for p in parts :
                clean_title = p.strip().strip('"')
                titles.append(clean_title)
            break
# separate column names into PTSD patients vs healthy controls
affected_cols = []
unaffected_cols = []
for i in range(len(titles)):
    if "PTSD_affected" in titles[i]:
        affected_cols.append(df.columns[i])
    else:
        unaffected_cols.append(df.columns[i])
print("number of PTSD patients:", len(affected_cols))
print("number of healthy controls:", len(unaffected_cols))
# calculate means, difference (Delta Beta), and T-test P-value
ptsd_data = df[affected_cols]
ctrl_data = df[unaffected_cols]
mean_ptsd = ptsd_data.mean(axis=1)
mean_ctrl = ctrl_data.mean(axis=1)
delta_beta =mean_ptsd - mean_ctrl
t_stat, p_vals = stats.ttest_ind(ptsd_data, ctrl_data , axis=1, nan_policy="omit", equal_var= False)
#the results in a new table 
results = pd.DataFrame({
    "ID" : df.index,
    "Mean_PTSD" : mean_ptsd,
    "Mean_control" : mean_ctrl,
    "Delta_Beta" : delta_beta,
    "P_value" : p_vals  
})

# merging with Gene symbols from GPL8490
gpl = pd.read_csv("GPL8490-65.txt", sep="\t", comment="#", low_memory= False)
gpl_clean = gpl[["ID", "Symbol", "Chr", "Product"]].dropna(subset=["Symbol"])
final_df = pd.merge(results, gpl_clean, on="ID")
final_df = final_df.sort_values(by="P_value")
#save to csv and print top 15 genes 
final_df.to_csv("ptsd_methylation_results.csv", index = False)
print("\nTop 15 differentially methylated genes in PTSD")
print(final_df[["ID", "Symbol", "Chr", "Delta_Beta", "P_value"]].head(15).to_string(index = False))