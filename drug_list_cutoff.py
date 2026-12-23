import pandas as pd
import functools as ft
import math

def intersect(file_names, percentage, model_names, drug_column_name):
    dfs_percentage = []
    
    for i in range(len(file_names)):
        df = pd.read_csv(file_names[i])
        percent = math.floor(len(df)*percentage)
        top_percent = df.iloc[:percent]
        top_percent.to_csv(f"top_{percentage}%_ranked_{model_names[i]}.csv", index=False)
        dfs_percentage.append(top_percent)

    shared_entries = ft.reduce(lambda left, right: pd.merge(left, right, on=drug_column_name, how='inner'), dfs_percentage)

    shared_entries.to_csv(f"top_{percentage}%_ranked_shared.csv", index=False)
