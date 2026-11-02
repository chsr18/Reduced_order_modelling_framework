# -*- coding: utf-8 -*-
"""
Created on Tue Nov 25 03:06:42 2025

@author: chsr1
"""

import pandas as pd
import matplotlib.pyplot as plt

# === 1. Load the Excel file ===
file_path = "moment_curvature1.xlsx"    # <-- put the file in same folder or give full path
df = pd.read_excel(file_path, sheet_name=0)

# === 2. Identify numeric columns and form 4 pairs ===
numeric_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
print("Numeric columns found:", numeric_cols)

# Example for Option A structure:
# [Curv1, Mom1, Curv2, Mom2, Curv3, Mom3, Curv4, Mom4]
pairs = []
for i in range(0, min(len(numeric_cols), 8), 2):
    pairs.append((numeric_cols[i], numeric_cols[i+1]))

print("Detected pairs:", pairs)

# === 3. Plotting ===
plt.figure(figsize=(9,6))

colors = ['b', 'r', 'g', 'm']  # 4 colors

for idx, (curv_col, mom_col) in enumerate(pairs):
    curvature = pd.to_numeric(df[curv_col], errors='coerce').dropna()
    moment    = pd.to_numeric(df[mom_col], errors='coerce').dropna()

    n = min(len(curvature), len(moment))
    curvature = curvature.iloc[:n]
    moment    = (moment.iloc[:n])

    plt.plot(curvature, moment,
             label=f" curve{idx+1}: {curv_col} vs {mom_col}",
             color=colors[idx], linewidth=2)

plt.xlabel("Curvature (1/mm)")
plt.ylabel("Moment (kN-mm)")
plt.title("Moment–Curvature Comparison ")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()

