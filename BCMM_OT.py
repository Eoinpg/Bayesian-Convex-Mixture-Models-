import numpy as np
import matplotlib.pyplot as plt
import ot   # POT library
import pandas as pd
import matplotlib.colors as mcolors

# ----------------------------
# Step 1: Import Data
# ----------------------------
data = pd.read_csv("C:\\Users\\eoinp\\OneDrive\\Documents\\data_points.csv").to_numpy()
exemplars = (
    pd.read_csv("C:\\Users\\eoinp\\OneDrive\\Documents\\exemplars.csv")
    .to_numpy()
    .flatten()
    .astype(int)
)

plt.figure(figsize=(8, 6))
plt.scatter(data[:, 0], data[:, 1], label='Data', color='grey', alpha=0.6)
plt.xlabel("")
plt.ylabel("")
plt.legend()
plt.show()

# ----------------------------
# Step 2: Plot Exemplars
# ----------------------------
plt.figure(figsize=(8, 6))
plt.scatter(data[:, 0], data[:, 1], label='Data', color='grey', alpha=0.6)
plt.scatter(
    data[exemplars - 1, 0],
    data[exemplars - 1, 1],
    label='Exemplars',
    color='red',
    s=200,
    marker='+'
)
plt.xlabel("")
plt.ylabel("")
plt.legend()
plt.show()

# ----------------------------
# Step 3: Compute Cost Matrix
# ----------------------------
C_matrix = ot.dist(data, data[exemplars - 1], metric='euclidean')

# ----------------------------
# Step 4: Define Weight Distributions
# ----------------------------
n = data.shape[0]
m = exemplars.shape[0]

a = np.ones(n) / n

exemplar_weights_df = pd.read_csv(
    "C:\\Users\\eoinp\\OneDrive\\Documents\\selected_exemplar_weights.csv"
)
b = exemplar_weights_df['NormalisedWeight'].values

# ----------------------------
# Step 5: Solve the Optimal Transport Problem
# ----------------------------
P = ot.emd(a, b, C_matrix)

# ----------------------------
# Step 6: Extract Hard Clustering Assignment
# ----------------------------
assignments = np.argmax(P, axis=1)

# ----------------------------
# Step 7: Plot the Clustering Results
# ----------------------------
cluster_colors = [
    'blue', 'green', 'yellow', 'magenta', 'purple',
    'black', 'cyan', 'red'
]

plt.figure(figsize=(8, 6))
for i in range(m):
    idx = np.where(assignments == i)[0]
    plt.scatter(
        data[idx, 0], data[idx, 1],
        color=cluster_colors[i % len(cluster_colors)],
        label=f'Cluster {i+1}',
        alpha=0.6
    )

plt.scatter(
    data[exemplars - 1, 0],
    data[exemplars - 1, 1],
    color='red',
    label='Exemplars',
    s=200,
    marker='+'
)

plt.xlabel("")
plt.ylabel("")
plt.legend()
plt.show()
