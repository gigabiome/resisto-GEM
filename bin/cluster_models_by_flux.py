#!/usr/bin/env python3
"""
Cluster models based on flux distributions using PCA.
Outputs results as CSV and generates HTML visualization.
"""

import json
import numpy as np
import pandas as pd
from pathlib import Path

# Paths
FLUXES_DIR = Path("results/fba_simulations/flux_distributions")
OUTPUT_DIR = Path("results/fba_simulations")

# Load all flux distributions
print("Loading flux distributions...")
flux_data = {}
model_ids = []
all_reactions = set()

for flux_file in sorted(FLUXES_DIR.glob("*_fluxes.json")):
    model_id = flux_file.stem.replace("_fluxes", "")
    model_ids.append(model_id)
    
    with open(flux_file) as f:
        model_fluxes = json.load(f)
    
    # Use minimal medium diet (unrestricted growth) for clustering
    diet_name = "Minimal_medium"
    if diet_name in model_fluxes:
        fluxes = model_fluxes[diet_name]["fluxes"]
        flux_data[model_id] = fluxes
        all_reactions.update(fluxes.keys())

print(f"Loaded {len(flux_data)} models")
print(f"Total reactions: {len(all_reactions)}")

# Create feature matrix (models × reactions)
reactions_list = sorted(all_reactions)
feature_matrix = np.zeros((len(model_ids), len(reactions_list)))

for i, model_id in enumerate(model_ids):
    fluxes = flux_data[model_id]
    for j, rxn_id in enumerate(reactions_list):
        feature_matrix[i, j] = fluxes.get(rxn_id, 0.0)

print(f"Feature matrix shape: {feature_matrix.shape}")

# Standardize features
print("Standardizing features...")
mean = feature_matrix.mean(axis=0)
std = feature_matrix.std(axis=0)
std[std == 0] = 1
features_scaled = (feature_matrix - mean) / std

# Apply PCA manually (2 components)
print("Computing PCA...")
X_centered = features_scaled - features_scaled.mean(axis=0)
cov_matrix = np.cov(X_centered.T)
eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)
idx = np.argsort(eigenvalues)[::-1]
eigenvalues = eigenvalues[idx]
eigenvectors = eigenvectors[:, idx]

pca_results = X_centered @ eigenvectors[:, :2]
explained_var = eigenvalues[:2] / eigenvalues.sum() * 100

print(f"PCA results shape: {pca_results.shape}")
print(f"Explained variance: PC1={explained_var[0]:.1f}%, PC2={explained_var[1]:.1f}%")

# Extract species from model ID
def get_species_from_model_id(model_id):
    parts = model_id.split('.')
    if len(parts) >= 1:
        prefix = parts[0]
        species_map = {
            '1280': 'Escherichia_coli',
            '1352': 'Klebsiella_pneumoniae',
        }
        return species_map.get(prefix, prefix)
    return "unknown"

# Create dataframe
species_list = [get_species_from_model_id(mid) for mid in model_ids]
results_df = pd.DataFrame({
    'model_id': model_ids,
    'species': species_list,
    'pc1': pca_results[:, 0],
    'pc2': pca_results[:, 1]
})

print(f"\nModels by species:")
print(results_df['species'].value_counts())

# Save results CSV
results_file = OUTPUT_DIR / "cluster_results.csv"
results_df.to_csv(results_file, index=False)
print(f"\nResults saved to: {results_file}")

# Define colors for species
species_unique = sorted(results_df['species'].unique())
colors_hex = ['#FF6B6B', '#4ECDC4', '#45B7D1', '#FFA07A', '#98D8C8', '#F7DC6F']
species_colors = {sp: colors_hex[i % len(colors_hex)] for i, sp in enumerate(species_unique)}

# Create HTML visualization
html_content = f"""
<!DOCTYPE html>
<html>
<head>
    <title>Model Flux Distribution Clustering</title>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/plotly.js/2.26.0/plotly.min.js"></script>
    <style>
        body {{
            font-family: Arial, sans-serif;
            margin: 0;
            padding: 20px;
            background-color: #f5f5f5;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            background-color: white;
            padding: 20px;
            border-radius: 8px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #333;
            text-align: center;
        }}
        #plot {{
            width: 100%;
            height: 700px;
        }}
        .stats {{
            margin-top: 20px;
            padding: 15px;
            background-color: #f9f9f9;
            border-radius: 5px;
        }}
        .species-list {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 10px;
            margin-top: 10px;
        }}
        .species-item {{
            padding: 10px;
            border-left: 4px solid;
            background-color: #fafafa;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin-top: 10px;
        }}
        th, td {{
            padding: 8px;
            text-align: left;
            border-bottom: 1px solid #ddd;
        }}
        th {{
            background-color: #f0f0f0;
            font-weight: bold;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>Model Clustering by Flux Distribution</h1>
        <p style="text-align: center; color: #666;">
            PCA-based dimensionality reduction of 1,725 metabolic reactions<br>
            Explained variance: PC1 = {explained_var[0]:.1f}%, PC2 = {explained_var[1]:.1f}%
        </p>
        <div id="plot"></div>
        
        <div class="stats">
            <h2>Summary Statistics</h2>
            <p><strong>Total models:</strong> {len(results_df)}</p>
            <p><strong>Unique species:</strong> {len(species_unique)}</p>
            <p><strong>Total reactions analyzed:</strong> {len(all_reactions)}</p>
            
            <h3>Species Distribution</h3>
            <div class="species-list">
"""

for species in species_unique:
    count = len(results_df[results_df['species'] == species])
    color = species_colors[species]
    html_content += f"""
                <div class="species-item" style="border-left-color: {color}">
                    <strong>{species}</strong><br>
                    {count} models
                </div>
"""

html_content += """
            </div>
            
            <h3>Model Coordinates</h3>
            <table>
                <tr>
                    <th>Model ID</th>
                    <th>Species</th>
                    <th>PC1</th>
                    <th>PC2</th>
                </tr>
"""

for _, row in results_df.iterrows():
    html_content += f"""
                <tr>
                    <td><strong>{row['model_id']}</strong></td>
                    <td>{row['species']}</td>
                    <td>{row['pc1']:.3f}</td>
                    <td>{row['pc2']:.3f}</td>
                </tr>
"""

html_content += """
            </table>
        </div>
    </div>
    
    <script>
        // Data for plotting
        const data = [
"""

for species in species_unique:
    mask = results_df['species'] == species
    subset = results_df[mask]
    color = species_colors[species]
    
    pc1_vals = subset['pc1'].tolist()
    pc2_vals = subset['pc2'].tolist()
    hover_text = subset['model_id'].tolist()
    
    html_content += f"""
            {{
                x: {pc1_vals},
                y: {pc2_vals},
                mode: 'markers+text',
                type: 'scatter',
                name: '{species}',
                marker: {{
                    size: 12,
                    color: '{color}',
                    line: {{
                        color: 'black',
                        width: 1
                    }}
                }},
                text: {hover_text},
                textposition: 'top center',
                textfont: {{
                    size: 10
                }},
                hovertemplate: '<b>%{{text}}</b><br>PC1: %{{x:.3f}}<br>PC2: %{{y:.3f}}<extra></extra>'
            }},
"""

html_content += """
        ];
        
        const layout = {
            title: 'Model Clustering by Flux Distribution (PCA)',
            xaxis: { title: 'PC1 (%s)' },
            yaxis: { title: 'PC2 (%s)' },
            plot_bgcolor: '#f9f9f9',
            paper_bgcolor: 'white',
            hovermode: 'closest',
            showlegend: true,
            legend: {
                x: 1.02,
                y: 1,
                xanchor: 'left',
                yanchor: 'top'
            }
        };
        
        layout.xaxis.title = 'PC1 (%.1f%% variance)';
        layout.yaxis.title = 'PC2 (%.1f%% variance)';
        layout.xaxis.title = layout.xaxis.title.replace('%.1f%%', '%s');
        layout.yaxis.title = layout.yaxis.title.replace('%.1f%%', '%s');
        
        Plotly.newPlot('plot', data, layout, {responsive: true});
    </script>
</body>
</html>
""" % (explained_var[0], explained_var[1])

# Save HTML
html_file = OUTPUT_DIR / "cluster_visualization.html"
with open(html_file, 'w') as f:
    f.write(html_content)

print(f"HTML visualization saved to: {html_file}")

# Print summary
print("\n" + "="*80)
print("CLUSTERING SUMMARY")
print("="*80)
print(f"\nTotal models: {len(results_df)}")
print(f"Unique species: {len(species_unique)}")
print(f"\nSpecies distribution:")
for species in species_unique:
    count = len(results_df[results_df['species'] == species])
    print(f"  {species:30s}: {count:3d} models")
print("="*80)
