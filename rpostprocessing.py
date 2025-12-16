import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from upsetplot import UpSet

# Read the raw GNPS2 file
print("Reading raw GNPS2 file...")
df_raw = pd.read_csv('240903_teadata.csv', 
                     skiprows=4,
                     on_bad_lines='warn',
                     low_memory=False)

# Remove rows where key columns are empty
df_raw = df_raw.dropna(subset=['Average Rt(min)', 'Average Mz'])
print(f"Raw file: {len(df_raw)} valid rows loaded")

# Read the filtered file to get compound list
print("\nReading filtered file...")
df_filtered = pd.read_csv('240903_teadata_filtered.csv', 
                          skiprows=3)

# Extract RT and m/z pairs from filtered file
filter_pairs = set()

# Method 1: Parse from compound name (format: "RT_mz")
for _, row in df_filtered.iterrows():
    try:
        compound = str(row.iloc[0])
        if '_' in compound:
            parts = compound.split('_')
            rt = float(parts[0])
            mz = float(parts[1])
            filter_pairs.add((rt, mz))
    except:
        pass

# Method 2: If no pairs found, try columns directly
if len(filter_pairs) == 0:
    print("Extracting from columns directly...")
    for _, row in df_filtered.iterrows():
        try:
            mz = float(row.iloc[1])  # m/z in second column
            rt = float(row.iloc[2])  # RT in third column
            filter_pairs.add((rt, mz))
        except:
            pass

print(f"Filter pairs: {len(filter_pairs)}")

#print("\nSample filter pairs:")
#for i, (rt, mz) in enumerate(list(filter_pairs)[:5]):
#    print(f"  RT={rt}, m/z={mz}")

# Filter raw dataframe to only include compounds in filtered list
keep = []
matched_count = 0

for i, row in df_raw.iterrows():
    try:
        rt = float(row['Average Rt(min)'])
        mz = float(row['Average Mz'])
        if (rt, mz) in filter_pairs:
            keep.append(i)
            matched_count += 1
            if matched_count <= 5:
                print(f"  Match {matched_count}: RT={rt}, m/z={mz}")
    except:
        continue

df_result = df_raw.loc[keep].copy()
print(f"\nFiltered: {len(df_result)} rows")

# Read stats file
print("\nReading stats file...")
df_stats = pd.read_csv('results_with_CI.csv')
print(f"Stats file: {len(df_stats)} rows loaded")

# Define the factors we care about (excluding Intercept)
factors = ['age', 'typeRipe Puerh','typeRaw Puerh', 'typeYan Cha', 'solventMeOH', 
           'typeBlack', 'typeRed','typeWhite']

# Initialize new columns with empty strings (for coefficient values)
for factor in factors:
    df_result[f'{factor}_coef'] = ''

# Initialize special columns
df_result['tea_type_effects'] = ''  # For combined tea type effects

# Process stats for each compound
print("\nProcessing statistics...")
for compound in df_stats['Compound'].unique():
    # Get RT and m/z from compound name
    try:
        parts = compound.split('_')
        rt_compound = float(parts[0])
        mz_compound = float(parts[1])
    except:
        print(f"Warning: Could not parse compound name: {compound}")
        continue
    
    # Find matching row in result dataframe
    matching_rows = df_result[
        (df_result['Average Rt(min)'] == rt_compound) & 
        (df_result['Average Mz'] == mz_compound)
    ]
    
    if matching_rows.empty:
        continue
    
    # Get all stats for this compound
    compound_stats = df_stats[df_stats['Compound'] == compound]
    tea_type_effects = []
    for _, stat_row in compound_stats.iterrows():
        term = stat_row['term']
        
        # Skip intercepts
        if term == '(Intercept)':
            continue

        if term not in factors:
            continue
        
        # Check if significant at p < 0.05
        p_value = stat_row['fdr_pvalue']
        if p_value < 0.05:
            estimate = stat_row['estimate']
            
            # Determine sign for tea type effects
            if estimate > 0:
                sign = '+'
            else:
                sign = '-'
            
            # Store the coefficient value in the appropriate column
            df_result.loc[matching_rows.index, f'{term}_coef'] = estimate
            
            # Collect tea type effects (all type* terms)
            if term.startswith('type'):
                tea_name = term.replace('type', '')
                tea_type_effects.append(f"{sign}{tea_name}")
            
            #print(f"  {compound} - {term}: coef={estimate:.4f} (p={p_value:.4f})")
    
    # Set the combined tea type effects column
    if tea_type_effects:
        # Add a leading space to prevent Excel from treating it as a formula
        combined_effects = ' '.join(tea_type_effects)
        df_result.loc[matching_rows.index, 'tea_type_effects'] = ' ' + combined_effects

# Remove any remaining rows with null values in critical columns
df_result = df_result.dropna(subset=['Average Rt(min)', 'Average Mz'])

print(f"\nFinal result: {len(df_result)} rows")

# Save with original headers
print("\nSaving output file...")
with open('240903_teadata.csv', 'r') as f:
    headers = f.readlines()[:4]

with open('240903_teadata_gnps_with_stats.csv', 'w', newline='') as f:
    # Write headers
    for h in headers:
        f.write(h)
    df_result.to_csv(f, index=False, lineterminator='\n')

print("Saved: 240903_teadata_gnps_with_stats.csv")

# Create a second CSV with just Alignment ID and tea_type_effects (without 'unk')
print("\nCreating simplified export...")
df_simple = df_result[['Alignment ID', 'tea_type_effects']].copy()

# Remove 'unk' from tea_type_effects
def remove_unk(effects_str):
    if effects_str == '' or pd.isna(effects_str):
        return effects_str
    # Split by spaces, filter out entries containing 'unk', rejoin
    effects_list = effects_str.split()
    filtered = [e for e in effects_list if 'unk' not in e.lower()]
    return ' '.join(filtered) if filtered else ''

df_simple['tea_type_effects'] = df_simple['tea_type_effects'].apply(remove_unk)

# Save the simplified version
df_simple.to_csv('240903_teadata_tea_effects_only.csv', index=False)
print("Saved: 240903_teadata_tea_effects_only.csv")



# Show sample of results
print("\nSample of results (first 10 rows with stats):")
# Select rows that have at least one non-empty stat column
stat_cols = [f'{factor}_coef' for factor in factors if f'{factor}_coef' in df_result.columns]
stat_cols.append('tea_type_effects')
has_stats = df_result[stat_cols].apply(lambda x: (x != '').any(), axis=1)
sample_df = df_result[has_stats][['Average Rt(min)', 'Average Mz', 'Metabolite name', 'tea_type_effects'] + [f'{factor}_coef' for factor in factors if f'{factor}_coef' in df_result.columns]].head(10)
print(sample_df.to_string(index=False))



# Create UpSet plots and correlation analysis
print("\nCreating UpSet plots.")
# Define factors to exclude from the reduced UpSet plot
exclude_factors = ['solventMeOH']  # Add any factors you want to exclude here

# full upset plot (all factors)
print("\nCreating FULL UpSet plot with all factors...")
upset_data_full = pd.DataFrame(index=df_result.index)

# Add binary columns for each factor
for factor in factors:
    coef_col = f'{factor}_coef'
    if coef_col in df_result.columns:
        upset_data_full[factor] = (df_result[coef_col] != '').astype(int)

# Only include rows that have at least one significant factor
upset_data_full_filtered = upset_data_full[upset_data_full.sum(axis=1) > 0]

print(f"Full UpSet plot: {len(upset_data_full_filtered)} features that are significant in at least one factor")

# Convert to format needed by upsetplot
upset_series_full = upset_data_full_filtered.set_index(factors).sum(axis=1)

# Create the full UpSet plot
fig = plt.figure(figsize=(14, 8))
upset = UpSet(upset_series_full, 
              subset_size='count',
              show_counts=True,
              sort_by='cardinality',
              sort_categories_by='cardinality')
upset.plot(fig=fig)
plt.suptitle('Overlap of Significant Features Across ALL Factors', fontsize=16, y=0.98)
plt.tight_layout()
plt.savefig('upset_plot_significant_features_FULL.png', dpi=300, bbox_inches='tight')
print("Saved: upset_plot_significant_features_FULL.png")
plt.close()

# reduced (excluding specified factors)
upset_factors = [f for f in factors if f not in exclude_factors]

upset_data_reduced = pd.DataFrame(index=df_result.index)

# Add binary columns for non-excluded factors
for factor in upset_factors:
    coef_col = f'{factor}_coef'
    if coef_col in df_result.columns:
        upset_data_reduced[factor] = (df_result[coef_col] != '').astype(int)

# Only include rows that have at least one significant factor
upset_data_reduced_filtered = upset_data_reduced[upset_data_reduced.sum(axis=1) > 0]


# Convert to format needed by upsetplot
upset_series_reduced = upset_data_reduced_filtered.set_index(upset_factors).sum(axis=1)

# Create the reduced UpSet plot
fig = plt.figure(figsize=(14, 8))
upset = UpSet(upset_series_reduced, 
              subset_size='count',
              show_counts=True,
              sort_by='cardinality',
              sort_categories_by='cardinality')
upset.plot(fig=fig)
plt.suptitle(f'Overlap of Significant Features (Excluding: {", ".join(exclude_factors)})', 
             fontsize=16, y=0.98)
plt.tight_layout()
plt.savefig('upset_plot_significant_features_REDUCED.png', dpi=300, bbox_inches='tight')
print("Saved: upset_plot_significant_features_REDUCED.png")
plt.close()


# Create Jaccard similarity matrix
print("\nCreating Jaccard similarity matrix...")

import seaborn as sns

# Use the reduced factor list for correlation analysis
correlation_data = pd.DataFrame(index=df_result.index)
for factor in upset_factors:
    coef_col = f'{factor}_coef'
    if coef_col in df_result.columns:
        correlation_data[factor] = (df_result[coef_col] != '').astype(int)

# Calculate Jaccard Similarity Matrix
print("Calculating Jaccard similarity...")
n_factors = len(upset_factors)
jaccard_matrix = np.zeros((n_factors, n_factors))

for i, factor1 in enumerate(upset_factors):
    for j, factor2 in enumerate(upset_factors):
        if i == j:
            jaccard_matrix[i, j] = 1.0
        else:
            # Jaccard = intersection / union
            vec1 = correlation_data[factor1].values
            vec2 = correlation_data[factor2].values
            intersection = np.sum((vec1 == 1) & (vec2 == 1))
            union = np.sum((vec1 == 1) | (vec2 == 1))
            jaccard_matrix[i, j] = intersection / union if union > 0 else 0

jaccard_df = pd.DataFrame(jaccard_matrix, 
                          index=upset_factors, 
                          columns=upset_factors)

# Create Jaccard similarity heatmap
fig, ax = plt.subplots(figsize=(12, 10))
sns.heatmap(jaccard_df, annot=True, fmt='.3f', cmap='rocket', 
            vmin=0, vmax=1, center=0.5,
            square=True, ax=ax, 
            cbar_kws={'label': 'Jaccard Similarity'})
ax.set_xlabel('')
ax.set_ylabel('')

plt.tight_layout()
plt.savefig('jaccard_similarity_matrix.png', dpi=300, bbox_inches='tight')
print("Saved: jaccard_similarity_matrix.png")
plt.close()

# Print numerical summary
print("\nJaccard Similarity Summary (off-diagonal values):")
for i, factor1 in enumerate(upset_factors):
    for j, factor2 in enumerate(upset_factors):
        if i < j:  # Only upper triangle to avoid duplicates
            print(f"  {factor1} <-> {factor2}: {jaccard_matrix[i, j]:.3f}")

print("\nCorrelation matrix analysis complete")