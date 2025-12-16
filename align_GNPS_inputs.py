import pandas as pd
import re

# File paths
csv_file = '240903_teadata_gnps_with_stats.csv'  # Filtered CSV from previous script
mgf_input_file = 'tea.mgf'                        # Original MGF file
mgf_output_file = 'teafrag_aligned.mgf'              # Filtered MGF output
csv_output_file = '240903_teadata_gnps_with_stats_aligned.csv'  # CSV with new IDs

# Tolerances for matching
rt_tolerance = 0.01  # RT tolerance in minutes
mz_tolerance = 0.01  # m/z tolerance in Da

print("=" * 60)
print("MGF Filtering and Alignment ID Reassignment")
print("=" * 60)

#READ THE FILTERED CSV
print("\n1. Reading filtered CSV file")
df_filtered = pd.read_csv(csv_file, skiprows=4)

# Remove any rows where key columns are empty
df_filtered = df_filtered.dropna(subset=['Average Rt(min)', 'Average Mz'])
print(f"Loaded {len(df_filtered)} compounds from filtered CSV")

df_filtered['Average Rt(min)'] = pd.to_numeric(df_filtered['Average Rt(min)'], errors='coerce')
df_filtered['Average Mz'] = pd.to_numeric(df_filtered['Average Mz'], errors='coerce')

# ===== STEP 2: ASSIGN NEW SEQUENTIAL ALIGNMENT IDS =====
print("\n2. Assigning new sequential Alignment IDs")
# Store the original alignment ID for reference if needed
df_filtered['Original_Alignment_ID'] = df_filtered['Alignment ID']
df_filtered['Alignment ID'] = range(1, len(df_filtered) + 1)
print(f"Assigned new IDs from 1 to {len(df_filtered)}")

filtered_compounds = set()
rt_mz_to_new_id = {}  # Map (RT, m/z) to new alignment ID

for _, row in df_filtered.iterrows():
    rt = row['Average Rt(min)']
    mz = row['Average Mz']
    new_id = row['Alignment ID']
    
    if pd.notna(rt) and pd.notna(mz):
        # Store with some rounding to handle floating point issues
        key = (round(rt, 5), round(mz, 5))
        filtered_compounds.add(key)
        rt_mz_to_new_id[key] = new_id

print(f"found {len(filtered_compounds)} unique compounds")

# ===== SAVE UPDATED CSV WITH NEW IDS =====
print("\n3. Saving CSV with new Alignment IDs")
with open(csv_file, 'r') as f:
    headers = f.readlines()[:4]

# Save with new alignment IDs
with open(csv_output_file, 'w', newline='') as f:
    for h in headers:
        f.write(h)
    df_filtered.to_csv(f, index=False, lineterminator='\n')

print(f"Saved updated CSV to: {csv_output_file}")

# ===== PARSE AND FILTER MGF FILE =====
print("\n4. Processing MGF file")

def parse_mgf_entry(entry_lines):
    """Parse a single MGF entry and extract key information."""
    entry_data = {}
    peaks = []
    in_peaks = False
    
    for line in entry_lines:
        line = line.strip()
        
        if line.startswith('TITLE='):
            entry_data['title'] = line[6:]
            # Try to extract PEAKID if present
            match = re.search(r'PEAKID=(\d+)', line)
            if match:
                entry_data['original_peakid'] = int(match.group(1))
        
        elif line.startswith('PEPMASS='):
            entry_data['pepmass'] = float(line[8:])
        
        elif line.startswith('RTINMINUTES='):
            entry_data['rt'] = float(line[12:])
        
        elif line.startswith('ION='):
            entry_data['ion'] = line[4:]
        
        elif line.startswith('CHARGE='):
            entry_data['charge'] = line[7:]
        
        elif line.startswith('Num Peaks:'):
            in_peaks = True
            entry_data['num_peaks'] = line
        
        elif in_peaks and line and not line.startswith('END IONS'):
            peaks.append(line)
    
    entry_data['peaks'] = peaks
    return entry_data

def find_matching_compound(rt, mz, filtered_compounds, rt_tol, mz_tol):
    """Find if an MGF entry matches any filtered compound."""
    # Round to handle floating point
    rt_rounded = round(rt, 5)
    mz_rounded = round(mz, 5)
    
    # Check exact match first (after rounding)
    if (rt_rounded, mz_rounded) in filtered_compounds:
        return (rt_rounded, mz_rounded)
    
    # Check with tolerance
    for (comp_rt, comp_mz) in filtered_compounds:
        if abs(comp_rt - rt_rounded) <= rt_tol and abs(comp_mz - mz_rounded) <= mz_tol:
            return (comp_rt, comp_mz)
    
    return None

def update_mgf_title(title, new_id):
    """Update the PEAKID in the title with the new alignment ID."""
    # Replace existing PEAKID
    title_updated = re.sub(r'PEAKID=\d+', f'PEAKID={new_id}', title)
    
    # If no PEAKID found, add it
    if 'PEAKID=' not in title_updated:
        # Add before |ISOTOPE if present, otherwise at the end
        if '|ISOTOPE=' in title_updated:
            title_updated = title_updated.replace('|ISOTOPE=', f'|PEAKID={new_id}|ISOTOPE=')
        else:
            title_updated = f"{title_updated}|PEAKID={new_id}"
    
    return title_updated

# Read and process MGF file
print("   Reading MGF entries...")
matched_entries = []
total_entries = 0
matched_count = 0
unmatched_rts = []

with open(mgf_input_file, 'r') as f:
    current_entry = []
    
    for line in f:
        if line.strip() == 'BEGIN IONS':
            if current_entry:  # Process previous entry if exists
                total_entries += 1
                entry_data = parse_mgf_entry(current_entry)
                
                if 'rt' in entry_data and 'pepmass' in entry_data:
                    rt = entry_data['rt']
                    mz = entry_data['pepmass']
                    
                    match_key = find_matching_compound(rt, mz, filtered_compounds, rt_tolerance, mz_tolerance)
                    if match_key:
                        matched_count += 1
                        new_id = rt_mz_to_new_id[match_key]
                        
                        # Update the entry with new ID
                        entry_data['new_id'] = new_id
                        entry_data['match_key'] = match_key
                        matched_entries.append((entry_data, current_entry))
                        
                        if matched_count <= 5:
                            print(f"      Match {matched_count}: RT={rt:.3f}, m/z={mz:.5f} → New ID={new_id}")
                    else:
                        unmatched_rts.append((rt, mz))
                
                current_entry = []
            
            current_entry.append(line)
        
        elif line.strip() == 'END IONS':
            current_entry.append(line)
        
        elif current_entry:  # We're inside an entry
            current_entry.append(line)
    
    # Process last entry
    if current_entry:
        total_entries += 1
        entry_data = parse_mgf_entry(current_entry)
        
        if 'rt' in entry_data and 'pepmass' in entry_data:
            rt = entry_data['rt']
            mz = entry_data['pepmass']
            
            match_key = find_matching_compound(rt, mz, filtered_compounds, rt_tolerance, mz_tolerance)
            
            if match_key:
                matched_count += 1
                new_id = rt_mz_to_new_id[match_key]
                entry_data['new_id'] = new_id
                entry_data['match_key'] = match_key
                matched_entries.append((entry_data, current_entry))

print(f"Processed {total_entries} total MGF entries")
print(f"Matched {matched_count} entries to filtered compounds")
print(f"Filtered out {total_entries - matched_count} entries")

# ===== WRITE FILTERED MGF FILE =====
print("\n5. Writing filtered MGF file...")

# Sort matched entries by new alignment ID to maintain order
matched_entries.sort(key=lambda x: x[0]['new_id'])

with open(mgf_output_file, 'w') as f:
    for entry_data, original_lines in matched_entries:
        new_id = entry_data['new_id']
        
        # Write the entry with updated PEAKID
        for line in original_lines:
            line = line.rstrip('\n')
            
            # Update the TITLE line with new PEAKID
            if line.startswith('TITLE='):
                line = 'TITLE=' + update_mgf_title(line[6:], new_id)
            
            f.write(line + '\n')
        
        f.write('\n')  # Add blank line between entries

print(f"Wrote {len(matched_entries)} filtered entries to: {mgf_output_file}")

# ===== STEP 6: VERIFICATION AND SUMMARY =====
print("\n" + "=" * 60)
print("SUMMARY")
print("=" * 60)
print(f"CSV compounds: {len(df_filtered)}")
print(f"MGF total entries: {total_entries}")
print(f"MGF matched entries: {matched_count}")
print(f"MGF filtered out: {total_entries - matched_count}")

# Check for any CSV compounds without MGF matches
mgf_matched_keys = set([e[0]['match_key'] for e in matched_entries])
csv_unmatched = []
for _, row in df_filtered.iterrows():
    rt = row['Average Rt(min)']
    mz = row['Average Mz']
    if pd.notna(rt) and pd.notna(mz):
        key = (round(rt, 5), round(mz, 5))
        if key not in mgf_matched_keys:
            csv_unmatched.append((row['Alignment ID'], rt, mz))

if csv_unmatched:
    print(f"\n⚠ Warning: {len(csv_unmatched)} CSV compounds have no MGF match:")
    for new_id, rt, mz in csv_unmatched[:5]:
        print(f"   - New ID {new_id}: RT={rt:.3f}, m/z={mz:.5f}")
    if len(csv_unmatched) > 5:
        print(f"   ... and {len(csv_unmatched) - 5} more")

# Show sample of new alignment ID mapping
print("\n" + "=" * 60)
print("SAMPLE OF NEW ALIGNMENT ID MAPPING")
print("=" * 60)
sample_df = df_filtered[['Alignment ID', 'Original_Alignment_ID', 'Average Rt(min)', 'Average Mz', 'Metabolite name']].head(10)
print(sample_df.to_string(index=False))

print("\nScript completed successfully!")
print(f"\nOutput files:")
print(f"  - Filtered MGF: {mgf_output_file}")
print(f"  - CSV with new IDs: {csv_output_file}")