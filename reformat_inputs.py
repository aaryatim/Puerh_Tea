import pandas as pd
import numpy as np
import re
from pathlib import Path


def parse_sample_name(sample_name):
    """
    parse sample name to extract sample ID,tea type, solvent,etc. Note:revise for extensibility
    with other conditions

    Returns
        Dictionary with sample_id, type, solvent, replicate
    """
    sample_str = str(sample_name)
    
    # Remove replicate suffix if present
    sample_base = re.sub(r'_r\d+$', '', sample_str)
    
    rep_match = re.search(r'_r(\d+)$', sample_str)
    replicate = rep_match.group(1) if rep_match else None
    
    id_match = re.match(r'^(\d+)', sample_base)
    sample_id = id_match.group(1) if id_match else None
    
    # Determine solvent (H2O or MeOH)
    solvent = 'H2O' if 'H2O' in sample_base else 'MeOH' if 'MeOH' in sample_base else None
    
    # Extract tea type
    if sample_id and solvent:
        tea_type = sample_base.replace(f'{sample_id}_', '').replace(f'_{solvent}', '')
    else:
        tea_type = None
    
    return {
        'sample_id': sample_id,
        'type': tea_type,
        'solvent': solvent,
        'replicate': replicate,
        'sample_code': sample_base
    }


def read_ms_data_with_replicates(filepath):
    """
    parses rep data
    """    
    # Read with multi-level headers (3 rows)
    df = pd.read_csv(filepath, header=[0, 1, 2])
    
    # Extract compound info columns (first 3)
    compound_info = df.iloc[:, :3].copy()
    compound_info.columns = ['Compound', 'm/z', 'Retention time (min)']
    
    # Extract data columns
    data_cols = df.iloc[:, 3:].copy()
    
    print(f"Loaded {len(df)} compounds with {len(data_cols.columns)} sample columns")
    
    return compound_info, data_cols


def average_technical_replicates(compound_info, data_cols):
    """
    Average technical replicates for each sample.
    """
    print("\nAveraging technical replicates")

    sample_groups = {}
    
    for col in data_cols.columns:
        # Get the column name from the multi-index
        col_name = col[2] if isinstance(col, tuple) else col
        col_str = str(col_name)
        sample_info = parse_sample_name(col_str)
        sample_code = sample_info['sample_code']
        
        if sample_code not in sample_groups:
            sample_groups[sample_code] = []
        sample_groups[sample_code].append(col)
    
    print(f"Found {len(sample_groups)} unique samples")
    averaged_data = pd.DataFrame()
    
    for sample_code, rep_cols in sorted(sample_groups.items()):
        # find mean
        averaged_data[sample_code] = data_cols[rep_cols].mean(axis=1)
    
    result = pd.concat([compound_info, averaged_data], axis=1)
    
    print(f"Created averaged data with {len(averaged_data.columns)} samples")
    
    return result


def add_metadata(df, metadata_file):
    #restore header and metadata    
    metadata = pd.read_csv(metadata_file)
    
    meta_dict = {}
    for _, row in metadata.iterrows():
        sample_code = str(row['Sample_Code'])
        meta_dict[sample_code] = {
            'type': str(row.get('Type', '')) if pd.notna(row.get('Type')) else '',
            'year': str(row.get('Year', '')) if pd.notna(row.get('Year')) else '',
        }
    
    # Create multi-level header
    new_columns = []
    
    for col in df.columns[:3]:
        new_columns.append(col)
    for col in df.columns[3:]:
        sample_info = parse_sample_name(col)
        sample_code = sample_info['sample_code']
        
        # Get metadata if available
        if sample_code in meta_dict:
            meta = meta_dict[sample_code]
            year = meta['year']
            tea_type = meta['type'] if meta['type'] else sample_info['type']
        else:
            year = ''
            tea_type = sample_info['type']
        
        solvent = sample_info['solvent']
        new_columns.append((year, tea_type, solvent, col))
    
    df_with_meta = df.copy()
    df_with_meta.columns = new_columns
    
    print(f"Added metadata to {len(df.columns) - 3} samples")
    return df_with_meta


def save_averaged_data(df, output_file):
    """
    save means of techreps in a format similar to the original multi-level header format.
    """
    print(f"\nSaving averaged data to {output_file}...")
    
    # header
    rows_to_write = []
    row1 = ['', '', '']
    row2 = ['', '', '']
    row3 = list(df.columns[:3])
    
    for col in df.columns[3:]:
        if isinstance(col, tuple) and len(col) == 4:
            year, tea_type, solvent, sample = col
            row1.append(year)
            row2.append(tea_type)
            row3.append(sample)
        else:
            row1.append('')
            row2.append('')
            row3.append(col)
    
    with open(output_file, 'w') as f:
        f.write(','.join([str(x) for x in row1]) + '\n')
        f.write(','.join([str(x) for x in row2]) + '\n')
        f.write(','.join([str(x) for x in row3]) + '\n')
        for idx, row in df.iterrows():
            row_vals = [str(val) for val in row.values]
            f.write(','.join(row_vals) + '\n')


def convert_to_tidy(df, output_file):
    """
    Convert averaged data to tidy format for downstream R processing.
    """  
    compound_cols = df.columns[:3].tolist()
    data_cols = df.columns[3:].tolist()
    tidy_rows = []
    for col in data_cols:
        if isinstance(col, tuple) and len(col) == 4:
            year, tea_type, solvent, sample = col
        else:
            # Fallback parsing
            sample_info = parse_sample_name(col)
            year = ''
            tea_type = sample_info['type']
            solvent = sample_info['solvent']
        
        # Get the data for this sample
        for idx, compound_row in df.iterrows():
            abundance = compound_row[col]
            
            # Skip if abundance is NaN or 0
            if pd.isna(abundance):
                continue
            
            tidy_rows.append({
                'Compound': compound_row[compound_cols[0]],
                'year': year,
                'type': tea_type,
                'solvent': solvent,
                'abundance': float(abundance),
                # tea number, for the random intercept
                'sample_id': parse_sample_name(sample)['sample_id']
            })
    
    # Create dataframe
    df_tidy = pd.DataFrame(tidy_rows)
    df_tidy.to_csv(output_file, index=False)    
    return df_tidy


def main():
    input_file = "240903_teadata_filtered.csv"
    if not Path(input_file).exists():
        input_file = str(Path("mpact_files") / input_file)
    metadata_file = "extractmetadata.csv"
    output_averaged = "240903_teadata_averaged_with_year.csv"
    output_tidy = "tidy_ms_peak_table.csv"
    

    compound_info, data_cols = read_ms_data_with_replicates(input_file)
    df_averaged = average_technical_replicates(compound_info, data_cols)
    df_with_meta = add_metadata(df_averaged, metadata_file)
    save_averaged_data(df_with_meta, output_averaged)
    df_tidy = convert_to_tidy(df_with_meta, output_tidy)
    
    print(f"\nOutput files:")
    print(f"  - Averaged data: {output_averaged}")
    print(f"  - Tidy data: {output_tidy}")
    print(f"\nTidy data summary:")
    print(f"  - Compounds: {df_tidy['Compound'].nunique()}")
    print(f"  - Total rows: {len(df_tidy)}")
    print(f"  - Years represented: {sorted(df_tidy['year'].unique())}")
    print(f"  - Tea types: {sorted(df_tidy['type'].unique())}")


if __name__ == "__main__":
    main()