"""
CpG Analyzer Module
This module contains functions to analyze CpG content in DNA sequences.
"""

def parse_fasta(sequence_input):
    """
    Parse FASTA format or raw DNA sequence.
    Returns a clean DNA sequence string.
    """
    lines = sequence_input.strip().split('\n')

    # Check if it's FASTA format (starts with >)
    if lines[0].startswith('>'):
        # Skip header and concatenate sequence lines
        sequence = ''.join(lines[1:])
    else:
        # It's a raw sequence
        sequence = ''.join(lines)

    # Remove whitespace and convert to uppercase
    sequence = sequence.replace(' ', '').replace('\t', '').upper()
    return sequence


def validate_sequence(sequence):
    """
    Check if sequence contains only valid DNA nucleotides (A, T, C, G, N).
    Returns True if valid, False otherwise.
    """
    valid_nucleotides = set('ATCGN')
    return all(nucleotide in valid_nucleotides for nucleotide in sequence)


def calculate_cpg_content(sequence):
    """
    Calculate global CpG content as percentage of CG dinucleotides.
    CpG means a C followed by a G.
    """
    if len(sequence) < 2:
        return 0.0

    cpg_count = 0
    for i in range(len(sequence) - 1):
        if sequence[i:i+2] == 'CG':
            cpg_count += 1

    # Calculate percentage
    total_dinucleotides = len(sequence) - 1
    cpg_percentage = (cpg_count / total_dinucleotides) * 100 if total_dinucleotides > 0 else 0.0

    return cpg_percentage


def sliding_window_analysis(sequence, window_size, step_size):
    """
    Perform sliding window analysis on the sequence.
    Returns a list of dictionaries with position and CpG content for each window.
    """
    if len(sequence) < window_size:
        return []

    results = []
    position = 0

    while position + window_size <= len(sequence):
        window = sequence[position:position + window_size]
        cpg_content = calculate_cpg_content(window)

        results.append({
            'position': position,
            'end_position': position + window_size,
            'cpg_content': cpg_content
        })

        position += step_size

    return results


def get_summary_statistics(window_results):
    """
    Calculate summary statistics from sliding window results.
    """
    if not window_results:
        return {}

    cpg_values = [result['cpg_content'] for result in window_results]

    return {
        'mean': sum(cpg_values) / len(cpg_values),
        'max': max(cpg_values),
        'min': min(cpg_values),
        'num_windows': len(cpg_values)
    }


def detect_cpg_islands(window_results, threshold=60.0):
    """
    Detect CpG islands: regions with CpG content above threshold (default 60%).
    Returns a list of potential CpG islands with their positions.
    """
    cpg_islands = []

    for result in window_results:
        if result['cpg_content'] >= threshold:
            cpg_islands.append({
                'start': result['position'],
                'end': result['end_position'],
                'cpg_content': result['cpg_content']
            })

    return cpg_islands


def merge_adjacent_islands(islands, max_gap=100):
    """
    Merge adjacent CpG islands that are close together.
    This helps to identify larger CpG island regions.
    """
    if not islands:
        return []

    # Sort islands by start position
    sorted_islands = sorted(islands, key=lambda x: x['start'])

    merged = [sorted_islands[0]]

    for current in sorted_islands[1:]:
        last_merged = merged[-1]

        # If islands are close enough, merge them
        if current['start'] - last_merged['end'] <= max_gap:
            merged[-1] = {
                'start': last_merged['start'],
                'end': current['end'],
                'cpg_content': (last_merged['cpg_content'] + current['cpg_content']) / 2
            }
        else:
            merged.append(current)

    return merged
