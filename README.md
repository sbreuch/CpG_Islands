# CpG Islands Analysis - Client/Server Application

A Python client-server application for analyzing CpG content in DNA sequences. This project was developed for the Scientific Programming course at Politecnico di Milano (Bioinformatics for Computational Genomics).

## About CpG Islands

CpG islands are regions in DNA where cytosine (C) nucleotides are frequently followed by guanine (G) nucleotides. These regions are important in gene regulation and are often found near gene promoters. This application helps identify and analyze these regions in DNA sequences.

## Features

- **Global CpG Content Analysis**: Calculate the overall percentage of CG dinucleotides in a sequence
- **Sliding Window Analysis**: Analyze CpG content across the sequence using customizable window and step sizes
- **CpG Island Detection**: Identify regions with high CpG content (default threshold: 60%)
- **Biological Information**: Get information about genes and regulatory elements in detected CpG islands using Ensembl API
- **Multiple Input Formats**: Support for both raw DNA sequences and FASTA format
- **Configurable Server**: Host and port can be configured via configuration file
- **Concurrent Requests**: Server handles multiple client connections simultaneously using threading

## Requirements

- Python 3.6 or higher
- `requests` library (optional, for biological information retrieval)

## Installation

1. Clone this repository:
```bash
git clone https://github.com/yourusername/CpG_Islands.git
cd CpG_Islands
```

2. Install required dependencies (optional):
```bash
pip install -r requirements.txt
```

Note: The `requests` library is only needed if you want to retrieve biological information about CpG islands.

## Usage

### Starting the Server

1. (Optional) Edit `config.ini` to change host and port:
```ini
[server]
host = localhost
port = 8888
```

2. Start the server:
```bash
python cpg_server.py
```

The server will start and wait for client connections.

### Using the Client

The client supports three main operations:

#### 1. Global CpG Content Analysis

Calculate the overall CpG percentage in a sequence:

```bash
# Using a raw sequence
python cpg_client.py --sequence "ATCGATCGCGCGCGAT" --operation global

# Using a FASTA file
python cpg_client.py --file examples/sample.fasta --operation global
```

#### 2. Sliding Window Analysis

Analyze CpG content using a sliding window:

```bash
python cpg_client.py --file examples/sample.fasta --operation sliding_window --window 100 --step 10
```

Parameters:
- `--window`: Window size in base pairs (default: 100)
- `--step`: Step size in base pairs (default: 10)

#### 3. CpG Island Detection

Detect potential CpG islands:

```bash
# Basic island detection
python cpg_client.py --file examples/sample_with_islands.fasta --operation detect_islands --threshold 60

# With biological information
python cpg_client.py --file examples/sample.fasta --operation detect_islands --bio-info --chr 1 --genomic-start 1000000
```

Parameters:
- `--threshold`: CpG percentage threshold for island detection (default: 60.0)
- `--bio-info`: Include biological information from Ensembl
- `--chr`: Chromosome number (required with --bio-info)
- `--genomic-start`: Starting position in the genome (required with --bio-info)

### Client Command Line Options

```
--host          Server hostname (default: localhost)
--port          Server port (default: 8888)
--sequence      DNA sequence as a string
--file          Path to file containing DNA sequence
--operation     Analysis type: global, sliding_window, or detect_islands
--window        Window size for sliding window analysis
--step          Step size for sliding window analysis
--threshold     CpG percentage threshold for island detection
--bio-info      Include biological information
--chr           Chromosome for biological queries
--genomic-start Genomic start position
```

## Project Structure

```
CpG_Islands/
├── cpg_analyzer.py          # Core analysis functions
├── cpg_server.py            # Server implementation
├── cpg_client.py            # Client implementation
├── config.ini               # Server configuration
├── requirements.txt         # Python dependencies
├── examples/                # Example DNA sequences
│   ├── sample.fasta
│   ├── sample_with_islands.fasta
│   └── raw_sequence.txt
└── README.md
```

## How It Works

### Server Architecture

The server uses Python's `socket` module for network communication and `threading` to handle multiple clients concurrently. Each client request is processed in a separate thread, allowing the server to handle multiple analyses simultaneously without blocking.

### Analysis Methods

1. **CpG Content Calculation**: Counts occurrences of "CG" dinucleotides and calculates the percentage relative to total dinucleotides.

2. **Sliding Window**: Divides the sequence into overlapping windows and calculates CpG content for each window.

3. **Island Detection**: Identifies windows with CpG content above the threshold and merges adjacent regions to form islands.

4. **Biological Information**: Queries the Ensembl REST API to retrieve gene information for genomic regions containing CpG islands.

## Example Session

```bash
# Terminal 1: Start the server
$ python cpg_server.py
CpG Analysis Server started on localhost:8888
Waiting for client connections...

# Terminal 2: Run analysis
$ python cpg_client.py --file examples/sample_with_islands.fasta --operation detect_islands

=== CpG Island Detection ===
Threshold: 60.0%
Islands found: 2

Detected CpG Islands:

  Island 1:
    Position: 50-200 (150 bp)
    CpG content: 96.64%

  Island 2:
    Position: 300-450 (150 bp)
    CpG content: 96.64%

Analysis completed successfully!
```

## Notes

- The server must be running before you can use the client
- Only valid DNA nucleotides (A, T, C, G, N) are accepted
- Biological information retrieval requires an internet connection and the `requests` library
- The Ensembl API has rate limits, so avoid making too many requests in a short time

## Author

Project developed for the Scientific Programming course
Bioinformatics for Computational Genomics
Politecnico di Milano

## License

This project is for educational purposes.
