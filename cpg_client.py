"""
CpG Analysis Client
This client sends DNA sequences to the CpG analysis server and displays results.
"""

import socket
import json
import argparse
import sys
import os

# Maximum file size in bytes (10 MB)
# This prevents memory issues with very large genomic sequence files
MAX_FILE_SIZE = 10 * 1024 * 1024  # 10 MB


def send_request(host, port, request_data):
    """
    Send a request to the server and get the response.
    """
    try:
        # Create socket and connect to server
        client_socket = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        client_socket.connect((host, port))

        # Send request
        request_json = json.dumps(request_data) + '\n'
        client_socket.sendall(request_json.encode('utf-8'))

        # Receive response
        response_data = b''
        while True:
            chunk = client_socket.recv(4096)
            if not chunk:
                break
            response_data += chunk
            if b'\n' in chunk:
                break

        client_socket.close()

        # Parse and return response
        response = json.loads(response_data.decode('utf-8'))
        return response

    except ConnectionRefusedError:
        print(f"Error: Could not connect to server at {host}:{port}")
        print("Make sure the server is running.")
        sys.exit(1)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


def read_sequence_from_file(filename):
    """
    Read DNA sequence from a file.
    Enforces a maximum file size to prevent memory issues.
    """
    try:
        # Check file size before reading
        file_size = os.path.getsize(filename)

        if file_size > MAX_FILE_SIZE:
            print(f"Error: File '{filename}' is too large ({file_size / (1024*1024):.2f} MB)")
            print(f"Maximum allowed file size is {MAX_FILE_SIZE / (1024*1024):.0f} MB")
            print("Consider splitting the sequence or processing it in chunks.")
            sys.exit(1)

        with open(filename, 'r') as f:
            return f.read()
    except FileNotFoundError:
        print(f"Error: File '{filename}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error reading file: {e}")
        sys.exit(1)


def display_global_result(response):
    """
    Display results for global CpG content analysis.
    """
    print("\n=== Global CpG Content Analysis ===")
    print(f"Sequence length: {response['sequence_length']} bp")
    print(f"CpG content: {response['cpg_content']:.2f}%")


def display_sliding_window_result(response):
    """
    Display results for sliding window analysis.
    """
    print("\n=== Sliding Window Analysis ===")
    print(f"Window size: {response['window_size']} bp")
    print(f"Step size: {response['step_size']} bp")
    print(f"Number of windows: {response['summary']['num_windows']}")
    print("\nSummary Statistics:")
    print(f"  Mean CpG content: {response['summary']['mean']:.2f}%")
    print(f"  Max CpG content: {response['summary']['max']:.2f}%")
    print(f"  Min CpG content: {response['summary']['min']:.2f}%")

    # Show first few windows
    print("\nFirst 10 windows:")
    for i, window in enumerate(response['windows'][:10]):
        print(f"  Position {window['position']}-{window['end_position']}: {window['cpg_content']:.2f}%")

    if len(response['windows']) > 10:
        print(f"  ... and {len(response['windows']) - 10} more windows")


def display_islands_result(response):
    """
    Display results for CpG island detection.
    """
    print("\n=== CpG Island Detection ===")
    print(f"Threshold: {response['threshold']}%")
    print(f"Islands found: {response['islands_found']}")

    if response['islands_found'] > 0:
        print("\nDetected CpG Islands:")
        for i, island in enumerate(response['islands'], 1):
            print(f"\n  Island {i}:")
            print(f"    Position: {island['start']}-{island['end']} ({island['end'] - island['start']} bp)")
            print(f"    CpG content: {island['cpg_content']:.2f}%")

        # Display biological information if available
        if response.get('biological_info'):
            print("\n=== Biological Information ===")
            for i, bio in enumerate(response['biological_info'], 1):
                print(f"\n  Island at {bio['island_position']}:")
                print(f"    Genomic position: {bio['genomic_position']}")

                bio_info = bio['biological_info']
                if 'genes' in bio_info:
                    print(f"    Genes in this region:")
                    for gene in bio_info['genes']:
                        print(f"      - {gene['gene_name']} ({gene['biotype']}) [{gene['gene_id']}]")
                else:
                    print(f"    {bio_info.get('info', 'No information available')}")
    else:
        print("\nNo CpG islands detected with the current threshold.")


def main():
    """
    Main function to parse arguments and run client.
    """
    parser = argparse.ArgumentParser(
        description='CpG Analysis Client - Send DNA sequences to the analysis server',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Analyze global CpG content
  python cpg_client.py --host localhost --port 8888 --sequence ATCGATCGATCG --operation global

  # Sliding window analysis
  python cpg_client.py --host localhost --port 8888 --file examples/sample.fasta --operation sliding_window --window 100 --step 10

  # Detect CpG islands
  python cpg_client.py --host localhost --port 8888 --file examples/sample.fasta --operation detect_islands --threshold 60

  # Detect CpG islands with biological information
  python cpg_client.py --file examples/sample.fasta --operation detect_islands --bio-info --chr 1 --genomic-start 1000000
        """
    )

    parser.add_argument('--host', default='localhost', help='Server host (default: localhost)')
    parser.add_argument('--port', type=int, default=8888, help='Server port (default: 8888)')
    parser.add_argument('--sequence', help='DNA sequence (raw or FASTA format)')
    parser.add_argument('--file', help='File containing DNA sequence')
    parser.add_argument('--operation', choices=['global', 'sliding_window', 'detect_islands'],
                        default='global', help='Analysis operation (default: global)')
    parser.add_argument('--window', type=int, default=100, help='Window size for sliding window analysis (default: 100)')
    parser.add_argument('--step', type=int, default=10, help='Step size for sliding window analysis (default: 10)')
    parser.add_argument('--threshold', type=float, default=60.0,
                        help='CpG percentage threshold for island detection (default: 60.0)')
    parser.add_argument('--bio-info', action='store_true',
                        help='Include biological information for detected islands')
    parser.add_argument('--chr', help='Chromosome for biological information (e.g., 1, X, Y)')
    parser.add_argument('--genomic-start', type=int, default=0,
                        help='Genomic start position for biological information')

    args = parser.parse_args()

    # Get DNA sequence
    if args.file:
        sequence = read_sequence_from_file(args.file)
    elif args.sequence:
        sequence = args.sequence
    else:
        print("Error: You must provide either --sequence or --file")
        parser.print_help()
        sys.exit(1)

    # Build request
    request_data = {
        'sequence': sequence,
        'operation': args.operation
    }

    if args.operation in ['sliding_window', 'detect_islands']:
        request_data['window_size'] = args.window
        request_data['step_size'] = args.step

    if args.operation == 'detect_islands':
        request_data['threshold'] = args.threshold
        if args.bio_info:
            request_data['include_bio_info'] = True
            if args.chr:
                request_data['chromosome'] = args.chr
            request_data['genomic_start'] = args.genomic_start

    # Send request and get response
    print(f"Connecting to server at {args.host}:{args.port}...")
    response = send_request(args.host, args.port, request_data)

    # Display results
    if response['status'] == 'error':
        print(f"\nError: {response['message']}")
        sys.exit(1)

    if args.operation == 'global':
        display_global_result(response)
    elif args.operation == 'sliding_window':
        display_sliding_window_result(response)
    elif args.operation == 'detect_islands':
        display_islands_result(response)

    print("\nAnalysis completed successfully!")


if __name__ == '__main__':
    main()
