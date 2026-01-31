"""
CpG Analysis Server
This server accepts DNA sequences and performs CpG content analysis.
"""

import socket
import json
import threading
import configparser
import sys
import argparse
from cpg_analyzer import (
    parse_fasta,
    validate_sequence,
    calculate_cpg_content,
    sliding_window_analysis,
    get_summary_statistics,
    detect_cpg_islands,
    merge_adjacent_islands
)

# Try to import requests for biological information
try:
    import requests
    REQUESTS_AVAILABLE = True
except ImportError:
    REQUESTS_AVAILABLE = False
    print("Warning: 'requests' library not available. Biological information will be limited.")


def get_biological_info(chromosome, start, end):
    """
    Get biological information about a genomic region.
    Uses Ensembl REST API to retrieve gene information.
    """
    if not REQUESTS_AVAILABLE:
        return {"info": "Biological information not available (requests library missing)"}

    try:
        # Query Ensembl REST API
        server = "https://rest.ensembl.org"
        ext = f"/overlap/region/human/{chromosome}:{start}-{end}?feature=gene"

        response = requests.get(server + ext, headers={"Content-Type": "application/json"}, timeout=5)

        if response.status_code == 200:
            genes = response.json()
            if genes:
                gene_info = []
                for gene in genes[:5]:  # Limit to first 5 genes
                    gene_info.append({
                        'gene_name': gene.get('external_name', 'Unknown'),
                        'gene_id': gene.get('id', 'Unknown'),
                        'biotype': gene.get('biotype', 'Unknown')
                    })
                return {"genes": gene_info}
            else:
                return {"info": "No genes found in this region"}
        else:
            return {"info": "Could not retrieve biological information"}

    except Exception as e:
        return {"info": f"Error retrieving biological information: {str(e)}"}


def handle_client_request(client_socket, address):
    """
    Handle individual client requests.
    Each request is processed in a separate thread.
    """
    try:
        # Receive data from client
        data = b''
        while True:
            chunk = client_socket.recv(4096)
            if not chunk:
                break
            data += chunk
            # Check if we received the complete message (ends with newline)
            if b'\n' in chunk:
                break

        if not data:
            return

        # Parse the request
        request = json.loads(data.decode('utf-8'))
        print(f"Received request from {address}: {request.get('operation', 'unknown')}")

        # Get the DNA sequence
        sequence_input = request.get('sequence', '')
        sequence = parse_fasta(sequence_input)

        # Validate sequence
        if not validate_sequence(sequence):
            response = {
                'status': 'error',
                'message': 'Invalid DNA sequence. Only A, T, C, G, N are allowed.'
            }
            client_socket.sendall(json.dumps(response).encode('utf-8') + b'\n')
            return

        # Process based on operation type
        operation = request.get('operation', 'global')

        if operation == 'global':
            # Calculate global CpG content
            cpg_content = calculate_cpg_content(sequence)
            response = {
                'status': 'success',
                'operation': 'global',
                'sequence_length': len(sequence),
                'cpg_content': cpg_content
            }

        elif operation == 'sliding_window':
            # Sliding window analysis
            window_size = request.get('window_size', 100)
            step_size = request.get('step_size', 10)

            window_results = sliding_window_analysis(sequence, window_size, step_size)
            summary_stats = get_summary_statistics(window_results)

            response = {
                'status': 'success',
                'operation': 'sliding_window',
                'window_size': window_size,
                'step_size': step_size,
                'windows': window_results,
                'summary': summary_stats
            }

        elif operation == 'detect_islands':
            # Detect CpG islands
            window_size = request.get('window_size', 100)
            step_size = request.get('step_size', 10)
            threshold = request.get('threshold', 60.0)

            window_results = sliding_window_analysis(sequence, window_size, step_size)
            islands = detect_cpg_islands(window_results, threshold)
            merged_islands = merge_adjacent_islands(islands)

            # Get biological information if requested
            bio_info = []
            if request.get('include_bio_info', False) and merged_islands:
                chromosome = request.get('chromosome', None)
                genomic_start = request.get('genomic_start', 0)

                if chromosome:
                    for island in merged_islands[:10]:  # Limit to first 10 islands
                        abs_start = genomic_start + island['start']
                        abs_end = genomic_start + island['end']
                        info = get_biological_info(chromosome, abs_start, abs_end)
                        bio_info.append({
                            'island_position': f"{island['start']}-{island['end']}",
                            'genomic_position': f"{chromosome}:{abs_start}-{abs_end}",
                            'biological_info': info
                        })

            response = {
                'status': 'success',
                'operation': 'detect_islands',
                'threshold': threshold,
                'islands_found': len(merged_islands),
                'islands': merged_islands,
                'biological_info': bio_info if bio_info else None
            }

        else:
            response = {
                'status': 'error',
                'message': f'Unknown operation: {operation}'
            }

        # Send response
        client_socket.sendall(json.dumps(response).encode('utf-8') + b'\n')

    except json.JSONDecodeError:
        error_response = {
            'status': 'error',
            'message': 'Invalid JSON format'
        }
        client_socket.sendall(json.dumps(error_response).encode('utf-8') + b'\n')

    except Exception as e:
        error_response = {
            'status': 'error',
            'message': f'Server error: {str(e)}'
        }
        client_socket.sendall(json.dumps(error_response).encode('utf-8') + b'\n')

    finally:
        client_socket.close()


def start_server(host, port):
    """
    Start the CpG analysis server.
    """
    server_socket = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    server_socket.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)

    try:
        server_socket.bind((host, port))
        server_socket.listen(5)
        print(f"CpG Analysis Server started on {host}:{port}")
        print("Waiting for client connections...")

        while True:
            client_socket, address = server_socket.accept()
            print(f"Connection from {address}")

            # Handle each client in a separate thread
            client_thread = threading.Thread(
                target=handle_client_request,
                args=(client_socket, address)
            )
            client_thread.daemon = True
            client_thread.start()

    except KeyboardInterrupt:
        print("\nShutting down server...")
    except Exception as e:
        print(f"Server error: {e}")
    finally:
        server_socket.close()


def load_config(config_file='config.ini'):
    """
    Load server configuration from file.
    """
    config = configparser.ConfigParser()

    # Default values
    default_host = 'localhost'
    default_port = 8888

    try:
        config.read(config_file)
        host = config.get('server', 'host', fallback=default_host)
        port = config.getint('server', 'port', fallback=default_port)
        return host, port
    except Exception as e:
        print(f"Warning: Could not read config file '{config_file}': {e}")
        print(f"Using default values: {default_host}:{default_port}")
        return default_host, default_port


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='CpG Analysis Server - Accepts DNA sequences for CpG content analysis',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Start with default config.ini
  python cpg_server.py

  # Start with custom config file
  python cpg_server.py --config my_config.ini

  # Override config file settings
  python cpg_server.py --host 0.0.0.0 --port 9000

  # Combine config file with overrides
  python cpg_server.py --config my_config.ini --host localhost --port 8080
        """
    )

    parser.add_argument(
        '--config',
        default='config.ini',
        help='Path to configuration file (default: config.ini)'
    )
    parser.add_argument(
        '--host',
        help='Server host address (overrides config file)'
    )
    parser.add_argument(
        '--port',
        type=int,
        help='Server port number (overrides config file)'
    )

    args = parser.parse_args()

    # Load config file first
    host, port = load_config(args.config)

    # Command-line arguments override config file
    if args.host:
        host = args.host
    if args.port:
        port = args.port

    start_server(host, port)
