#!/usr/bin/env python3
"""
DNA Sequence Tools - A random utility script
Generate, analyze, and manipulate DNA sequences
"""

import random
import argparse
from collections import Counter


class DNATools:
    """A collection of DNA sequence utilities"""
    
    NUCLEOTIDES = ['A', 'T', 'G', 'C']
    COMPLEMENT = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    
    @staticmethod
    def generate_sequence(length: int, gc_content: float = 0.5) -> str:
        """
        Generate a random DNA sequence with specified GC content
        
        Args:
            length: Length of sequence to generate
            gc_content: Desired GC content (0.0 to 1.0)
        
        Returns:
            Random DNA sequence string
        """
        gc_count = int(length * gc_content)
        at_count = length - gc_count
        
        g_count = gc_count // 2
        c_count = gc_count - g_count
        a_count = at_count // 2
        t_count = at_count - a_count
        
        sequence = ['G'] * g_count + ['C'] * c_count + ['A'] * a_count + ['T'] * t_count
        random.shuffle(sequence)
        
        return ''.join(sequence)
    
    @staticmethod
    def reverse_complement(sequence: str) -> str:
        """Return the reverse complement of a DNA sequence"""
        return ''.join(DNATools.COMPLEMENT.get(base, base) for base in reversed(sequence.upper()))
    
    @staticmethod
    def analyze_sequence(sequence: str) -> dict:
        """
        Analyze a DNA sequence and return statistics
        
        Returns:
            Dictionary with sequence statistics
        """
        sequence = sequence.upper()
        counter = Counter(sequence)
        total = len(sequence)
        
        gc_count = counter.get('G', 0) + counter.get('C', 0)
        gc_content = (gc_count / total * 100) if total > 0 else 0
        
        return {
            'length': total,
            'A': counter.get('A', 0),
            'T': counter.get('T', 0),
            'G': counter.get('G', 0),
            'C': counter.get('C', 0),
            'GC_content': round(gc_content, 2),
            'AT_content': round(100 - gc_content, 2)
        }
    
    @staticmethod
    def find_motif(sequence: str, motif: str) -> list:
        """Find all occurrences of a motif in sequence"""
        positions = []
        motif = motif.upper()
        sequence = sequence.upper()
        
        for i in range(len(sequence) - len(motif) + 1):
            if sequence[i:i+len(motif)] == motif:
                positions.append(i)
        
        return positions


def main():
    parser = argparse.ArgumentParser(description='DNA Sequence Tools')
    subparsers = parser.add_subparsers(dest='command', help='Available commands')
    
    # Generate command
    gen_parser = subparsers.add_parser('generate', help='Generate random DNA sequence')
    gen_parser.add_argument('-l', '--length', type=int, default=100, help='Sequence length')
    gen_parser.add_argument('-g', '--gc-content', type=float, default=0.5, 
                           help='GC content (0.0-1.0)')
    
    # Reverse complement command
    rc_parser = subparsers.add_parser('revcomp', help='Get reverse complement')
    rc_parser.add_argument('sequence', help='DNA sequence')
    
    # Analyze command
    analyze_parser = subparsers.add_parser('analyze', help='Analyze DNA sequence')
    analyze_parser.add_argument('sequence', help='DNA sequence to analyze')
    
    # Find motif command
    motif_parser = subparsers.add_parser('find', help='Find motif in sequence')
    motif_parser.add_argument('sequence', help='DNA sequence')
    motif_parser.add_argument('motif', help='Motif to find')
    
    args = parser.parse_args()
    
    tools = DNATools()
    
    if args.command == 'generate':
        seq = tools.generate_sequence(args.length, args.gc_content)
        print(f"Generated sequence ({args.length} bp, GC={args.gc_content}):")
        print(seq)
        
    elif args.command == 'revcomp':
        rc = tools.reverse_complement(args.sequence)
        print(f"Original:          {args.sequence}")
        print(f"Reverse Complement: {rc}")
        
    elif args.command == 'analyze':
        stats = tools.analyze_sequence(args.sequence)
        print(f"Sequence Analysis:")
        print(f"  Length: {stats['length']} bp")
        print(f"  A: {stats['A']} ({stats['A']/stats['length']*100:.1f}%)")
        print(f"  T: {stats['T']} ({stats['T']/stats['length']*100:.1f}%)")
        print(f"  G: {stats['G']} ({stats['G']/stats['length']*100:.1f}%)")
        print(f"  C: {stats['C']} ({stats['C']/stats['length']*100:.1f}%)")
        print(f"  GC Content: {stats['GC_content']}%")
        print(f"  AT Content: {stats['AT_content']}%")
        
    elif args.command == 'find':
        positions = tools.find_motif(args.sequence, args.motif)
        if positions:
            print(f"Motif '{args.motif}' found at positions: {positions}")
            print(f"Total occurrences: {len(positions)}")
        else:
            print(f"Motif '{args.motif}' not found in sequence")
    
    else:
        parser.print_help()


if __name__ == '__main__':
    main()
