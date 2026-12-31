#!/usr/bin/env python3
import sys
import argparse
import logging

from nfflu_results_collector.collector import Nfflu_Results_Collector


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-d', '--analysis-dir', required=True)
    parser.add_argument('-o', '--output-summary', required=True, help='Path to output summary CSV file')
    parser.add_argument('--output-summary-json', help='Optional path to a flat summary JSON array')
    parser.add_argument('-O', '--output-mixture', help='Path to output mixture report CSV file')
    parser.add_argument('-s', '--output-symlinks', help='Path to output symlinks directory')
    parser.add_argument('-n', '--output-nextclade', help='Path to output Nextclade CSV file')
    parser.add_argument('-g', '--output-genoflu', help='Path to output GenoFLU TSV file')
    parser.add_argument('-a', '--auto-nfflu', action='store_true', help='Run on auto-nfflu results structure')
    parser.add_argument('-c', '--config', help='Path to a user config file (YAML or JSON) overriding packaged defaults')
    parser.add_argument('--log-level', default='INFO', help='Logging level (default: INFO)')

    args = parser.parse_args()

    logging.basicConfig(
        level=getattr(logging, args.log_level.upper(), logging.INFO),
        format='%(asctime)s - %(levelname)s - %(message)s'
    )

    overrides = {'auto-nfflu': args.auto_nfflu} if args.auto_nfflu else None
    collector = Nfflu_Results_Collector(overrides, config_path=args.config)

    collector.collect_run_summary(args.analysis_dir, args.output_summary,
                                  output_summary_json_file=args.output_summary_json)
    if args.output_mixture:
        collector.collect_mixture_report(args.analysis_dir, args.output_mixture)
    if args.output_symlinks:
        collector.symlink_consensus_fastas(args.analysis_dir, args.output_symlinks)
    if args.output_nextclade:
        collector.collect_nextclade_results(args.analysis_dir, args.output_nextclade)
    if args.output_genoflu:
        collector.collect_genoflu_results(args.analysis_dir, args.output_genoflu)

if __name__ == "__main__":
    sys.exit(main())
