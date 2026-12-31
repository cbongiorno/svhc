"""Shared input format for the clustering and plotting commands."""

import argparse

import pandas as pd


def series_parser(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('inputfile', help='headerless TSV or CSV, one object per column')
    parser.add_argument('--method', choices=['average', 'complete', 'single'], default='average')
    parser.add_argument('--metric', choices=['pearson', 'spearman'], default='pearson')
    parser.add_argument('--row', type=int, nargs='?', const=1, default=0,
                        choices=[0, 1], help='set to 1 if objects are rows')
    parser.add_argument('--nan', type=int, nargs='?', const=1, default=0,
                        help='accepted for compatibility, NaN is detected automatically')
    return parser


def read_series(args):
    with open(args.inputfile, encoding='utf-8') as stream:
        first = stream.readline()
    sep = '\t' if '\t' in first else ','
    x = pd.read_csv(args.inputfile, sep=sep, header=None).to_numpy()
    return x if args.row else x.T


def members(group):
    return ','.join(map(str, group))
