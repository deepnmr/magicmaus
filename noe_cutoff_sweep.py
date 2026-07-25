"""Compare residue-wise assignments across simulated NOE cutoffs.

    python noe_cutoff_sweep.py
"""
import argparse
import csv
from pathlib import Path
from statistics import fmean

from manuscript_stats import analyze


TARGETS = ('ubq', 'hnh', 'il2', 'mbp', 'rec2', 'rec3')
CUTOFFS = (5, 6, 7, 8, 9, 10)

AGGREGATE_FIELDS = (
    'cutoff_A', 'target', 'n_peaks', 'n_truth_mapped', 'firm_noe', 'hmbc_firm',
    'maus_forced_correct', 'maus_forced_pct', 'magic_correct', 'magic_pct',
    'magicmaus_correct', 'magicmaus_pct', 'envelope_retained', 'envelope_pct',
    'maus_resdec_cov_pct', 'maus_resdec_acc_pct', 'magicmaus_methyl_pct',
    'residue_minus_methyl_pp',
)
ASSIGNMENT_FIELDS = (
    'cutoff_A', 'target', 'peak_id', 'res_type', 'truth_methyl', 'truth_residue',
    'maus_forced_methyl', 'maus_forced_residue', 'maus_forced_residue_correct',
    'magic_methyl', 'magic_residue', 'magic_residue_correct',
    'magicmaus_methyl', 'magicmaus_residue', 'magicmaus_residue_correct',
    'magicmaus_methyl_correct', 'truth_residue_in_options',
)


def sweep(cutoffs, targets):
    aggregate, assignments = [], []
    for cutoff in cutoffs:
        cutoff = int(cutoff) if float(cutoff).is_integer() else cutoff
        for target in targets:
            result = analyze(target, cutoff, include_assignments=True)
            assert result['truth_mapped'] == result['n'], f'{target}: incomplete truth map'
            aggregate.append({
                'cutoff_A': cutoff, 'target': target, 'n_peaks': result['n'],
                'n_truth_mapped': result['truth_mapped'], 'firm_noe': result['firm_noe'],
                'hmbc_firm': result['hmbc_firm'],
                'maus_forced_correct': result['maus_forced_correct'],
                'maus_forced_pct': result['maus_forced'],
                'magic_correct': result['magic_correct'], 'magic_pct': result['magic'],
                'magicmaus_correct': result['magicmaus_correct'],
                'magicmaus_pct': result['magicmaus'],
                'envelope_retained': result['envelope_retained'],
                'envelope_pct': result['envelope'],
                'maus_resdec_cov_pct': result['maus_resdec_cov'],
                'maus_resdec_acc_pct': result['maus_resdec_acc'],
                'magicmaus_methyl_pct': result['magicmaus_methyl'],
                'residue_minus_methyl_pp': round(
                    result['magicmaus'] - result['magicmaus_methyl'], 1),
            })
            assignments.extend({'cutoff_A': cutoff, 'target': target, **row}
                               for row in result['assignments'])
            print(f'{cutoff:>2} A  {target:4s}  firm={result["firm_noe"]:3d}  '
                  f'MAUS-forced={result["maus_forced"]:5.1f}%  MAGIC={result["magic"]:5.1f}%  '
                  f'magicmaus={result["magicmaus"]:5.1f}%')
    return aggregate, assignments


def write_tsv(path, fields, rows):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def validate(aggregate, assignments):
    for row in aggregate:
        calls = [call for call in assignments
                 if call['cutoff_A'] == row['cutoff_A'] and call['target'] == row['target']]
        assert len(calls) == row['n_peaks'] == row['n_truth_mapped']
        for total, flag in (
            ('maus_forced_correct', 'maus_forced_residue_correct'),
            ('magic_correct', 'magic_residue_correct'),
            ('magicmaus_correct', 'magicmaus_residue_correct'),
            ('envelope_retained', 'truth_residue_in_options'),
        ):
            assert row[total] == sum(call[flag] for call in calls)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cuts', nargs='+', type=float, default=CUTOFFS)
    parser.add_argument('--targets', nargs='+', default=TARGETS)
    parser.add_argument('--out', default='noe_cutoff_residuewise.tsv')
    parser.add_argument('--assignments-out', default='noe_cutoff_assignments.tsv')
    args = parser.parse_args()

    aggregate, assignments = sweep(args.cuts, args.targets)
    validate(aggregate, assignments)
    write_tsv(args.out, AGGREGATE_FIELDS, aggregate)
    write_tsv(args.assignments_out, ASSIGNMENT_FIELDS, assignments)
    print('\ncutoff  firm NOEs  MAUS-forced  MAGIC  magicmaus  envelope  winner')
    for cutoff in args.cuts:
        rows = [row for row in aggregate if row['cutoff_A'] == cutoff]
        means = {key: fmean(row[key] for row in rows)
                 for key in ('firm_noe', 'maus_forced_pct', 'magic_pct',
                             'magicmaus_pct', 'envelope_pct')}
        winner = max(('MAUS-forced', means['maus_forced_pct']), ('MAGIC', means['magic_pct']),
                     ('magicmaus', means['magicmaus_pct']), key=lambda item: item[1])[0]
        if cutoff < 6 and any(row['target'] == 'mbp' for row in rows):
            winner += ' (with MBP fallback)'
        print(f'{cutoff:>4g} A  {means["firm_noe"]:9.1f}  {means["maus_forced_pct"]:5.1f}%  '
              f'{means["magic_pct"]:5.1f}%  {means["magicmaus_pct"]:9.1f}%  '
              f'{means["envelope_pct"]:8.1f}%  {winner}')


if __name__ == '__main__':
    main()
