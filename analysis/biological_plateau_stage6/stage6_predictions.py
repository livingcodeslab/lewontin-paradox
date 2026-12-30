#!/usr/bin/env python3
"""Build Stage 6 E25-target predictions/comparison table from min-q summaries."""
from __future__ import annotations
import os, sys, json
import pandas as pd
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))

def main():
    summ = pd.read_csv(os.path.join(HERE, 'stage6_min_q_summary.tsv'), sep='\t')
    sb = json.load(open(os.path.join(HERE, 'stage6_spectrum_bounds.json')))
    tg = {r['target']: r for r in sb['targets']}
    rows = []
    for _, r in summ.iterrows():
        if r['n_refined_witness'] == 0:
            continue
        tinfo = tg[r['target']]
        rows.append(dict(
            target=r['target'], numerator=int(tinfo['numerator']), denominator=int(tinfo['denominator']),
            observed_GC_changing_share=float(tinfo['target_share']),
            screen=r['screen'], model_basis=r['basis'], row_scope=r['row_scope'],
            suppression_class=r['suppression_class'], envelope=r['envelope'],
            n_rows=int(r['n_rows']), n_refined_witness=int(r['n_refined_witness']),
            min_q=float(r['min_q']), median_q=float(r['median_q']), max_q=float(r['max_q']),
            min_departure_from_symmetric_2over3=float(r['min_departure_from_2over3']),
            median_departure_from_symmetric_2over3=float(r['median_departure_from_2over3']),
            max_departure_from_symmetric_2over3=float(r['max_departure_from_2over3']),
            comparison_status='hypothetical_nested_spectrum_fit_to_independent_E25_observation_not_validation',
            comparability_note=('Observed Icelandic de novo mutation-spectrum fractions; denominator and CpG conditioning are target-specific and are not an estimate of copying fraction or p_bg; q fit is not independent validation. p_bg_label/suppression=' + str(r['suppression_class']) + ',' + str(r['envelope']))
        ))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, 'stage6_predictions_vs_E25.tsv'), sep='\t', index=False, float_format='%.15g')
    js = dict(n_rows=len(out), target_values={k: v['target_share'] for k, v in tg.items()},
              note='Hypothetical nested q-extension comparisons; not independent biological validation.',
              files=['stage6_predictions_vs_E25.tsv'])
    with open(os.path.join(HERE, 'stage6_predictions_vs_E25.json'), 'w') as fh:
        json.dump(js, fh, indent=2); fh.write('\n')
    print(json.dumps({'rows': len(out)}))

if __name__ == '__main__':
    main()
