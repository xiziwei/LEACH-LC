"""Revalue existing strategy means; do not rerun the disease simulation.

Explicit new assumptions: the published 2023 USD costs are mapped to CNY
using the official 2023 annual average exchange rate, then all medical costs
are updated uniformly with China's general CPI and converted to 2025 USD.
Zhang did not report the original exchange rate or inflation index; these
conversion choices belong to this analysis, not to the source paper.
"""
from pathlib import Path
import csv
import hashlib
import json
import math

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
SOURCE = BASE / 'LEACH_manuscript_economics_20261105/data/TableS12_all135_strategies.csv'
RDS = BASE / 'LEACH_Markov_20261029/01_data/0.125risk_fusion_recal.rds'
GDP2025_CNY = 99665.0
FX2023 = 7.0467  # CNY per USD, annual average
FX2025 = 7.1429
CPI2024 = 1.002  # Annual average relative to prior year
CPI2025 = 1.000
FACTOR = FX2023 * CPI2024 * CPI2025 / FX2025

def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write_csv(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

data = read_csv(SOURCE)
assert len(data) == 135
guide = next(r for r in data if r['strategy_id'] == 'Guide_common10y_85')
metrics = {float(r['risk_threshold']): r for r in read_csv(OUT / 'screening_metrics.csv')}
rankings = []
summaries = []
scenarios = [
    ('original_2x_2022', 25482.0, 1.0, '2023 USD'),
    ('original_3x_2022', 38224.0, 1.0, '2023 USD'),
    ('2025_2x_GDP', 2 * GDP2025_CNY / FX2025, FACTOR, '2025 USD'),
    ('2025_3x_GDP', 3 * GDP2025_CNY / FX2025, FACTOR, '2025 USD'),
]
for name, wtp, factor, units in scenarios:
    rows = []
    for r in data:
        c = float(r['cost_discounted']) * factor
        q = float(r['qalys_discounted'])
        dc = (float(r['cost_discounted']) - float(guide['cost_discounted'])) * factor
        dq = q - float(guide['qalys_discounted'])
        rows.append(dict(scenario=name, units=units, wtp_per_qaly=wtp,
            strategy_id=r['strategy_id'], risk_threshold=float(r['risk_threshold']),
            cost_per_person=c, qalys_per_person=q, delta_cost_vs_guideline=dc,
            delta_qaly_vs_guideline=dq, icer_vs_guideline=dc/dq if dq else '',
            mean_nmb=wtp*q-c, delta_nmb_vs_guideline=wtp*dq-dc,
            cohort_n=int(r['actual_cohort_n']), selected_n=int(r['actual_baseline_eligible_n'])))
    rows.sort(key=lambda r: r['mean_nmb'], reverse=True)
    for rank, r in enumerate(rows, 1):
        r['rank'] = rank
        r['nmb_loss_from_maximum'] = rows[0]['mean_nmb'] - r['mean_nmb']
    rankings.extend(rows)
    best = dict(rows[0])
    m = metrics[best['risk_threshold']]
    assert best['selected_n'] == int(m['selected_n'])
    best.update(selected_percent=100*float(m['selected_proportion']),
        sensitivity_5y_percent=100*float(m['sensitivity_5y']),
        specificity_5y_percent=100*float(m['specificity_5y']),
        runner_up=rows[1]['strategy_id'],
        mean_nmb_margin=rows[1]['nmb_loss_from_maximum'])
    summaries.append(best)
    if name.startswith('2025'):
        equivalent_wtp_2023 = wtp/FACTOR
        equivalent_best = max(data, key=lambda r: equivalent_wtp_2023*float(r['qalys_discounted']) - float(r['cost_discounted']))
        assert equivalent_best['strategy_id'] == best['strategy_id']
        assert math.isclose(best['mean_nmb']/FACTOR,
            equivalent_wtp_2023*best['qalys_per_person']-float(equivalent_best['cost_discounted']))
assert [r['strategy_id'] for r in summaries] == ['LEACH_T005000','LEACH_T003000','LEACH_T004000','LEACH_T003000']
write_csv(OUT/'strategy_rankings.csv', rankings)
write_csv(OUT/'scenario_summary.csv', summaries)

sources = {
    'GDP2025_and_FX2025': 'https://big5.www.gov.cn/gate/big5/www.gov.cn/lianbo/202602/content_7059980.htm',
    'GDP2025_crosscheck': 'https://www.stats.gov.cn/sj/sjjd/202602/t20260228_1962663.html',
    'FX2023': 'https://www.stats.gov.cn/sj/zxfb/202402/t20240228_1947915.html',
    'CPI2024': 'https://www.stats.gov.cn/sj/zxfb/202501/t20250109_1958170.html',
    'CPI2025': 'https://www.stats.gov.cn/sj/zxfb/202601/t20260109_1962273.html',
}
manifest = dict(date='2026-11-12', source_table=str(SOURCE),
    source_table_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    source_rds=str(RDS), source_rds_sha256=hashlib.sha256(RDS.read_bytes()).hexdigest(),
    GDP2025_CNY=GDP2025_CNY, FX2023_CNY_per_USD=FX2023,
    FX2025_CNY_per_USD=FX2025, CPI2024=CPI2024, CPI2025=CPI2025,
    cost_conversion_factor=FACTOR, official_sources=sources,
    notes=[
      'Revaluation of existing mean costs and QALYs; disease trajectories were not simulated again.',
      'All costs use one common general-CPI multiplier. No 2025 unit-cost repricing was performed.',
      'Official annual FX rates are newly specified conversion assumptions, not verified source-paper rates.',
      'Screening metrics use baseline age 18 to <85 and existing follow_up_5y/lung_cancer_5y; KM selected and unselected risks.',
      'No new probabilistic sensitivity analysis or confidence interval was generated.',
      'The existing Figure 7, manuscript and prior result files have not been changed.',
      'Mean NMB ranking describes the evaluated grid; the two best strategies are close at 2x GDP.'
    ])
(OUT/'calculation_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
print(json.dumps(summaries, indent=2))
