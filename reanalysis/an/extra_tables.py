"""Write Supplementary Tables S35 (subsp. lactis group) and S36 (gene truncation)."""
import pathlib, pandas as pd
S = pathlib.Path(__file__).resolve().parent.parent; X = S/'extra'; X.mkdir(exist_ok=True); B = S/'an/bg'
pd.read_csv(B/'subsp_repair.csv').round(4).to_csv(X/'S35A.csv', index=False)
t = pd.read_csv(B/'subsp_tests.csv'); t['wilcoxon_p'] = t.wilcoxon_p.map(lambda p: f'{p:.1e}')
t.round(4).to_csv(X/'S35B.csv', index=False)
pd.read_csv(B/'lactis_group.csv').to_csv(X/'S35C.csv', index=False)
pd.read_csv(B/'decay_summary.csv').round(3).to_csv(X/'S36A.csv', index=False)
t = pd.read_csv(B/'decay_tests.csv'); t['p_mannwhitney'] = t.p_mannwhitney.map(lambda p: f'{p:.1e}'); t.to_csv(X/'S36B.csv', index=False)
g = pd.read_csv(B/'decay_per_genome.csv'); g['truncated_pct'] = g.truncated_pct.round(3)
g[['species', 'genome', 'role', 'intact', 'truncated', 'truncated at contig end', 'absent', 'truncated_pct']].to_csv(X/'S36C.csv', index=False)
d = pd.read_csv(B/'decay_calls.csv'); d[d.status != 'intact'].drop(columns=[]).to_csv(X/'S36D.csv', index=False)
