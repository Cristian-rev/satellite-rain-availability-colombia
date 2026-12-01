"""RQ1: adds the Yeo-Lee-Ong (YLO) tropical-model curves to rq1_results.json and writes rq1_itu_vs_ylo.csv."""
import json, csv, numpy as np
from ylo import ylo
d = json.load(open('rq1_results.json')); P = np.array(d['p'])
LINKS = {'Ku DL 12 GHz': (12.0, 0), 'Ka DL 20 GHz': (19.95, 45)}
for s, v in d['sites'].items():
    for k, (f, tau) in LINKS.items():
        v['YLO ' + k] = [ylo(v['lat'], v['lon'], f, v['el'], v['h_km'], p, tau) for p in P]
json.dump(d, open('rq1_results.json', 'w'), indent=1)
def at(a, p): return float(np.interp(np.log10(p), np.log10(P), np.array(a)))
with open('rq1_itu_vs_ylo.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['site', 'Ku ITU 0.01', 'Ku YLO 0.01', 'Ka ITU 0.01', 'Ka YLO 0.01', 'Ka ITU 0.1', 'Ka YLO 0.1'])
    for s, v in d['sites'].items():
        w.writerow([s] + [f"{at(v[k], p):.1f}" for k, p in [('Ku DL 12 GHz', .01), ('YLO Ku DL 12 GHz', .01), ('Ka DL 20 GHz', .01), ('YLO Ka DL 20 GHz', .01), ('Ka DL 20 GHz', .1), ('YLO Ka DL 20 GHz', .1)]])
