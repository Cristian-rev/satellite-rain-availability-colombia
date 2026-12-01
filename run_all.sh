#!/usr/bin/env bash
# Reproduces all results and figures of the article (about 5 min on a laptop).
set -e
cd "$(dirname "$0")/code"
python rq1_curves.py      # RQ1: ITU-R and YLO rain attenuation curves -> rq1_results.json, rq1_table.csv, Fig. 3
python rq1_ylo.py         # RQ1: Yeo-Lee-Ong tropical model           -> rq1_results.json, rq1_itu_vs_ylo.csv
python rq2_e2e.py         # RQ2: 30-year time-domain rain simulation    -> rq2_results.json
python rq2_combine.py     # RQ2: rain + equipment combination           -> rq2_summary.json
python rq3.py             # RQ3: redundancy, maintenance, diversity     -> rq3_results.json
python sens.py            # Sensitivity to MTBF/MTTR                    -> sens_results.json
python validate_rain.py   # CCDF check of the synthesized series
python fade_check.py      # Fade-duration check against ITU-R P.1623
python figs_extra.py      # Figs. 2, 5 and 6
python fig1_model.py      # Fig. 1 (model diagram)
python fig3.py            # Fig. 4 (unavailability vs margin)
