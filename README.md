# End-to-end availability of Ku- and Ka-band satellite links in the Colombian Caribbean

Code and data supporting the article *"End-to-end availability of Ku- and Ka-band satellite links in the Colombian Caribbean: rain attenuation versus equipment failures"* (C. C. Revueltas-Correa and M. R. Macea-Anaya, Universidad de Córdoba, Colombia).

## Contents

| Path | Description |
|---|---|
| `code/rq1_curves.py` | ITU-R P.618-13 rain attenuation curves for six Caribbean sites and Bogotá (ITU-Rpy 0.4.0) |
| `code/ylo.py`, `code/rq1_ylo.py` | Yeo-Lee-Ong tropical rain attenuation model and comparison with ITU-R |
| `code/e2e_core.py` | Gauss-Markov rain synthesis (ITU-R P.1853 dynamics, β = 2×10⁻⁴ s⁻¹, Ts = 10 s) with quantile mapping |
| `code/rq2_e2e.py`, `code/rq2_combine.py` | 30-year time-domain rain simulation and combination with terminal, gateway and satellite unavailability |
| `code/rq3.py`, `code/sens.py` | Redundancy, repair time, site diversity (ITU-R P.618 §2.2.4.1) and MTBF/MTTR sensitivity |
| `code/validate_rain.py`, `code/fade_check.py` | Validation against the target CCDF and ITU-R P.1623 fade durations |
| `code/fig*.py`, `code/figs_extra.py` | Figures 1–6 of the article |
| `code/*.json`, `code/*.csv` | Numerical results reported in the article |
| `figures/` | Figures 1–6 (PNG, 300 dpi) |

## Reproduction

```bash
pip install -r requirements.txt
bash run_all.sh
```

The full run takes about 5 minutes on a laptop and regenerates every JSON/CSV result and figure. The random seed is fixed (20261130), so the outputs are bit-identical to those reported in the article.

## Main parameters

- Geostationary satellite at 61° W; sites: Montería, Sincelejo, Cartagena, Barranquilla, Santa Marta, Riohacha and Bogotá (reference).
- Downlinks: 12 GHz (Ku, horizontal polarization) and 19.95 GHz (Ka, circular polarization).
- Equipment: terminal MTBF 50,000 h with MTTR 24 h, 4 h or 1+1 redundancy; gateway MTBF 200,000 h, MTTR 4 h; satellite unavailability with and without an in-orbit spare.

## License

Code under the MIT License. Data and figures under CC BY 4.0.

## How to cite

See `CITATION.cff`, or use the DOI assigned by Zenodo to the release.
