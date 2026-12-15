# Aqueous Solubility (Delaney ESOL): Validated ML Pipeline

**Data:** Delaney ESOL (MoleculeNet), 1117 cleaned molecules after RDKit parsing, salt stripping and duplicate merging.
**Target:** measured logS (log10 mol/L). The file's precomputed ESOL predictions were excluded to avoid leakage.
**Split:** ~80/20, grouped by Bemis-Murcko scaffold (no shared scaffolds), stratified by logS quartile.

## Pipeline
1. RDKit descriptors (MW, cLogP, TPSA, HBD, HBA, rotatable bonds, aromatic rings) plus engineered features (aromatic proportion, polarity density, logP x aromaticity)
2. Weak 1-feature baseline vs 5 regressors (StandardScaler inside each pipeline)
3. Isolation Forest (300 trees, contamination=0.08, random_state=42) on peer-relative z-scores of structure only
4. Welch t-tests of measured solubility in flagged vs normal molecules, plus a supervised audit of the flags

## Benchmark (test set; RMSE in logS units, tail = least soluble 10% of training range)
| Model | R2 | RMSE | RMSE_tail |
|---|---|---|---|
| Weak baseline (MW) | 0.216 | 1.961 | 3.935 |
| Ridge | 0.854 | 0.845 | 1.22 |
| KNN | 0.92 | 0.625 | 0.908 |
| MLP | 0.939 | 0.546 | 0.533 |
| Decision Tree | 0.843 | 0.878 | 0.936 |
| Random Forest | 0.868 | 0.806 | 1.017 |

Best model: **MLP** with R2 = 0.939, RMSE = 0.546.
Weak baseline (MW only): R2 = 0.216, RMSE = 1.961, tail RMSE = 3.935.

## Structural outliers and brick-dust candidates
Flagged 90/1117 molecules (3/36 in test).
26 flagged molecules are brick-dust candidates: at least 1 SD less soluble than cLogP alone predicts and logS <= -3.

Circular sanity check (`z_spread`, a forest input): p = 5.81e-28

Independent Welch t-tests (logS and the cLogP residual were never given to the forest):

| Scope | Variable | Mean flagged | Mean normal | Cohen's d | p |
|---|---|---|---|---|---|
| all molecules | logS | -4.59 | -2.91 | -0.66 | 1.42e-06 |
| all molecules | logP_residual | -1.31 | 0.12 | -1.06 | 4.77e-13 |

## Supervised audit of the flags (raw descriptors -> flags)
Recall 1.000 | Precision 1.000 | ROC-AUC 1.000 | PR-AUC 1.000 (chance 0.083)

Raw descriptors reproduce most flags, so the outlier flags largely re-express information already in the base features. Their value lies in the held-out solubility tests in the previous cell, not in novelty of input information.

## Limitations
- ESOL is small (~1,100 molecules), mostly simple organics; results come from a single scaffold split.
- Crippen cLogP is a computed value; melting point, the key brick-dust variable, is not in the data.
- "Brick dust" is inferred from logS versus cLogP, not confirmed from crystal data. p-values are not corrected for multiple testing.

## Files
`fig1_descriptor_vs_logS.png`, `fig2_model_benchmark.png`, `fig3_pred_vs_measured.png`, `fig4_brick_dust_scatter.png`, `fig5_shap_flag_drivers.png`

