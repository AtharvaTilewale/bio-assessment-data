# mab-tmdd-dose-prediction data

Input data for a bioinformatics evaluation task: fitting a mechanistic pharmacokinetic model to a dose-ranging study of an antibody (mAb-X) against a soluble target (TGT), then predicting free drug and free target for new regimens. Everything here is synthetic; mAb-X and TGT are invented names, and no real study or molecule underlies the data.

- `dosing.csv`: one row per dose for 42 simulated animals in 7 arms (subject_id, arm, day, dose_mg_per_kg, route IV or SC).
- `observations.csv`: serum samples simulated from a mechanistic target-mediated drug disposition model with between-animal variability and proportional assay error; values below each assay's lower limit of quantification are written `BLQ` (subject_id, day, free_drug_ug_per_mL, total_target_ng_per_mL).
- `spr_kinetics.csv`: the per-site association and dissociation rate constants used by the simulator, written as a surface plasmon resonance result (kon_per_M_per_s, koff_per_s).
- `regimens.csv`: the five new dosing regimens to predict, written by the task author.
- `prediction_times.csv`: the times to predict for each regimen, written by the task author.

The generator is not published, because it contains the task's answers. The content is released under CC0 1.0 (https://creativecommons.org/publicdomain/zero/1.0/).

| file | sha256 |
|---|---|
| dosing.csv | 58a9a02c7205622697bdbf20715c1766e0ac4a35b026e5f4dde810ab2df1f2e4 |
| observations.csv | 9fd8e6989073924a0da46071181fe849f06681a51f41b1f9aa6b9bb7ac9471aa |
| spr_kinetics.csv | 973064914a2fc6c4b18f8a2a110a8cc91749724230b3acc1f01fea4614798f0e |
| regimens.csv | aa40277086f1dbbcc378c18301ffcbdcc57a1ecdcc1ef9a103cbf1d73a1c827b |
| prediction_times.csv | 68cb68670fa59d9d8388a591a95ebcca697ba051b25bc1f7a59aee1e39d0506a |

The files are attached to the release `mab-tmdd-dose-prediction-v1`:
https://github.com/AtharvaTilewale/bio-assessment-data/releases/tag/mab-tmdd-dose-prediction-v1
