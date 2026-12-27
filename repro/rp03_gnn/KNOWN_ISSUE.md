# Known issues (RP03 MATLAB branch)

These points do not change the validated results in [README.md](README.md).
Keep them in mind when you compare runs or modify the code.

## Python reference used for comparison

`rp03_gnn_matlab.m` compares against the newest Python RP03 result found under
`result/runs/`, not against the value written in the README. If you rerun the
Python branch with different settings, the printed comparison changes with it.

## Early stopping differs between the two branches

Both branches use `patience = 20`, but they count different things:

- Python (`rp03_gnn_core.py`) checks the validation AUC every epoch, so training
  stops after 20 epochs without improvement.
- MATLAB (`rp03_gnn_matlab_core.m`) checks it every `eval_freq = 5` epochs, so
  training stops only after 20 checks, or about 100 epochs, without improvement.

## Single-molecule diagnostic

`diag1_matlab_forward.m` uses a reshape that is valid for one molecule only
(batch size 1). Do not reuse it for batched inputs; use the convolution in
`rp03_gnn_matlab_core.m` instead.
