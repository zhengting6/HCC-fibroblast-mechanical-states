# Python environments

Versions below are those installed in the environments used for this study. Tool versions reported in the
Methods (stLearn 1.1.1, AutoDock Vina 1.2.7) are taken from the run records of blocks 11 and 26.

## 1. Single-cell, spatial and figure scripts — Python 3.13
anndata 0.12.13 · scanpy 1.12.1 · numpy 2.4.4 · pandas 2.3.3 · scipy 1.17.1 · statsmodels 0.14.6 ·
matplotlib 3.10.9 · seaborn 0.13.2 · networkx 3.6.1 · openpyxl 3.1.5 · torch 2.11.0 · requests 2.33.1 · tqdm 4.67.3

stLearn spatial pseudotime (block 11) was run with stLearn 1.1.1 (Python 3.11 environment); cell2location
deconvolution (block 10) in a dedicated Python 3.11 cell2location environment.

## 2. GraphBAN drug–target screening and Geneformer (blocks 25, 29) — Python 3.11.8
torch 2.3.0 · transformers 4.38.2 · rdkit 2026.3.1 · scanpy 1.11.5 · anndata 0.12.11 · numpy 2.4.4 · pandas 2.3.3 ·
scipy 1.17.1 · networkx 3.6.1. GraphBAN: https://github.com/HamidHadipour/GraphBAN (BindingDB-trained checkpoint).

## 3. Docking and molecular dynamics (blocks 26, 27) — Python 3.11.15 (conda)
openmm 8.5.1 · openmmforcefields 0.16.0 · openff-toolkit 0.18.0 · pdbfixer 1.12 · mdtraj 1.11.1 · openbabel 3.1.1 ·
rdkit 2025.09.5 · plip 3.0.0 · numpy 2.4.3 · pandas 2.3.3. AutoDock Vina 1.2.7 (run record, block 26).
Block 27 production MD was executed on a CUDA GPU host.
