# Third-Party Notices

This project uses or references the following third-party resources:

## Algorithms

| Algorithm | Source | Usage |
|---|---|---|
| Wildman-Crippen LogP | Wildman, S.A.; Crippen, G.M. (1999). "Prediction of Physicochemical Parameters by Atomic Contributions". *J. Chem. Inf. Comput. Sci.* 39(5), 868-873. DOI: 10.1021/ci990307l | `emk.descriptor.calculate()` — LogP field |
| Ertl TPSA / HBA / HBD | Ertl, P.; Rohde, B.; Selzer, P. (2000). "Fast Calculation of Molecular Polar Surface Area as a Sum of Fragment-Based Contributions". *J. Med. Chem.* 43(20), 3714-3717. DOI: 10.1021/jm000942e | `emk.descriptor.calculate()` — TPSA, NumHAcceptors, NumHDonors fields |
| Lovering FractionCSP3 | Lovering, F.; Bikker, J.; Humblet, C. (2009). "Escape from Flatland: Increasing Saturation as an Approach to Improving Clinical Success". *J. Med. Chem.* 52(21), 6752-6756. DOI: 10.1021/jm901241e | `emk.descriptor.calculate()` — FractionCSP3 field |
| Morgan Fingerprint | Morgan, H.L. (1965). "The Generation of a Unique Machine Description for Chemical Structures". *J. Chem. Doc.* 5(2), 107-113. DOI: 10.1021/c160017a018 | `emk.fingerprint.morgan()` |
| MACCS Keys | MDL Information Systems. 166 public keys. | `py.rdkit.Chem.MACCSkeys` (cookbook) |
| Tanimoto Coefficient | Tanimoto, T.T. (1958). "An Elementary Mathematical Theory of Classification and Prediction". IBM Internal Report. | `py.rdkit.DataStructs.TanimotoSimilarity` (cookbook) |
| Dice Coefficient | Dice, L.R. (1945). "Measures of the Amount of Ecologic Association Between Species". *Ecology* 26(3), 297-302. | `py.rdkit.DataStructs.DiceSimilarity` (cookbook) |
| Lipinski Rule of Five | Lipinski, C.A.; Lombardo, F.; Dominy, B.W.; Feeney, P.J. (1997). "Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings". *Adv. Drug Deliv. Rev.* 23(1-3), 3-25. DOI: 10.1016/s0169-409x(96)00423-1 | `emk.filter.lipinski()` |
| Bemis-Murcko Scaffold | Bemis, G.W.; Murcko, M.A. (1996). "The Properties of Known Drugs. 1. Molecular Frameworks". *J. Med. Chem.* 39(15), 2887-2893. DOI: 10.1021/jm9602928 | `py.rdkit.Chem.Scaffolds.MurckoScaffold` (cookbook) |

## Software Libraries

None of these libraries is included in this repository. The setup functions download them on the user's
machine (an offline bundle made with `emk.setup.makeOfflineBundle` contains copies of the pinned core and
Biopython files). Licenses are as stated in `config/compat.json` or on PyPI (checked 2026-12-25). Each
package's own license files are authoritative. Dependencies that pip installs along with these packages are
not all listed.

### Installed by setup (`emk.setup.install` / `installOnline`)

| Library | License | Usage |
|---|---|---|
| RDKit | BSD-3-Clause | Cheminformatics core: molecular parsing, descriptor calculation, fingerprints, similarity |
| Python (embeddable package on Desktop) | PSF-2.0 | Runtime for RDKit via MATLAB `pyenv` bridge. On MATLAB Online the system Python is used |
| pip | MIT | Package installer used by the setup functions |
| NumPy | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | RDKit dependency |
| Pillow | MIT-CMU | RDKit dependency (molecule images) |

### Optional libraries (not installed by default)

| Library | License | Usage |
|---|---|---|
| PubChemPy | MIT | PubChem access (`emk.db.pubchemFetch`); `installExtra("pubchempy")` |
| mordredcommunity | BSD-3-Clause | Extended molecular descriptors; `installExtra("mordred")` |
| Biopython | Biopython License Agreement | Sequence and KEGG access in some tutorials; `installExtra("biopython")` |
| gemmi | MPL-2.0 | `installExtra("gemmi")` |
| SciPy | BSD | `installExtra("scipy")`; also used by `repro/rp05_shap` |
| PyTorch (CPU-only) | BSD-3-Clause (the wheel also bundles components under other permissive licenses) | Deep learning runtime for individual use and `repro/rp03_gnn` / `repro/rp04_chemberta`; `installExtra("torch")` |
| PyTorch Geometric (PyG) | MIT | Graph neural networks for individual use and `repro/rp03_gnn`; `installExtra("torch_geometric")` |
| HuggingFace Transformers | Apache-2.0 | For individual use and `repro/rp04_chemberta`; `installExtra("transformers")` |
| HuggingFace Datasets | Apache-2.0 | `installExtra("datasets")` |
| pandas | BSD-3-Clause | Table handling in the Python parts of `repro/`; `installExtra("pandas")` |
| scikit-learn | BSD-3-Clause | ML models in `repro/`; `installExtra("scikit_learn")` |
| shap | MIT | SHAP feature attribution in `repro/rp05_shap`; `installExtra("shap")` |
| ONNX | Apache-2.0 | ONNX export/import in `repro/rp04_chemberta`; `installExtra("onnx")` |
| ONNX Script | MIT | Required by `torch.onnx.export` in `repro/rp04_chemberta` (f1a); `installExtra("onnxscript")` |

### Installed by the user following `emk.setup.recipe` (separate environment)

These are not part of EasyMolKit. Some are copyleft: check the terms before combining them with your own
work or redistributing it.

| Library | License | Note |
|---|---|---|
| Open Babel | GPL-2.0 | Manual installation |
| MDAnalysis | LGPL-3.0-or-later as listed on PyPI for 2.11.0; older releases were GPL | Manual installation |
| PyMOL (open source) | Open-Source PyMOL license (see the project's LICENSE) | Manual installation |

MATLAB (MathWorks, commercial license) is required and is not provided by this project.

## Data Sources

| Source | License | Files | Usage |
|---|---|---|---|
| PubChem (NIH/NCBI) | No blanket license. Information created by the US government is public domain, but PubChem includes contributor material that may carry its own terms ([NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/), checked 2026-12-27). The `PubChem CC0` label in the file's `Source` column is not confirmed | `data/list/everyday_chemicals.csv` | 30 household chemical SMILES |
| ChEMBL (EMBL-EBI) | CC-BY-SA 3.0 | `data/list/fda_drugs.csv`, `data/list/forensic_challenge.csv` | 200 FDA-approved drug SMILES + properties; forensic challenge set |
| ChEMBL (EMBL-EBI) | CC-BY-SA 3.0 | `data/list/chembl_extended.csv` | Extra drug-like SMILES (865 rows). `chembl_extended.csv` is a corpus cache read by `r05_smiles_generator`. Provenance inferred from the code; exact ChEMBL release and query not recorded |
| ChEMBL (EMBL-EBI) | CC BY-SA 3.0 | `data/benchmark/chembl_oral_drugs.csv` | 1,893 oral small-molecule drugs used by RP09 and RP10 |
| RDKit Data/Pains/wehi_pains.csv | BSD-3-Clause | `data/list/pains.csv` | 480 PAINS structural alert SMARTS patterns |

### ChEMBL Attribution (CC-BY-SA 3.0)

The files `data/list/fda_drugs.csv`, `data/list/forensic_challenge.csv` and `data/list/chembl_extended.csv` contain data derived
from the ChEMBL database (https://www.ebi.ac.uk/chembl/), provided by EMBL-EBI under the
Creative Commons Attribution-ShareAlike 3.0 Unported License (CC-BY-SA 3.0).

These files are distributed under CC-BY-SA 3.0. Recipients must:
- Give appropriate credit to ChEMBL / EMBL-EBI
- Distribute any derivative of these files under the same CC-BY-SA 3.0 license

ChEMBL license: https://chembl.gitbook.io/chembl-interface-documentation/about#data-licensing

### ChEMBL oral drug snapshot (CC BY-SA 3.0)

The file `data/benchmark/chembl_oral_drugs.csv` is distributed under CC BY-SA 3.0 (https://creativecommons.org/licenses/by-sa/3.0/),
separate from the MIT-licensed code.

- Source: ChEMBL database, EMBL-EBI (https://www.ebi.ac.uk/chembl/)
- Changes: filtered (`molecule_type=Small molecule`, `oral=true`, `max_phase=4`, entries with a SMILES only)
  and formatted to 3 columns (`SMILES`, `ChemblID`, `PrefName`). ChEMBL IDs are unchanged
- Version: fetched 2026-06-23. A fetch from ChEMBL_37 (released 2026-05-01) on 2026-12-26 had the same content
- Citation: Mendez D. et al. (2019) ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Research 47(D1), D930-D940. https://doi.org/10.1093/nar/gky1075

### Datasets downloaded at run time (not distributed)

The following datasets are fetched on first use and cached locally; they are **not part of this repository**
and EasyMolKit does not redistribute them. The table below records what was found when the upstream terms
were checked (2026-12-22). Verify upstream yourself before redistributing a dataset or a derived work.

Seven of the eight are fetched from the DeepChem S3 bucket (`deepchemdata.s3-us-west-1.amazonaws.com`),
so two layers of terms apply: DeepChem's packaging and the original provider's. The `deepchem/moleculenet`
repository's LICENSE is MIT and covers the packaging and the splits. **It does not by itself lift a
restriction the original provider attached**, and MoleculeNet is explicitly built from multiple public
databases that keep their own terms.

| Function | Source | Upstream terms as found |
|---|---|---|
| `emk.dataset.esol` | Delaney (2004), via DeepChem/MoleculeNet | **CC-BY-NC 4.0** on the ACS Figshare record for the paper's supporting dataset. A noncommercial term, not public domain. DeepChem labels its `delaney-processed.csv` MIT |
| `emk.dataset.freesolv` | Mobley & Guthrie (2014), via DeepChem | **CC-BY 4.0**, not CC0. `MobleyLab/FreeSolv` licenses the data under its LICENSE (CC-BY 4.0) and the code under LICENSE_code (MIT), and notes that data the authors do not own stays under its original restrictions |
| `emk.dataset.bbbp` | Martins et al. (2012), via MoleculeNet | MIT for the MoleculeNet packaging. Original publication's terms **not verified** |
| `emk.dataset.bace` | Subramanian et al. (2016), via MoleculeNet | MIT for the MoleculeNet packaging. Original publication's terms **not verified** |
| `emk.dataset.clintox` | MoleculeNet / DeepChem | MIT for the MoleculeNet packaging. Curated from several public sources whose terms are **not verified** |
| `emk.dataset.tox21` | Tox21 Data Challenge 2014, via MoleculeNet | **No published license.** NCATS publishes the data openly but states no terms. US federal works are generally not copyrightable, which does not cover third-party material in the library. The MoleculeNet copy also differs from the original challenge data in composition and evaluation protocol |
| `emk.dataset.lipophilicity` | ChEMBL via MoleculeNet | **CC-BY-SA 3.0** (ChEMBL-derived). Conflicts with DeepChem's MIT packaging label, which cannot override a share-alike term; treat CC-BY-SA 3.0 as binding |
| `emk.dataset.chemblOralDrugs` | ChEMBL REST API (not DeepChem) | CC-BY-SA 3.0. A snapshot is bundled (see above); the API is called only when the file is missing or a refresh is requested |

### Models and web services used at run time (not distributed)

| Resource | Used by | Terms as found (checked 2026-12-25) |
|---|---|---|
| `seyonec/ChemBERTa-zinc-base-v1` (Hugging Face) | `repro/rp04_chemberta` | **No license stated** on the model's Hugging Face entry. Check with the author before redistributing the model or anything derived from it |
| KEGG REST API | `r07_metabolomics` (only when Biopython is installed) | Provided **only for academic use by academic users**. Others must follow KEGG's non-academic use guidance: https://www.kegg.jp/kegg/rest/ |

### RDKit PAINS Data Attribution (BSD-3-Clause)

The file `data/list/pains.csv` is derived from
https://github.com/rdkit/rdkit/blob/master/Data/Pains/wehi_pains.csv (BSD-3-Clause).
Original PAINS filters: Baell JB, Holloway GA. J Med Chem 53 (2010) 2719-2740.
DOI: 10.1021/jm901137j

---

All trademarks are the property of their respective owners.
