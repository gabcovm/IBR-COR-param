# Device-Level IBR Characterisation

This directory provides the Python implementation of the proposed framework for the characterisation of black-box inverter-based resources (IBRs).

## Implementation

The framework includes:

- Extraction of SVD-based geometric descriptors.
- Identification and selection of coherent operating regions (CORs).
- Construction of global and local parametric admittance representations.
- Validation against unseen operating conditions.
- Export of model coefficients for MATLAB-based system reconstruction.

## Getting started

Install the required Python packages:

```bash
python -m pip install -r requirements.txt
```

Open and execute the `parametric_cors.ipynb` notebook, which provides a step-by-step demonstration of the characterisation and validation procedure.

Training and validation datasets are provided for two representative IBRs (GFL 3 and GFM 2) in the `data/` directory at the repository root.

## Directory structure

```text
Python/
├── functions/
│   ├── __init__.py
│   ├── data_loader.py
│   ├── parametric_model.py
│   └── plotting.py
├── parametric_cors.ipynb
├── requirements.txt
└── README.md
```