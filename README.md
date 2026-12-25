# Parameterizing Operating-Point-Dependent IBR Using Coherent Operating Regions for Sub-Synchronous Oscillation Analysis

This repository provides a framework for the characterisation of black-box inverter-based resources (IBRs) across operating conditions using geometric descriptors, coherent operating regions (CORs), and local parametric admittance representations. The resulting representations support modular system reconstruction for frequency-response and modal analysis.

The framework includes a Python implementation for device-level characterisation and a MATLAB implementation for system-level reconstruction, together with the corresponding datasets and precomputed model coefficients.

## Repository structure

```text
IBR-COR-param/
├── data/
│   └── IEEE 39 bus/
│       ├── coefficients/
│       ├── frequency_responses/
│       │   ├── training/
│       │   └── validation/
│       └── scenarios/
│           ├── scenario1/
│           └── scenario2/
├── documentation/
│   └── IBR models/
├── MATLAB/
│   └── functions/
└── Python/
    └── functions/
```

## Python: Device-level characterisation

The Python implementation covers:

- Extraction of SVD-based geometric descriptors from frequency-response data.
- Identification and selection of coherent operating regions.
- Construction of global and local parametric admittance representations.
- Validation against unseen operating conditions.
- Export of model coefficients for MATLAB-based system reconstruction.

Training and validation datasets are provided for two representative IBRs: GFL 3 and GFM 2.

### Getting started

From the repository root, run:

```bash
cd Python
pip install -r requirements.txt
```

The `device_level_analysis.ipynb` notebook provides a step-by-step demonstration of the characterisation and validation procedure.

## MATLAB: System-level reconstruction

The MATLAB implementation demonstrates the reconstruction of a modified IEEE 39-bus system comprising five GFL and five GFM IBRs.

The implementation includes:

- Evaluation of parametric IBR admittance representations.
- State-space identification from frequency-response data.
- Modular system reconstruction.
- Frequency-response and modal analysis.
- Comparison against model-based reference representations.

Precomputed parametric model coefficients for all ten IBRs and the data associated with both operating scenarios are provided.

The MATLAB implementation can be executed independently of the Python characterization procedure using the supplied coefficients.

## Documentation

The `documentation/IBR models/` directory provides supplementary information on the IBR models considered in the study.
