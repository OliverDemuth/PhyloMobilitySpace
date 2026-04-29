## Joint mobility data processing 
This folder contains all MATLAB scripts and functions for the processing of joint mobility data in MATLAB. 

### ROM2Landmarks.m
This script translates the Euler-Euler-Euler angle data from Autodesk Maya (based on XROMM or simulations) from each specimen into spherical frame projections (SFP), calculates mobility measures and characterises the ROM boundaries. 
Mobility measures calculated:
1. Volume of the Euler-Euler-Euler angle data in the sine-corrected two-neutral spherical rotation system
2. Area inscribed by the respective axes (*X*, *Y* and *Z*) in the SFP
3. Anisotropy indices calculated for the respective axes (*X*, *Y* and *Z*) in the SFP

### AlignLandmarks.m
This script aligns mobility boundaries across multiple specimens and quantifies their principal modes of variations using Riemannian (Spherical) Functional Principal Component Analysis (RFPCA). 

The alignment step involves:
1. Initial alignment of a curve through its Fréchet mean with the respective axis (e.g., the specimens *X*-boundaries with the *X*-axis)
2. Estimating an initial mean curve across all specimens (pointwise-intrinsic Fréchet mean) and its momentum field 
3. Reparameterisation of the ROM boundaries that enforces pointwise correspondence (iterative minimising of the Karcher Energy and updating of the mean curve)
4. Back-transformation of the aligned curves into their original spherical orientation

Due to the alignment step, the curves intrinsically occupy a shared tangent space along the mean curve. This allows to apply RFPCA directly to their log map representations. The RFPCA provides a low dimensional coordinate system describing the variability across the ROM envelopes. This new quantitative framework for the investigation and comparison of joint mobility across species is termed: **PhyloMobilitySpace**.
