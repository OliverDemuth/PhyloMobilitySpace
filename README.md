[![DOI](https://zenodo.org/badge/github/1224387483.svg)](https://doi.org/10.5281/zenodo.25403951)

# PhyloMobilitySpace
Comparative framework for the quantitative analysis of joint mobility data.

This repository contains MATLAB code to transform *in*/*ex vivo* X-ray Reconstruction Of Moving Morphology (XROMM) data or *in silico* Range Of Motion (ROM) data into joint centred spherical frame projections (SFP) and extract their spherical boundaries. These ROM boundaries, which represent a joints physiological constraints, are resampled at regular intervals and the resulting curve points of each respective ROM boundary (i.e., *X*, *Y* and *Z*) are subsequently aligned individually across all specimens using Elastic Shape Analysis on the sphere to establish homology. The aligned ROM boundaries are subsequently statistically analysed using Riemannian (Spherical) Functional Principal Component Analysis (*sf*PCA) to quantify their principal modes of variations.

The variation among the *sf*PC data is then analysed in the phlogenetic and ecological framework, termed ***(Eco)PhyloMobilitySpace***, using multivariate phylogenetic generalised least-squares (mvPGLS) in R.

## Citation
If you use this method, please cite this GitHub repository [![DOI](https://zenodo.org/badge/github/1224387483.svg)](https://doi.org/10.5281/zenodo.25403951) and the following papers:

1. Demuth OE, Hutchinson JR, Kinney-Broderick G, Warner SE, Zariwala Z, Field DJ. In Press. [Evolutionary and ecological variation in joint mobility: insights into avian shoulder function](https://doi.org/10.1098/rspb.2026.2855). Proc. Biol. Sci.
2. Herbst EC, Eberhard EA, Hutchinson JR, Richards, C.T. 2022. [Spherical frame projections for visualising joint range of motion, and a complementary method to capture mobility data](https://doi.org/10.1111/joa.13717). J. Anat. 241, 1054–1065
3. Herbst EC, Eberhard EA, Richards CT, Hutchinson, JR 2022. [In vivo and ex vivo range of motion in the fire salamander Salamandra salamandra](https://doi.org/10.1111/joa.13738). J. Anat. 241, 1066–1082.
4. Moerman KM. 2018. [GIBBON: The Geometry and Image-Based Bioengineering add-On](https://doi.org/10.21105/joss.00506). J. Open Source Softw. 3(22), 506
5. Lee ECS, Young NM, Rainbow MJ. 2023. [A comparative approach for characterizing the relationship among morphology, range-of-motion and locomotor behaviour in the primate shoulder](https://doi.org/10.1098/rspb.2023.1446). Proc. Biol. Sci. 290(2009), 20231446.
6. Dai X, Müller H-G. 2018. [Principal component analysis for functional data on Riemannian manifolds and spheres](https://doi.org/10.1214/17-AOS1660). Ann. Stat. 46, 3334–3361
