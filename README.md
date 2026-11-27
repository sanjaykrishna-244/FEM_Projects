# Finite Element Method (FEM) Projects
Welcome to my FEM project repository.
This repository contains my implementations, experiments, and studies in computational structural mechanics, structural dynamics, and finite element analysis using Python and NumPy.

The goal of this repository is to develop a strong understanding of FEM from first principles by building formulations manually instead of relying entirely on commercial software.

## Current Projects include:
### Frame work for Beams and Frames
A modular finite element analysis (FEA) framework developed in Python for structural mechanics. The project aims to provide a transparent implementation of finite element formulations, including static, modal, and harmonic analyses, while serving as a platform for learning, research, and future extensions to plate, shell, and solid elements.

### Axial, Bending, Torional vibrational analysis of Euler-Bernoulli Beam

## Numerical Methods Used
- Finite Element Formulation for Euler-Bernoulli Beams(slender)
- Shape Function Interpolation
- Consistent Mass/Stiffness Matrix Formulation
- Generalized Eigenvalue Solution:
                Kϕ = λMϕ
- Frequency Responce Function:
            {i} D(ω) = K - ω^2M + iwC
                H(ω) = D^-1(ω)
            {ii}H(ω) = Σ(ϕ_r*ϕ_f) / (ω_n^2 - ω^2 + iωζ)
        Results are computed by either ways
                X(ω) = H(ω)F(ω)


## Tools and Libraries
> | Python |
> NumPy |
> SciPy |
> Matplotlib |
> Pandas |

## Future Work Planned
> | Plate and Shell FEM |
> Harmonic Response Analysis |
> Transient Dynamic Analysis |
> Timoshenko Beam Theory |
> Higher Order Elements |
> Geometric Nonlinearity |

# Author
Sanjay Krishna  
Naval Architecture and Ocean Engineering  
Computational Mechanics & Structural Dynamics Enthusiast  
