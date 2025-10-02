### `AWGN+Laplace.m` – Level 2 and Level 3 Implementation (AWGN, Laplacian, Rayleigh)

This script implements simulations and analyses for the following channel conditions:

- **AWGN Channel**  
  - BER simulation and comparison with analytical formula.  
- **Laplacian Noise Channel**  
  - Simulation of Laplacian-distributed noise.  
  - PDF and CDF verification vs theoretical distribution.  
  - BER analysis.
- **Rayleigh Fading + AWGN Channel**  
  - BER and outage probability simulations.  
  - Comparison with analytical results for Rayleigh fading channels.

> This script corresponds to Level 2 (Pass) and Level 3 (Credit) in the assessment structure.

### `RandomUsers.m` – Level 4 and Level 5 Implementation (Random Deployment, Rician)

This script continues from `AWGN+Laplace.m` and extends the simulations to include:

- **Random User Deployment + Rayleigh Fading + AWGN**  
  - BER and outage simulations over randomly deployed users in a circular region.  
  - Path loss modeled as \( d^{-\alpha} \), where \( d \) is the user distance.  
- **Rician Fading + AWGN**  
  - Simulation using Rician fading with \( K = 5 \).  
  - BER and outage probability evaluations.
- **Random User Deployment + Rician Fading + AWGN**  
  - Most complex scenario combining user randomness and LoS channel effects.  
  - BER and outage simulations with numerical integration.

> This script implements Level 4 (Distinction) and Level 5 (High Distinction) tasks in the course rubric.

## Usage

Run each file separately in MATLAB. Ensure the number of Monte Carlo samples (typically \( N = 10^6 \)) is large enough for simulation accuracy.
