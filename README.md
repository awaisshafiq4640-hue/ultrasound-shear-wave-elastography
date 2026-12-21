
# Ultrasound Signal Processing and Quantitative
# Shear-Wave Elastography

**Muhammad Awais Shafiq**  
Master 2 PRIDI — University of Strasbourg, France

## Overview

This project presents a MATLAB-based numerical
investigation of ultrasound signal processing,
tissue displacement estimation, shear-wave
elastography, and time-frequency analysis
of mechanical tissue motion.

The project was inspired by research on ultrafast
cardiac ultrasound imaging and quantitative
myocardial characterization.

All experiments use synthetic data with known
ground-truth physical parameters.

## Objectives

- Simulate ultrasound radio-frequency (RF) echoes.
- Perform Fourier-domain signal analysis.
- Implement RF-to-IQ quadrature demodulation.
- Estimate tissue displacement using IQ phase tracking.
- Simulate shear-wave propagation.
- Reconstruct tissue mechanical properties.
- Evaluate robustness against measurement noise.
- Investigate mechanical event propagation using STFT.

## Experimental Workflow

| Experiment | Description |
|---|---|
| 01 | Ultrasound RF signal simulation |
| 02 | Fourier analysis of RF signals |
| 03 | RF-to-IQ demodulation |
| 04 | IQ-based tissue displacement estimation |
| 05 | Shear-wave propagation simulation |
| 06 | Velocity and stiffness reconstruction |
| 07 | Monte Carlo noise sensitivity analysis |
| 08 | STFT-based mechanical event tracking |

## Selected Results

### RF Signal Simulation and Fourier Analysis

A Gaussian-modulated ultrasound pulse was simulated
with a central frequency of 2.75 MHz and a reflector
depth of 30 mm.

![RF Simulation](results/01_RF_Signal.png)

Fourier analysis recovered the expected symmetric
frequency components near ±2.75 MHz.

![Fourier Analysis](results/02_RF_Spectrum.png)

### IQ Demodulation

Complex quadrature demodulation and frequency-domain
low-pass filtering were used to recover the signal
envelope and phase.

![IQ Demodulation](results/03_IQ_Demodulation.png)

### Tissue Displacement Estimation

Axial displacements between -100 and +100 micrometres
were estimated using phase differences between
complex IQ signals.

The displacement estimates agreed with ground truth
within numerical precision in the ideal noiseless
simulation.

![Displacement Estimation](results/04_Displacement_Estimation.png)

### Shear-Wave Elastography

Two homogeneous elastic tissue models were simulated
using shear moduli inspired by published myocardial
stiffness measurements.

| Parameter | Healthy-like | HCM-like |
|---|---:|---:|
| Shear modulus | 1.7 kPa | 7.9 kPa |
| Theoretical wave speed | 1.304 m/s | 2.811 m/s |

Shear-wave propagation was simulated at an imaging
frame rate of 5,000 fps.

![Shear-Wave Propagation](results/05_Shear_Wave_Propagation.png)

Wavefront positions were detected across successive
frames. Linear regression was used to estimate
propagation speed and reconstruct the shear modulus.

![Stiffness Estimation](results/06_Stiffness_Estimation.png)

### Monte Carlo Validation

A Monte Carlo experiment using 200 realizations
per noise level was conducted to evaluate the
influence of additive Gaussian noise.

Gaussian spatial filtering substantially reduced
stiffness estimation RMSE compared with direct
peak detection.

![Monte Carlo Analysis](results/07_Monte_Carlo_Noise.png)

### Time-Frequency Analysis

Short-Time Fourier Transform (STFT) analysis
was applied to synthetic tissue displacement signals.

Spectral energy tracking allowed estimation of
localized mechanical event timing and propagation.

![STFT Analysis](results/08_STFT_Analysis.png)

## Software Requirements

- MATLAB R2020a or later recommended.
- No additional MATLAB toolboxes are required by
  the core numerical methods.

## How to Run

1. Clone or download this repository.
2. Open MATLAB and set the repository directory
   as the current folder.
3. Execute Experiments 01 through 08 in order.
4. Generated figures and numerical results are
   saved automatically in the `results` directory.

## Scientific Limitations

This project is a numerical proof of concept,
not a clinical validation study.

The simulations assume simplified tissue models
and do not fully account for anisotropy,
viscoelasticity, ultrasound speckle, complex
cardiac motion or experimental acquisition physics.

The STFT experiment uses band-energy tracking
inspired by published research rather than an
exact reproduction of a clinical activation
mapping algorithm.

## References

1. Villemain et al. (2018).
   Myocardial Stiffness Assessment Using Shear Wave
   Imaging in Pediatric Hypertrophic Cardiomyopathy.
   JACC: Cardiovascular Imaging.
   https://doi.org/10.1016/j.jcmg.2017.08.018

2. Villemain et al. (2019).
   Myocardial Stiffness Evaluation Using Noninvasive
   Shear Wave Imaging in Healthy and Hypertrophic
   Cardiomyopathic Adults.
   JACC: Cardiovascular Imaging.
   https://doi.org/10.1016/j.jcmg.2018.02.002

3. Robert et al. (2022).
   Spectral Analysis of Tissue Displacement for
   Cardiac Activation Mapping: Ex Vivo Working
   Heart and In Vivo Study.
   IEEE Transactions on Ultrasonics, Ferroelectrics,
   and Frequency Control.
   https://doi.org/10.1109/TUFFC.2021.3137989

## Author

Muhammad Awais Shafiq

Master 2 PRIDI, University of Strasbourg

Research interests: medical imaging, signal
processing, scientific computing, quantitative
image analysis and artificial intelligence.

## License

MIT License.
