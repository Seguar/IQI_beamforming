**Repo for the paper**

**<https://ieeexplore.ieee.org/document/11206014>**

MATLAB code for IQ imbalance compensation, array calibration and beamforming with a four-element 28 GHz receiver.

Run `r = run_beamforming();` to plot gain and phase from 13 [example captures](https://github.com/Seguar/vsa_rfsoc/tree/45e726b78c0edae974d86d18eabf1043da6ac193/phase_cal) at 10° intervals.
The example uses 8192 samples per channel and a tone near −1 MHz. Reproducing the paper’s figures and SINR values requires the original recordings and evaluation code, which are missing from this archive.

**Functions**

- `run_beamforming` loads the sweep, interpolates gain and phase to 1° and optionally runs MVDR and beamforming.
- `adaptiveIQCompensation` corrects each channel with a widely linear FIR filter.
- `cphase` aligns the peak FFT bin of each channel to a reference antenna.
- `phase_pattern_generator` removes the array steering phase and interpolates the relative phase.
- `phase_pattern_generator_IQ_comp` applies the adaptive filter before calibration.
- `pc_beamformer_dev` computes the principal-component weights from the corrected covariance.

**Using your own recordings**

Use the same receiver setup for the calibration sweep and the signal. Both inputs are complex samples at 250 MS/s with four columns, one per channel.

- Save `rawData` in `data/phase_cal/<angle>.mat` for each angle from −60° to 60°.
- Save the signal and interferers in `data/scene.mat`. The example below reads `saveFile(20).raw`.

```matlab
r = run_beamforming(DataDir="data", GridStep=10, Capture="scene.mat", ...
    Record=20, LookAngle=2, Components=3);
```

Set `PeakRank=2` to steer to the second-highest calibrated MVDR peak. Use `IQ=false` to turn off IQ compensation.

The [archived scripts](https://github.com/Seguar/IQI_beamforming/tree/a5c60801f0cad982f3eacbc426589dfce898d584) used a 5° grid and three passes over the signal (`SignalSteps=[8e-11 2e-10 5e-11]`). Their `IQ_compensation` helper was unavailable. This version defaults to a six-tap adaptive filter with step size `1e-10` for both calibration and signal processing.

Tested in MATLAB R2025b. MVDR peak detection requires Signal Processing Toolbox. The beam pattern plot uses Phased Array System Toolbox. Run `runtests("tests")` to check the calibration and a synthetic three-source capture.
