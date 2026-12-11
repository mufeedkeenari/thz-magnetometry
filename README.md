# Can a terahertz pulse tell which way a thin film is magnetized?

In a spintronic emitter, rotating the magnetization rotates the polarization of the emitted terahertz (THz) pulse. I wanted to know how closely two signed electric-field measurements could recover the in-plane magnetic direction, especially when the film switches.

I used [Koleják and colleagues' measurements](https://doi.org/10.5281/zenodo.5705210) of a W/FeCo/TbCo₂/FeCo/Pt film. I compared the optical estimate with a vibrating sample magnetometer (VSM) at the same magnetic field and on the same leg of the sweep.

**Across ten test pulses the mean angular difference was 4.06°.** A separate, more densely sampled optical sweep revealed a much larger disagreement near reversal. On the descending sweep it reached **61.95°**.

![Transverse magnetic response and angular differences along both sweep directions. The ten pulse measurements miss the sharp peaks in disagreement near reversal.](results/reversal.png)

Read each column from left to right. The field decreases in the first column and increases in the second. The top plots show one component of the magnetization. The lower plots use both components to calculate the angle. The open circles come from complete pulse recordings. The solid lines use the separate THz hysteresis measurements.

## From one pulse to a direction

The [paper](https://doi.org/10.1021/acsphotonics.1c01782) compares the optical and magnetic components at a delay of 2.060 ps. I used that delay throughout. Two pulses at magnetic saturation (+17.75 and −17.90 kA/m) set a common scale for the two components. The remaining ten pulses provided the test.

![The recorded Ex and Ey pulses at 3.74 kA/m beside the optical and magnetometer vectors, which differ by 3.59 degrees.](results/pulse.png)

At **+3.74 kA/m** the detector recorded Ex = 271.98 and Ey = 185.29 in arbitrary units. With the experiment's channel polarities, the normalized magnetic estimate is (Ey, Ex) divided by 351.02. That gives **(0.528, 0.775)**. The corresponding VSM vector is **(0.611, 0.786)**. Their directions differ by 3.59°.

I checked whether using more of the waveform improves the estimate. Each row uses the same ten fields and the same VSM reference.

| Estimate | Mean angular difference | Normalized vector RMSE |
| --- | ---: | ---: |
| Signed sample at 2.060 ps | **4.06°** | 0.130 |
| Subtract the pre-pulse baseline first | 4.47° | 0.134 |
| Project onto the saturation pulse shape | 4.37° | 0.131 |
| Interpolate the separate THz hysteresis sweep | 4.33° | **0.108** |
| Ideal rotation from the applied field alone | 6.45° | 0.132 |

The single sample gave the closest directions on average. The separately measured optical loop gave the smallest vector error, which also depends on amplitude. The small differences between optical methods here may change on a different set of pulses.

## What the ten pulses miss

I compared the separate optical and magnetic loops at all VSM fields inside ±8 kA/m, excluding the ranges used for normalization.

| Sweep | VSM points | Mean angle | Largest difference | Field at maximum (kA/m) |
| --- | ---: | ---: | ---: | ---: |
| Descending | 65 | 9.25° | 61.95° | −3.099 |
| Ascending | 65 | 4.16° | 30.80° | +3.104 |

The two instruments bracket the sign change of the transverse component in overlapping field intervals on both sweeps. Yet at −3.099 kA/m the VSM transverse component is already negative while the interpolated optical estimate is positive. A small change in field near a steep switch can give a large change in angle. The available sweeps cannot distinguish field alignment, variation between sweeps and differences in the regions sampled by the instruments.

**Magnetic history matters.** As a check, I deliberately matched each pulse to the opposite VSM sweep at the same field. The mean angular difference rose from 4.06° to **109.71°**.

The comparison measures direction and normalized response for one published emitter. It provides no absolute calibration of magnetic moment. [Details of the calibration, sign convention and reversal intervals](METHODS.md).

## Run the study

Use Python 3.12 in a virtual environment. The four [measurement arrays and their axes](data/measurements.npz) are included. After installing the dependencies, the analysis runs offline.

```sh
python -m pip install -r requirements.txt
python study.py
python -m unittest -v
```

The script writes two figures, [pulse comparisons](results/waveforms.csv), [field sweeps](results/sweeps.csv) and a [numerical summary](results/summary.json) to `output/`. The links open the saved results.

To rebuild the arrays from the authors' 108 kB Zenodo archive, run the commands below. The preparation script verifies the archive and each selected file against the [source inventory](data/sources.json), then compares the arrays with the included copy.

```sh
python prepare.py
python study.py --data output/measurements.npz --output output/rebuilt
```

For an existing ZIP, use `python prepare.py --archive path/to/release.zip`.

## Sources and reuse

Pierre Koleják, Geoffrey Lezier, Kamil Postava, Jean-François Lampin, Nicolas Tiercelin and Mathias Vanwolleghem (2022). [*360° Polarization Control of Terahertz Spintronic Emitters Using Uniaxial FeCo/TbCo₂/FeCo Trilayers*](https://doi.org/10.1021/acsphotonics.1c01782), **ACS Photonics 9**, 1274–1285. The sample, experiment, channel convention and fixed sampling delay come from the authors. See also [the open manuscript, Figures 1 and 2](https://arxiv.org/abs/2111.07118).

The same authors released the [measurements on Zenodo](https://doi.org/10.5281/zenodo.5705210) in 2021 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I extracted four tables, preserved the measurement order and paired the optical channels by field. I calculated the cross-instrument errors, compared pulse reductions and drew the figures here.

The [PolyForm Noncommercial License 1.0.0](LICENSE) applies to my original code and documentation. The authors' measurements and the repackaged arrays retain CC BY 4.0.
