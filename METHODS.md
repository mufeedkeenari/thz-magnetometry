# Comparing optical and magnetic measurements

## Keep track of the field history

The [Zenodo archive](https://doi.org/10.5281/zenodo.5705210) contains measurements of several samples. I used four files describing the spintronic emitter and kept each instrument's recorded field axis.

| Source table | Array in `measurements.npz` | Contents |
| --- | --- | --- |
| `VSM_hysteresis_STE.csv` | `vsm` | 261 rows of field, transverse moment and longitudinal moment |
| `TDS_hysteresis_mx_STE.csv` | `optical_x` | 364 fields and signed optical amplitudes for the transverse response |
| `TDS_hysteresis_my_STE.csv` | `optical_y` | 364 fields and signed optical amplitudes for the longitudinal response |
| `TDS_polarization_rotation.csv` | `delay_fs`, `field_kAm`, `electric_field` | 1,025 delays at 12 applied fields, with Ex and Ey paired in that order |

All fields are in kA/m. The VSM records magnetic moments in A mm² and the optical amplitudes are in arbitrary units. The last table stores the field settings in the column headers. [prepare.py](prepare.py) checks that each Ex and Ey pair belongs to the same setting and converts the waveforms into an array indexed by delay, field and channel.

A hysteresis loop can have two different magnetic states at the same applied field. I split each series at the negative-field turnaround before sorting or averaging. I average repeated field values within each leg and interpolate linearly without extrapolation. Each optical component has its own field grid.

## Calibrate three measurements separately

**Magnetometer.** For each component, average the positive and negative plateaus separately over $8 \leq |H| \leq 16$ kA/m, pooling both sweep directions. Subtract the midpoint of those means. Divide both centered components by half the difference between the positive and negative longitudinal means.

**Optical hysteresis.** Repeat the same procedure on the two optical component files. Each has its own offset. Both use the same longitudinal optical gain. The resulting normalized components can be interpolated onto the VSM field grid.

**Individual waveforms.** For this detector wiring the authors pair Ey with the transverse moment and Ex with the longitudinal moment. The emitted electric field is perpendicular to the in-plane magnetization in the experimental geometry. The sign convention of the two recorded channels is specific to this measurement. See the [open manuscript](https://arxiv.org/abs/2111.07118).

At 2.060 ps, the two saturation values of Ex are 345.68 and −356.36. Their half-difference sets the gain. A common positive gain changes the vector magnitude and leaves its angle unchanged.

$$
G = \frac{345.68-(-356.36)}{2}=351.02,\qquad
(\widehat m_x,\widehat m_y)=(E_y,E_x)/G.
$$

The two saturation waveforms contribute no test points. At the other ten fields the VSM reference is interpolated on the matching leg. No VSM direction is used to fit the pulse amplitude, sampling delay or channel weights.

## Checks on the pulse estimate

- **Baseline subtraction.** Subtract the mean of each trace over 100 ≤ delay < 1,000 fs. Repeat the signed-sample calculation, including the gain, on the corrected waveforms.
- **Template projection.** Take half the difference between the two corrected saturated Ex traces as the template $q$. For each corrected trace $v$ use $(q \cdot v)/(q \cdot q)$ from 1,200 through 3,000 fs. Pair the resulting coefficients in the same channel order as above.
- **Ideal hard-axis rotation.** Use the approximate 5 kA/m anisotropy field in the [paper](https://doi.org/10.1021/acsphotonics.1c01782). Clip $m_y=H/5$ to $[-1,1]$ and take $m_x=\pm\sqrt{1-m_y^2}$, positive on the descending branch and negative on the ascending branch. This simple Stoner–Wohlfarth comparison omits early switching.
- **Opposite sweep.** Keep the same ten optical vectors and interpolate the opposite VSM branch at each field. This deliberately breaks the history match.

## Direction, amplitude and switching

For the normalized estimate $u$ and VSM reference $v$, use the shortest angular distance between directed vectors. This distinguishes opposite directions and handles a crossing of the ±180° boundary.

$$
\theta = \frac{180}{\pi}\operatorname{atan2}
\left(|u_xv_y-u_yv_x|,\ u_xv_x+u_yv_y\right).
$$

I report the arithmetic mean of these angles. Vector RMSE is the square root of the mean squared Euclidean distance between the vectors. It also responds to changes in their lengths.

For the dense comparison I use only VSM settings with $|H|<8$ kA/m. The table below brackets the sign change of the transverse component between consecutive points on each instrument's own grid. I search from −5 to −1 kA/m on descent and +1 to +5 kA/m on ascent.

| Sweep | VSM interval (kA/m) | THz interval (kA/m) |
| --- | ---: | ---: |
| Descending | −3.099 to −3.020 | −3.266 to −3.060 |
| Ascending | +3.023 to +3.104 | +2.899 to +3.131 |

The intervals overlap even though the pointwise vectors can disagree sharply. The optical signal weights the illuminated emitting area. The VSM measures the net moment of the specimen and can include a substrate contribution. Repeat sweeps on a common field grid would help separate these effects from timing or field offsets.
