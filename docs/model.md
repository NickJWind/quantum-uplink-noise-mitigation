# Model reference

How each equation in the thesis maps to the code. Equation numbers refer to
[the thesis](thesis.pdf). All quantities are SI; times are in seconds.

## 1. Geometry

Satellite at altitude $h$, equidistant from two ground stations a distance $D_G$
apart (geocentric half-angle $\alpha = D_G / 2E_R$).

$$z(h,\theta)=\sqrt{h^2+2hE_R+E_R^2\cos^2\theta}-E_R\cos\theta \qquad\text{(Eq. 20)}$$

| Code | MATLAB | Python |
|---|---|---|
| zenith angle $\theta_e(h, D_G)$ | `uplink.zenithAngle` | `zenith_angle` |
| slant range $z(h,\theta)$ | `uplink.slantRange` | `slant_range` |

## 2. Channel transmissivity

Long-term spot size from diffraction and turbulence-induced beam wander:

$$w^2 = w_0^2\left[1+\left(\frac{z\lambda}{\pi w_0^2}\right)^2\right] + 2\left(\frac{\lambda z}{\pi\kappa_0}\right)^2,\qquad
\kappa_0=\left[1.46\left(\tfrac{2\pi}{\lambda}\right)^2\sec\theta\,C_w\right]^{-3/5} \qquad\text{(Eq. 23)}$$

Aperture coupling with pointing ($\sigma_{pt}=10^{-6}z$) and tracking error:

$$\eta_w = 1-\exp\!\left(-\frac{2R_A^2}{w^2+\sigma_{pt}^2+\sigma_{tr}^2}\right) \qquad\text{(Eq. 24)}$$

Atmospheric extinction along the curved path:

$$\eta_a=\exp\!\left[-\alpha_0\int_0^{z}e^{-h(y,\theta)/\tilde h}\,dy\right] \qquad\text{(Eq. 25)}$$

Code: `uplink.channelEfficiency` / `channel_efficiency` returns
$\eta_w\,\eta_a\,\eta_m\,\eta_\text{eng}$ ($\eta_\text{eng}=1$ except in the
Appendix B optimised preset).

## 3. Background

Night: dark counts plus Earth thermal (Planck) emission and moonlight through
the filter $\Delta\lambda$ and field of view $\theta_\text{FOV}$:

$$r_\text{night}=C_D+\tfrac12\eta_a\eta_m\left[\pi I_{BB}(\lambda)R_A^2\theta_\text{FOV}^2+N_M\right]\Delta\lambda \qquad\text{(Eqs. 29–30)}$$

Day replaces the bracket with sunlit-Earth radiance $N_D$ (Eqs. 56–57).
Code: `uplink.backgroundRate` / `background_rate`.

## 4. Temporal gating

Both photons have Gaussian temporal densities of width $\sigma_t$; photon B is
delayed by $\Delta t = 3$ ns. The fraction inside a gate $[t_\text{min},t_\text{max}]$:

$$P_{gw}=\tfrac12\left[\operatorname{erf}\frac{t_\text{max}-\mu}{\sqrt2\sigma_t}-\operatorname{erf}\frac{t_\text{min}-\mu}{\sqrt2\sigma_t}\right] \qquad\text{(Eq. 27)}$$

The mode overlap $\gamma=\left|\int_\text{gate}\psi_1\psi_2^*\right|^2$ also has
a closed form (the product of two Gaussians is a Gaussian centred at $\Delta t/2$):

$$\sqrt{\gamma}=e^{-\Delta t^2/8\sigma_t^2}\;P_{gw}(\mu=\Delta t/2)$$

The original scripts integrated these numerically with a 2000-step trapezoid
rule. The closed form is exact; the test suite checks the two agree.
Code: `uplink.gateAcceptance` / `gate_acceptance`.

## 5. Coincidence statistics and fidelity

With single-arm efficiencies $\eta_i=\eta_\text{ch}P_{gw,i}$ and
$P_{sp}(0)=e^{-r t_g}$, the Hamming-weight construction (Eqs. 33–38) gives
$P_{G0,1,2}$ and $P_{D0,1,2}$, and

$$\eta = 4P_M(1,0,1,0),\qquad P_S=\frac{P_{G2}(P_{D0}+2P_{D1}+P_{D2})}{P_M} \qquad\text{(Eqs. 39–42)}$$

$$F_{ic}=\frac12+\frac{\gamma}{2P_{gw1}P_{gw2}},\qquad F=P_S F_{ic}+(1-P_S)\tfrac14 \qquad\text{(Eqs. 41, 43)}$$

Code: `uplink.coincidenceStatistics`, `uplink.evaluate` (`coincidence_statistics`, `evaluate`).

## 6. Adaptive gating (Sec. 3.3)

`uplink.adaptiveGating` / `run_adaptive_gating`. Per block:

1. **Probe & hill-climb** – Poisson counts in two 12 ns mini-gates at $c\pm5$ ns;
   move the centre towards the larger count (Eqs. 44–45).
2. **Rescue scan** – evaluate 12 ns gates at offsets $-20\ldots20$ ns; snap 70 %
   of the way to the feasible ($F\ge F_\text{min}$) one with the highest $\eta$ (Eq. 46).
3. **Width selection** – scan candidate widths in ascending order and keep the
   *widest* that still meets $F_\text{min}$, which maximises success probability (Eq. 47).
4. **Smooth & clamp** – $w_k=(1-\beta)w_{k-1}+\beta w^\star$, $\beta=0.3$,
   $\sigma_t\le w\le250$ ns (Eq. 48).

All hyperparameters (Table 3.2) are options of the function.

## 7. Matched filtering (Sec. 3.4)

`uplink.evaluate(..., 'Receiver', 'matched')` / `evaluate(..., receiver="matched")`:

- signal mode is not truncated ($P_{gw}=1$);
- background integrates over the hardware gate $T_{gw}=40$ ns for $\eta$, and over
  $\kappa\sigma_t$ for the fidelity statistic $P_S$ (Eq. 52);
- residual timing error $\delta$ lowers the intrinsic fidelity
  $F_{ic}=\tfrac12+\tfrac12e^{-\delta^2/4\sigma_t^2}$ (Eq. 53).

The timing estimate itself comes from `uplink.estimateArrival` / `estimate_arrival`,
a coarse (5 ns) then fine (0.5 ns) search for the peak of
$y(\tau)=\left|\sum_i\psi(t_i-\tau)\right|^2$ over detected time tags (Eqs. 50–51).
The thesis results use $\delta=0$; `reproduceMatchedFiltering.m` shows the
effect of a realistic estimate.

## Parameters (Table 3.1)

| Parameter | Symbol | Value | Field |
|---|---|---|---|
| Dark count rate | $C_D$ | 1500 Hz | `dark_count_rate` |
| Receiver aperture radius | $R_A$ | 0.75 m | `aperture_radius` |
| Field of view (half-angle) | $\theta_\text{FOV}$ | 10 µrad | `fov_half_angle` |
| Filter bandwidth | $\Delta\lambda$ | 1 nm | `filter_bandwidth` |
| Wavelength | $\lambda$ | 800 nm | `wavelength` |
| Ground temperature | $T$ | 300 K | `temperature` |
| Initial beam radius | $w_0$ | 2.5 cm | `beam_waist` |
| Measurement efficiency | $\eta_m$ | 0.25 | `eta_measurement` |
| Timing mismatch | $\Delta t$ | 3 ns | `arrival_offset` |
| Photon temporal width | $\sigma_t$ | 10 ns | `sigma_t` |
| Static gate | $t_g$ | 40 ns | `gate_width` |
| Tracking error | $\sigma_{tr}$ | 1.03 m | `tracking_error` |
| Night turbulence constant | $C_w$ | 2.2354×10⁻¹² m^1/3 | `turbulence_cw` |
| Extinction / scale height | $\alpha_0$, $\tilde h$ | 5×10⁻⁶ m⁻¹, 6600 m | `extinction`, `scale_height` |
| Earth / Moon albedo | | 0.3 / 0.14 | `earth_albedo`, `moon_albedo` |
| Solar spectral irradiance | $I_S$ | 4.61×10²⁷ Hz m⁻³ | `solar_irradiance` |

The `optimised` preset (Appendix B) sets $\sigma_t=1$ ns, $\Delta\lambda=0.1$ nm,
$\theta_\text{FOV}=3$ µrad and $\eta_\text{eng}=0.9\times0.7\times0.75=0.4725$.
