# Duct-fan flow control: PI vs feedforward PI vs LQR

A simulation study that compares six controllers for a small ventilation duct
fan. A 24 V brushed DC motor turns the fan, and the controller has to hold
85 m³/h (4000 rpm) while the load on the shaft changes. All six run on the
same nonlinear plant, at the same 10 kHz rate, with the same sensor noise.

A second study clogs the filter and asks what the controller should measure: the
fan speed or the airflow itself.

## Results in short

| Controller | Settling, 80 → 85 m³/h step [s] | Dip when the load steps up [%] | Voltage noise [V] |
|---|---|---|---|
| Standard PI | 0.061 | 0.77 | 0.27 |
| Feedforward PI (is told the load) | **0.041** | **0.04** | 0.27 |
| LQR (Bryson weights) | 0.053 | 0.38 | 0.50 |
| PI at the LQR gains | 0.053 | 0.38 | 0.49 |
| LQR + observer | 0.053 | 0.40 | **0.16** |
| Pole placement + prefilter | 0.056 | 1.11, never recovers | 0.23 |

1. **On this motor the LQR is a PI.** The motor current reacts about 3000 times
   faster than the speed, so feeding it back changes almost nothing. What is
   left is a PI with higher gains. A PI given those gains stays within
   0.04 m³/h of the LQR in all four scenarios.
2. **Higher gains halve the dip and cost noise.** The LQR dips half as much as
   the standard PI, with 1.9 times the voltage noise.
3. **The observer is useful as a noise filter.** It cuts the LQR's voltage
   noise to a third. An ordinary low-pass filter on the PI does the same.
4. **Knowing the load helps more than raising the gains.** Feedforward PI
   barely dips. It still beats the LQR when its load measurement is 20% wrong,
   and on each of 100 motors and fans with random values.
5. **Integral action is not optional.** Without it, pole placement runs
   0.9 m³/h low for as long as the load is on.
6. **What you measure matters more than the controller.** When the
   [filter clogs](#a-clogged-filter) to 5 times its resistance, PI and LQR both
   hold the speed perfectly and both lose 23% of the airflow. A PI that measures
   the airflow brings it back to 85 m³/h. Here the LQR does beat the PI, because
   it reads the shaft speed as well: at the same noise it recovers in two thirds
   of the time and has far more stability margin (73° against 27°).

![Load step and gust, with the disturbance that causes them](figs/comparison.png)

## What is actually being controlled

In the main study the flow is not measured. It is inferred from shaft speed with
the fan affinity law (Q ∝ ω) at the clean duct resistance. Those controllers are
therefore speed controllers whose output is shown in m³/h, and the load step is
extra torque on the shaft.

A clogged filter is a different problem. It changes the airflow at a given speed,
and a speed controller cannot see that. The [clogged filter](#a-clogged-filter)
study adds the air in the duct to the model and controls the airflow itself.

## Hardware

**Motor: FAULHABER 2342 S 024 CR** (24 V, graphite commutation). All values are
from the series 2342…CR datasheet, edition 2026-03-23:

| Parameter | Datasheet | SI value used |
|---|---|---|
| Terminal resistance R | 7.14 Ω | 7.14 Ω |
| Rotor inductance L | 264 µH | 2.64e-4 H |
| Torque constant Kt | 28.6 mNm/A | 0.0286 N·m/A |
| Speed constant kn | 334 rpm/V | Ke = 0.02859 V·s/rad |
| Rotor inertia | 5.8 g·cm² | 5.8e-7 kg·m² |
| Rated torque / current / speed | 20.5 mNm / 0.846 A / 5660 rpm | — |
| Friction torque | 0.99 mNm | Coulomb |

In SI units Kt and Ke are the same physical constant. Here they agree to 0.03%,
which confirms the unit conversions.

**Load: 80 mm axial impeller, direct drive.** These are *estimates*, not
datasheet figures:

- Impeller inertia from mass and radius (20 g, 40 mm tip radius) as a solid
  disc, J = ½mr². This is on the high side, because a real impeller carries
  much of its mass near the hub. Total J is 29× the rotor inertia.
- Aerodynamic load follows the fan law, τ = k_a·ω², set to 8 mNm at the
  operating point (about 3.4 W of shaft power, plausible for an 80 mm fan at
  4000 rpm). The datasheet friction torque is modelled as Coulomb friction.
- Flow from shaft speed by the fan affinity law: 85 m³/h at 4000 rpm.
- Fan pressure, for the filter study, from the
  [datasheet](https://mm.digikey.com/Volume0/opasdata/d220001/medias/docus/7559/08038RA12NEL00.pdf)
  of a similar 80 mm fan, NMB 08038RA-12N-EL-00: 115 Pa at zero flow and
  105 m³/h in free air, at 4500 rpm. A parabola joins the two points and the fan
  laws move it to other speeds.
- Duct: 80 mm wide and 1 m long. Its resistance with a clean filter is set so
  that 4000 rpm gives exactly 85 m³/h, which takes 16 Pa.

The operating point is 9.0 mNm, 0.314 A and 14.2 V, inside the continuous
ratings of 20.5 mNm, 0.846 A and 24 V.

## Model

**Simulated plant (the truth):** states are current and shaft speed, the input
is the terminal voltage limited to 0–24 V, and the load is k_a·ω² + Coulomb
friction + a disturbance torque τ_d. It is integrated with RK4 at 20 µs, with
the input held over each controller period. A four times finer step moves the
flow by about 1e-6 m³/h.

**Air in the duct:** a third state, the airflow Q, used by the filter study. The
fan pushes the air, the duct and filter hold it back:

```
(ρ·l/A)·dQ/dt = (f_a·ω² − f_b·Q²) − clog·K_d·Q²
```

`clog` is 1 for a clean filter. The airflow follows the speed with a lag of
31 ms. The shaft torque stays k_a·ω², so the air does not act back on the motor.

**Design model (what the controllers know):** the tangent linearisation about
the operating point. The small-signal aerodynamic damping is the *slope* of
k_a·ω², which is 2·k_a·ω_op. The ratio τ/ω that a viscous model would use is
44% too low. The open-loop poles are −27039 rad/s (electrical) and −9.2 rad/s
(mechanical).

**Implementation:** every controller is a discrete-time law at 10 kHz. The
LQR, observer and pole-placement gains are designed on the discretised model
(`c2d`, `dlqr`, `place`), because the motor current reacts faster (37 µs) than
one controller step (100 µs).

**Sensor noise:** white at the sample rate, 0.25 m³/h (1σ, 0.3% of setpoint) on
the flow signal and 10 mA on the current. The airflow sensor of the filter study
is as good as the flow signal. All controllers see the same noise
sequence. All results use the true, noise-free flow. *Voltage noise* is the
standard deviation of the voltage command once the flow has settled.

**Anti-windup:** the integrator is frozen while the voltage is saturated and
the error would push it further.

**Start:** every controller starts in steady state at the initial flow. This
matters for the LQR, where the command enters only through the integral state.
If that state starts at zero, the LQR first heads for 85 m³/h whatever was
asked for, and badly overshoots low setpoints.

## Controllers

- **Standard PI.** Kp = 3928 V/(m³/s), Ki = 32,076 V/m³, derived rather than
  tuned. The electrical pole is about 3000 times faster than the mechanical
  one, so the plant reduces to first order (τ = 0.109 s) and a PI gives an
  exactly second-order closed loop. ζ = 1.5 and ωn = 20.9 rad/s, a deliberately
  overdamped baseline, fix both gains. Margins: 56 dB, 91°, crossover 53 rad/s.
- **Feedforward PI.** The same PI plus two terms: a share α = 0.6 of the
  voltage that holds the commanded flow, and the voltage that carries the
  *measured* load torque.
- **LQR + integral, Bryson weights.** State feedback on current, speed and the
  integrated flow error. The weights are 1/max² of what each signal may reach:
  3 A, 40 rad/s, 2.8e-5 m³ (1 m³/h for 0.1 s), and 9.8 V, which is what the
  24 V rail leaves above the operating point. K = [0.104 V/A, 0.413 V/(rad/s),
  −3.20e5 V/m³]. Closed-loop poles −28712 and −53.9 ± 37.7j. Margins: 37 dB,
  73°, crossover 107 rad/s. Reads both sensors.
- **PI at the LQR gains.** A cross-check: the LQR rewritten as a PI, with
  Kp = 7212 V/(m³/s) and Ki = 315,050 V/m³. Its proportional term acts on the
  flow only, not on the command, exactly as in the LQR. Reads the flow only.
- **LQR + observer.** The same LQR gains, with a Luenberger observer that
  estimates current and speed from the flow signal. The electrical pole stays
  where the plant puts it and the other observer pole is at −2000 rad/s.
  Margins: 38 dB, 69°, crossover 102 rad/s.
- **Pole placement + prefilter.** State feedback at the real parts of the LQR's
  own poles (−28712, −53.9) and a static gain on the command. No integral
  state. Reads both sensors.

A seventh design, the LQR with Q = I, has its own section because it never
starts.

Three more designs measure the airflow, for the filter study:

- **PI on airflow.** Kp = 1184, Ki = 10,903. Its zero cancels the motor's 0.109 s
  and the rest is a second-order loop with a damping of 0.7 (magnitude optimum).
- **PI on airflow, fast.** The same PI with both gains 8.6 times higher. That
  makes it as noisy as the LQR below.
- **LQR on airflow + speed.** The Bryson weights from above, with the airflow
  weighted like the speed. Reads current, speed and airflow.

## Results

All numbers in the tables are from `results.txt`. Rise is 10–90%. Settling is
the last time outside the band.

### Small step, 80 → 85 m³/h

This is the fair comparison of the linear designs: nothing touches the 24 V
rail. Overshoot and the 5% settling band are relative to the 5 m³/h step.

| Controller | Rise [s] | Overshoot [%] | Settling [s] | Peak current [A] | Voltage noise [V] |
|---|---|---|---|---|---|
| Standard PI | 0.043 | 0.7 | 0.061 | 1.08 | 0.27 |
| Feedforward PI | **0.032** | 3.8 | **0.041** | 1.15 | 0.27 |
| LQR (Bryson) | 0.038 | 1.1 | 0.053 | 0.84 | 0.50 |
| PI at the LQR gains | 0.038 | 1.1 | 0.053 | 0.84 | 0.49 |
| LQR + observer | 0.038 | 1.1 | 0.053 | 0.72 | **0.16** |
| Pole placement + prefilter | 0.041 | 0.6 | 0.056 | 1.07 | 0.23 |

The designs are close here. The LQR and the PI at its gains are the same line
in the plot. The observer version stays within 0.02 m³/h of them.

![Small step with control effort](figs/smallstep.png)

### Startup from rest

| Controller | Rise [s] | Settling to 2% [s] | Peak current [A] | On the 24 V rail until [s] | Settling with a 1.69 A limit [s] |
|---|---|---|---|---|---|
| Standard PI | 0.109 | 0.305 | 3.36 | 0.070 | 0.357 |
| Feedforward PI | 0.087 | 0.178 | 3.36 | 0.082 | 0.234 |
| LQR (Bryson) | 0.086 | 0.118 | 3.31 | 0.088 | 0.165 |
| PI at the LQR gains | 0.086 | 0.118 | 3.31 | 0.088 | 0.165 |
| LQR + observer | 0.085 | 0.116 | 3.31 | 0.085 | 0.163 |
| Pole placement + prefilter | 0.084 | 0.122 | 3.36 | 0.088 | 0.168 |

This is mostly a test of the 24 V supply, not of the controllers. Every design
sits at full voltage for 70–88 ms, and during that time they all do the same
thing. The standard PI's integrator is frozen while the voltage is saturated,
so it runs on Kp·e alone. That drops below 24 V when the flow is at 74% of the
target, so the PI leaves the rail first and then creeps up while its integrator
fills. Its slow startup comes from the rail and the anti-windup scheme. Its own
rise time is the 0.043 s of the small step.

![Startup voltage and current](figs/effort.png)

### Load step

+4 mNm on the shaft from t = 1.5 s to 2.75 s. The dips are small, so each one is
the mean ± standard deviation over 20 runs with different sensor noise. The
other two columns are from the main run.

| Controller | Dip [%] | Back within 0.5% [s] | Flow under load [m³/h] |
|---|---|---|---|
| Standard PI | 0.77 ± 0.02 | 0.113 | 85.0 |
| Feedforward PI | **0.04 ± 0.02** | 0 | 85.0 |
| LQR (Bryson) | 0.38 ± 0.02 | 0 | 85.0 |
| PI at the LQR gains | 0.38 ± 0.02 | 0 | 85.0 |
| LQR + observer | 0.40 ± 0.03 | 0 | 85.0 |
| Pole placement + prefilter | 1.11 ± 0.02 | never | **84.1** |

A recovery time of 0 means the flow never left the ±0.5% band.

![Startup and load-step zoom](figs/zoom.png)

### Gusty inlet

A load that changes all the time (a slow sine plus filtered noise), for t > 1 s.

| Controller | RMS error [m³/h] | Largest error [m³/h] |
|---|---|---|
| Standard PI | 0.117 | 0.303 |
| Feedforward PI | **0.012** | **0.043** |
| LQR (Bryson) | 0.040 | 0.133 |
| PI at the LQR gains | 0.040 | 0.133 |
| LQR + observer | 0.041 | 0.137 |
| Pole placement + prefilter | 0.256 | 0.621 |

### Other setpoints

Everything is designed at 85 m³/h. This is startup to other flows, as
overshoot [%] / settling to 2% [s]:

| Controller | 20 m³/h | 40 m³/h | 60 m³/h | 85 m³/h | 110 m³/h |
|---|---|---|---|---|---|
| Standard PI | 0.3 / 0.069 | 0.1 / 0.174 | 0.1 / 0.246 | 0.0 / 0.305 | 0.0 / 0.367 |
| Feedforward PI | 4.7 / 0.205 | 0.5 / 0.072 | 0.1 / 0.108 | 0.0 / 0.178 | 0.0 / 0.269 |
| LQR (Bryson) | 1.6 / 0.058 | 1.3 / 0.060 | 0.6 / 0.081 | 0.3 / 0.118 | 0.1 / 0.180 |
| PI at the LQR gains | 1.6 / 0.058 | 1.3 / 0.060 | 0.6 / 0.081 | 0.3 / 0.118 | 0.1 / 0.180 |
| LQR + observer | 1.6 / 0.058 | 1.3 / 0.059 | 0.6 / 0.079 | 0.3 / 0.116 | 0.1 / 0.177 |
| Pole placement + prefilter | 0.0 / never | 0.0 / 0.099 | 0.0 / 0.095 | 0.0 / 0.122 | 0.0 / 0.177 |

Pole placement never gets within 2% of 20 m³/h, because its prefilter is only
exact near 85.

### A clogged filter

Here the duct and filter become 5 times harder to blow through at t = 1.5 s. The
airflow is the real one from the duct model, not the one worked out from the
speed.

| Controller | Airflow after [m³/h] | Drop [%] | Back within 0.5% [s] | Fan speed [rpm] | Voltage noise [V] | Phase margin [°] |
|---|---|---|---|---|---|---|
| PI on speed | 65.5 | 22.9 | never | 4000 | 0.27 | 90.8 |
| LQR on speed | 65.5 | 22.9 | never | 4000 | 0.50 | 72.9 |
| PI on airflow | **85.0** | 16.6 | 0.286 | 5188 | **0.08** | 65.5 |
| PI on airflow, fast | **85.0** | 12.4 | 0.242 | 5188 | 0.71 | 26.8 |
| LQR on airflow + speed | **85.0** | 12.7 | **0.154** | 5188 | 0.71 | 72.7 |

![Airflow while the filter clogs slowly, and after a sudden jump](figs/filter.png)

- **Holding the speed does not hold the airflow.** The speed controllers stay at
  4000 rpm, so to them nothing is wrong, while 23% of the air is gone. PI or LQR
  makes no difference.
- **Airflow control speeds the fan up** to 5188 rpm. The airflow stays within 1%
  of 85 m³/h up to 9.9 times the clean resistance. Beyond that the motor is
  already at its full 24 V.
- **Here the LQR is more than a PI.** The airflow lags the speed by 31 ms, which
  is slow enough to matter, and the LQR reads both. The equally noisy PI is left
  with a phase margin of 27° against 73°. The shaft speed makes the difference:
  without it the same LQR would have 2°.

In the left plot the filter clogs in 14 seconds instead of months. That is why
the airflow sits a little below 85.

## Why the results look like this

### The LQR is a PI

The LQR feeds back three signals: current i, speed ω and the integrated error
ξ. The current is not independent, though. It follows i = (u − Ke·ω)/R with a
time constant of 37 µs (L/R), under half a sample. Put that into the control
law:

```
u = −K₁·i − K₂·ω − K₃·ξ
  = −[ (K₂ − K₁·Ke/R)·ω + K₃·ξ ] / (1 + K₁/R)
```

That is a proportional gain on speed plus an integral gain, so a PI. The
current gain only rescales the other two, by 1.5%. The LQR's proportional gain
is 1.8 times the standard PI's and its integral gain 9.8 times. All of its
better load rejection comes from that.

What the LQR adds here is a way to choose the gains: they follow from physical
limits (3 A, 40 rad/s, 9.8 V) without a search. A second sensor only pays off
when the second state is slow enough to matter, like the airflow in the
[clogged filter](#a-clogged-filter) study.

### Where the voltage noise comes from

| Design | Voltage noise [V] | Dip [%] |
|---|---|---|
| LQR, both sensors noisy | 0.500 | 0.36 |
| LQR, perfect current sensor | 0.500 | 0.36 |
| LQR, perfect flow sensor | 0.001 | 0.37 |
| LQR + observer | 0.159 | 0.38 |
| PI at the LQR gains + 2000 rad/s low-pass | 0.158 | 0.37 |
| Standard PI + the same low-pass | 0.085 | 0.76 |

All of the noise comes from the flow signal, multiplied by the proportional
gain. The current sensor adds 1 mV. So the observer is not quiet because it
drops the current sensor. It is quiet because its −2000 rad/s pole smooths the
flow signal, and a plain first-order filter at the same frequency gives a PI
the same result.

Its pole is a choice between speed and noise. Slower than −2000 adds dip,
faster adds noise and gains almost nothing. The last row moves the electrical
pole too, which only adds noise:

| Observer poles [rad/s] | Dip [%] | Voltage noise [V] |
|---|---|---|
| −500, −27039 | 0.426 | 0.077 |
| **−2000, −27039** | **0.375** | **0.159** |
| −8000, −27039 | 0.368 | 0.311 |
| −20000, −27039 | 0.365 | 0.439 |
| −2000, −20000 | 0.372 | 0.200 |

### PI gains: speed and dip against noise

| Kp | Ki | Rise [s] | Overshoot [%] | Settling [s] | Voltage noise [V] | Dip [%] | Back within 0.5% [s] |
|---|---|---|---|---|---|---|---|
| 2000 | 8000 | 0.203 | 0 | 0.407 | 0.14 | 1.31 | 0.433 |
| 2000 | 16000 | 0.090 | 0.4 | 0.133 | 0.14 | 1.23 | 0.224 |
| 2000 | 32000 | 0.057 | 5.6 | 0.160 | 0.14 | 1.11 | 0.131 |
| 4000 | 16000 | 0.062 | 0 | 0.194 | 0.27 | 0.79 | 0.219 |
| **4000** | **32000** | 0.043 | 0.6 | 0.061 | 0.27 | 0.75 | 0.113 |
| 4000 | 64000 | 0.032 | 4.7 | 0.040 | 0.27 | 0.67 | 0.068 |
| 8000 | 32000 | 0.024 | 0.6 | 0.041 | 0.55 | 0.45 | 0.026 |
| 8000 | 64000 | 0.021 | 1.1 | 0.030 | 0.55 | 0.43 | 0 |
| 8000 | 128000 | 0.018 | 3.2 | 0.023 | 0.55 | 0.39 | 0 |

The bold row is close to the standard PI. Kp sets the noise: double one and the
other doubles. The PI with Kp = 8000 and Ki = 64,000 beats the LQR on the small
step (0.030 s settling against 0.053 s) at about the same noise, with a slightly
bigger dip (0.43% against 0.36%). There is no separate LQR advantage. There is
only a choice of gains.

### The LQR with Q = I never starts

In these units the integrated error is around 1e-5 and the speed is around 400.
With equal weights (Q = I, R = 1) the LQR ignores the integrated error. As a PI
it has Kp = 16,561 but Ki = 0.97, against 315,050 with Bryson weights. Its
slowest pole is at −5.6e-5 rad/s, a time constant of about five hours. The
command enters only through the integral state, so the fan never starts: the
flow averages 0.13 m³/h between 1 and 1.5 s after switch-on.

### Why the integral state matters

Pole placement follows the command well on the nominal plant (0.041 s rise, 0.6%
overshoot). When the load steps up it drops to 84.1 m³/h and stays there until
the load is gone. Its prefilter inverts the nominal plant once, at design time,
and nothing in the controller can notice that the plant has changed. The
integral state is what notices.

### How good does the load measurement have to be?

Feedforward PI is the only design that is told the load. Here it is told
τ(1 + ε) while the fan sees τ:

| ε | Largest drop [%] | Largest rise [%] |
|---|---|---|
| −0.20 | 0.15 | 0.06 |
| 0.00 | 0.02 | 0.06 |
| +0.20 | 0.01 | 0.17 |

A 20% error costs up to 0.17%. That is still half of the LQR's 0.36% dip in the
same run.

![Feedforward with load-measurement error vs LQR](figs/ff_error.png)

The share α of the commanded-flow voltage is set on the small step. More of it
is faster, until the overshoot leaves the 5% band and the settling time jumps.
α = 0.6 keeps some margin to that.

![Feedforward share sweep](figs/ff_sweep.png)

### Robustness: 100 random motors and fans

Every controller keeps its nominal design, including the observer's internal
model, but the motor and fan change. Each of the 100 gets its own random values:
R and L within ±20%, Kt and Ke within ±10%, inertia, fan load and friction within
±50%. Then the load goes up by the same 4 mNm. The sensor noise is off, so only
the fan makes a difference. Largest flow change, up or down [%]:

| Controller | Exact fan | Median of 100 | Worst of 100 |
|---|---|---|---|
| Standard PI | 0.76 | 0.76 | 0.95 |
| Feedforward PI | **0.00** | **0.07** | **0.19** |
| LQR (Bryson) | 0.37 | 0.37 | 0.47 |
| LQR + observer | 0.39 | 0.39 | 0.50 |

All of them return to 85 m³/h, and the order (feedforward, LQR, PI) is the same
on every fan. Feedforward still wins, but it is the one that depends on knowing
the motor. It turns the measured torque into a voltage with the nominal R/Kt, so
an error in that ratio goes straight into the flow. A winding that is 50 °C
warmer already has 20% more resistance.

## How to run

MATLAB (tested on R2025b) with the Control System Toolbox:

```
>> duct_fan_control
```

This rewrites `results.txt` and the seven figures in `figs/` in about a minute.
Before drawing the figures, the script checks the main results above and stops
with an error if one no longer holds.

## Limitations

- **Simulation only.** Nothing here has been tested on a real motor.
- **The main study is speed control.** Those controllers cannot see or correct
  what a clogged filter does to the flow. The filter study can, with an airflow
  sensor that has no delay. Real ones are usually slower.
- **The duct is a simple model.** The fan curve is a parabola through two
  datasheet points of a similar fan. A real axial fan has a dip in the middle of
  its curve, and its torque changes when the filter clogs. The numbers depend on
  this: 5% more or less free-air flow turns the 65.5 m³/h into 60 or 74 and the
  9.9 times into 7 or 20. The conclusion stays the same.
- **The drive has no current limit in the main results.** Startup draws the
  3.36 A stall current and stays above the 0.846 A rating for about 0.1 s. With
  the drive limited to 1.69 A, startup settles about 0.05 s later and the order
  of the designs stays the same.
- **Startup times depend on the anti-windup scheme** as much as on the
  controllers. Another scheme, such as back-calculation, would close much of the
  standard PI's gap.
- **The standard PI is conservative on purpose** (ζ = 1.5). The gain table shows
  how much faster a PI can be.
- **Feedforward assumes the load torque is measured, without delay.** A normal
  duct fan has no shaft-torque sensor.
- **The margins are for the linear loop** and do not cover saturation.
- **Noise is white and the sensors are ideal.** Quantisation, tachometer pulse
  timing, PWM and sensor bandwidth are not modelled. The voltage noise figures
  compare the designs with each other, not with a real drive.
- **Impeller inertia and aerodynamic load are estimates.** The test with
  100 random fans covers ±50% on both.

## References

Modelling, controller structure and the weighting method follow standard texts:
Nise, *Control Systems Engineering*; Ogata, *Modern Control Engineering*;
Franklin, Powell & Workman, *Digital Control of Dynamic Systems*; Williams &
Lawrence, *Linear State-Space Control Systems*.
