# Duct fan control: PI vs LQR

A 24 V motor drives an 80 mm fan that has to push 85 m³/h of air through a duct.
This MATLAB simulation compares six controllers for that job and shows what
really makes a difference.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figs/clogging_dark.png">
  <img alt="Airflow while the filter clogs: a controller that measures the airflow holds 85 m³/h, one that measures the fan speed loses more and more air" src="figs/clogging.png">
</picture>

## Main findings

### 1. What you measure matters more than the controller

A clogged filter lets less air through at the same fan speed.

- A controller that measures the **fan speed** cannot see that. It holds 4000 rpm
  perfectly and loses 23% of the air when the filter gets five times harder to
  blow through.
- A controller that measures the **airflow** speeds the fan up and keeps 85 m³/h,
  until the motor is at its full voltage.

### 2. On this motor, the LQR is just a PI

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figs/loadstep_dark.png">
  <img alt="Flow after the load goes up: the standard PI dips most, the LQR and a PI with its gains dip half as much on the same curve, and a PI that is told the load barely dips" src="figs/loadstep.png">
</picture>

The motor current reacts about 3000 times faster than the speed. That leaves only
one slow thing to control, and a PI already does that. Give a PI the gains of the
LQR and it follows the same curve.

The LQR only does better when [the airflow is controlled](DETAILS.md#a-clogged-filter),
because it then reads the fan speed as well.

### 3. Knowing the load beats higher gains

Higher gains halve the dip but almost double the noise. A PI that is told the load
barely dips, with no extra noise. It also stayed ahead on
[100 motors and fans with random values](DETAILS.md#robustness-100-random-motors-and-fans).

## The six controllers

How far the flow dips when the load on the shaft suddenly goes up by 4 mNm, and how
noisy the motor voltage is. All six measure the fan speed, and the flow is worked out
from it.

| Controller | Dip | Noise | In short |
|---|:---:|:---:|---|
| Standard PI | 0.77% | 0.27&nbsp;V | The baseline |
| **Feedforward PI** | **0.04%** | 0.27&nbsp;V | The best, but it has to be told the load |
| LQR | 0.38% | 0.50&nbsp;V | Half the dip, almost twice the noise |
| PI with the LQR's gains | 0.38% | 0.49&nbsp;V | The same as the LQR |
| LQR + observer | 0.40% | **0.16&nbsp;V** | Like the LQR, with a third of the noise |
| Pole placement | 1.11% | 0.23&nbsp;V | No integral action, so it never gets back to 85 |

## How it works

![Control loop: the controller sets the motor voltage, the fan moves the air through the duct and filter. The controller measures the fan speed or the airflow](figs/loop.svg)

- **Motor:** FAULHABER 2342 S 024 CR, with all values from its datasheet.
- **Fan and duct:** 80 mm fan. The fan curve comes from the datasheet of a similar
  fan, the rest is estimated.
- **Controllers:** all run at 10 kHz on the same nonlinear model, with noisy
  sensors and a 24 V limit.
- **Methods:** discrete LQR with Bryson weights, Luenberger observer, pole placement,
  feedforward, anti-windup, and a random (Monte Carlo) test.

## Run it

```matlab
duct_fan_control
```

You need MATLAB with the Control System Toolbox (tested on R2025b). It takes one to
three minutes, draws all figures and writes `results.txt`. If one of the main results
no longer holds, it stops with an error.

## Limits

- **Simulation only.** Nothing has been tested on a real motor yet.
- **The fan and duct are partly estimates.** The exact numbers depend on them. The
  order of the controllers was the same on all 100 random fans.
- **The sensors are noisy but have no delay.** Real airflow sensors are usually
  slower.
- **Feedforward needs the load torque,** and a normal duct fan has no sensor for it.

## More

- [DETAILS.md](DETAILS.md): the model, the design choices, all tables and every limit
- [duct_fan_control.m](duct_fan_control.m): the whole study in one script
- [results.txt](results.txt): the raw numbers
