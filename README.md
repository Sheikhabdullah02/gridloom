# Gridloom: a Newton-Raphson load flow solver in Python

Finds the voltage at every point of a power network, and shows what it takes to fix the weak spots. It is a Newton-Raphson load flow solver in about 100 lines of Python, checked against MATLAB's MATPOWER on two networks.

![Voltage at every bus, before and after adding a capacitor at bus 16](voltages.png)

## What it found

| | 16-bus network | 5-bus network |
|---|---|---|
| Weakest point | Bus 16, at 84.4% of normal voltage | Bus 3, at 83.4% |
| Power lost on the way | 15.0 MW | 34.8 MW |
| Capacitor that restores full voltage there | 59 MVAr | 261 MVAr |
| Generators at their limit | Bus 3 | None |

A healthy voltage lies between 95% and 105%. In the larger network, the generator at bus 3 has no reactive power left to give, so its voltage slips from the 105% it is set to hold down to 103.2%.

## Run it

```bash
pip install -r requirements.txt
python gridloom.py
```

To redraw the chart, run `python plot.py`.

To study your own network, copy a folder in `networks/` and edit its two CSV files. Bus types are 1 for the reference bus, 2 for a generator and 3 for a load.

## How it is checked

```bash
pytest
```

Six tests confirm that every bus voltage matches MATPOWER to three decimal places, with and without generator limits. They also cover the capacitor size and an overloaded network, which is reported instead of giving a wrong answer.

## Limits

- Loads are balanced and steady. Faults and sudden changes are not modelled.
- A generator that reaches its limit stays there, which can be wrong in large networks with many generators.
