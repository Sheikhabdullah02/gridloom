"""Newton-Raphson load flow: find the voltage at every bus of a power network."""
import csv
from pathlib import Path

import numpy as np

SLACK, GENERATOR, LOAD = 1, 2, 3


def read(folder):
    """Return (buses, branches) as lists of dicts, with every value a float."""
    tables = []
    for name in ("buses.csv", "branches.csv"):
        with open(Path(folder) / name) as f:
            tables.append([{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)])
    return tables


def admittance(buses, branches):
    index = {b["bus"]: i for i, b in enumerate(buses)}
    Y = np.diag([1j * b["capacitor_pu"] for b in buses]).astype(complex)
    for line in branches:
        i, j, tap = index[line["from"]], index[line["to"]], line["tap"]
        y = 1 / complex(line["r_pu"], line["x_pu"])
        shunt = 0.5j * line["b_pu"]
        Y[i, i] += (y + shunt) / tap**2
        Y[j, j] += y + shunt
        Y[i, j] -= y / tap
        Y[j, i] -= y / tap
    return Y


def newton(Y, S, V, pv, pq, tolerance=1e-9, limit=30):
    pvpq = np.r_[pv, pq].astype(int)
    for _ in range(limit):
        error = V * np.conj(Y @ V) - S
        miss = np.r_[error[pvpq].real, error[pq].imag]
        if np.max(np.abs(miss), initial=0) < tolerance:
            return V
        current, unit = Y @ V, V / np.abs(V)
        d_angle = 1j * np.diag(V) @ np.conj(np.diag(current) - Y @ np.diag(V))
        d_size = np.diag(V) @ np.conj(Y @ np.diag(unit)) + np.diag(np.conj(current) * unit)
        J = np.block([[d_angle[np.ix_(pvpq, pvpq)].real, d_size[np.ix_(pvpq, pq)].real],
                      [d_angle[np.ix_(pq, pvpq)].imag, d_size[np.ix_(pq, pq)].imag]])
        step = np.linalg.solve(J, -miss)
        angle, size = np.angle(V), np.abs(V)
        angle[pvpq] += step[:len(pvpq)]
        size[pq] += step[len(pvpq):]
        V = size * np.exp(1j * angle)
    raise RuntimeError("No solution found. The network may be overloaded.")


def solve(buses, branches, base_mva, limits=True):
    """Return complex bus voltages and generation (per unit), and the generators held at a limit."""
    Y = admittance(buses, branches)
    column = lambda name: np.array([b[name] for b in buses])
    load = (column("p_load_mw") + 1j * column("q_load_mvar")) / base_mva
    p_gen, kind = column("p_gen_mw") / base_mva, column("type").astype(int)
    q_max, q_min = column("q_max_mvar") / base_mva, column("q_min_mvar") / base_mva
    q_gen, held = np.zeros(len(buses)), []
    # shortcut: a generator that reaches its limit stays there, add a release step for networks with many of them
    while True:
        start = np.where(kind == LOAD, 1.0, column("v_set_pu")).astype(complex)
        V = newton(Y, p_gen + 1j * q_gen - load, start, np.flatnonzero(kind == GENERATOR), np.flatnonzero(kind == LOAD))
        made = V * np.conj(Y @ V) + load
        over = [i for i in np.flatnonzero(kind == GENERATOR) if not q_min[i] <= made[i].imag <= q_max[i]]
        if not (limits and over):
            return V, made, [int(buses[i]["bus"]) for i in held]
        for i in over:
            q_gen[i] = np.clip(made[i].imag, q_min[i], q_max[i])
            kind[i] = LOAD
            held.append(i)


def capacitor_for(buses, branches, base_mva, bus, target=1.0):
    """Capacitor size in MVAr that lifts one bus to the target voltage, found by halving the range."""
    low, high, place = 0.0, 2.0, next(i for i, b in enumerate(buses) if b["bus"] == bus)
    for _ in range(40):
        size = (low + high) / 2
        trial = [dict(b, capacitor_pu=size) if b["bus"] == bus else b for b in buses]
        low, high = (size, high) if abs(solve(trial, branches, base_mva)[0][place]) < target else (low, size)
    return size * base_mva


if __name__ == "__main__":
    for folder, base, weak in (("networks/16-bus", 100, 16), ("networks/5-bus", 400, 3)):
        buses, branches = read(folder)
        V, made, held = solve(buses, branches, base)
        lost = (made.real.sum() * base) - sum(b["p_load_mw"] for b in buses)
        print(f"\n{folder}: {lost:.1f} MW lost, generators at their limit: {held or 'none'}")
        for b, v in zip(buses, V):
            flag = "  outside 0.95 to 1.05" if not 0.95 - 1e-6 <= abs(v) <= 1.05 + 1e-6 else ""
            print(f"  bus {b['bus']:2.0f}  {abs(v):.3f} pu  {np.degrees(np.angle(v)):7.2f} deg{flag}")
        print(f"  Capacitor to bring bus {weak} to 1.0 pu: {capacitor_for(buses, branches, base, weak):.0f} MVAr")
