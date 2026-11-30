"""Decode solver samples; keep reported aggregates separate from physical time."""
from collections import defaultdict
from math import isfinite
import re


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
FIELDS = re.compile(r"([^\s=]+)\s*=\s*(" + NUMBER + r"(?:," + NUMBER + r")*)(?=\s|$)")
REGIONS = {"core": "Core", "surface": "Surface", "atmosphere": "Atmosphere"}
LABEL = {
    "poloidal": "Poloidal energy / initial", "toroidal": "Toroidal energy / initial poloidal",
    "Qtheta": "Cells per MRI wavelength", "div": "Maximum field divergence",
    "rho_mean": "Mean density", "p_mean": "Mean pressure", "B_rms": "RMS magnetic field",
    "paired_rho_L1": "Relative density deviation", "paired_p_L1": "Relative pressure deviation",
    "paired_velocity_rms": "RMS velocity deviation / c", "paired_B_L2": "Relative field deviation",
    "steps": "Accepted steps", "rho_L1": "Relative density error", "p_L1": "Relative pressure error",
    "ur_L1": "Relative radial velocity error", "Mdot_Linf": "Maximum rate error",
    "Mdot_spread": "Radial spread of the rate", "r_peak": "Radius of the pressure maximum [M]",
    "theta_peak": "Angle of the maximum [rad]", "mass_residual": "Mass residual / M₀",
    "energy_residual": "Energy residual / M₀c²", "floors": "Thermal floors",
    "repairs": "Inversion repairs", "floor_E/M0": "Floor energy / M₀c²",
    "repair_E/M0": "Repair energy / M₀c²", "added_E/M0": "Added energy / M₀c²",
    "boundary_E/M0": "Boundary energy / M₀c²", "cells": "Cells", "mode_gain": "Amplitude / seed",
    "peak_gain": "Maximum amplification", "density_floors": "Density floors",
    "thermal_floors": "Thermal floors", "W_caps": "Lorentz ceilings", "sigma_caps": "Magnetisation ceilings",
}
LIMITS = {
    "paired_rho_L1": "Core < 1 %", "paired_p_L1": "Core < 1 %",
    "paired_velocity_rms": "Core < 0.001 c", "paired_B_L2": "Comparative diagnostic",
    "rho_mean": "Torus density units, averaged over proper volume",
    "p_mean": "Code units, averaged over proper volume", "B_rms": "RMS Eulerian field over proper volume",
    "Qtheta": "Initial resolution indicator",
}


def number(value):
    if value == 0:
        return "0"
    return (f"{value:.3e}" if abs(value) < .001 or abs(value) >= 1e6 else f"{value:.6g}").replace(".", ",")


class Record:
    def __init__(self):
        self.status = "Pending"
        self.start = self.finish = None
        self.lines = []
        self.checks = []
        self.activations = set()
        self.series = defaultdict(list)   # (grid, axis, metric, region) -> (x,y) samples
        self.values = {}
        self.grid, self.axis, self.x, self.end = "", "", 0., 0.
        self.timing = None
        self.map = None
        self.version = 0

    def consume(self, line, wall_time=None):
        self.lines.append(line)
        self.version += 1
        if line.startswith("@map "):
            _, nr, nt, pairs = line.split(" ", 3)
            self.map = int(nr), int(nt), [tuple(map(float, p.split(","))) for p in pairs.split()]
            return
        if line.startswith(("@step ", "@zone ")):
            data = dict(item.split("=", 1) for item in line.split()[1:])
            if line.startswith("@step"):
                old_grid=self.grid
                self.grid, self.axis = data.pop("grid"), data.pop("axis")
                self.x, self.end = float(data.pop("x")), float(data.pop("end"))
                if self.grid!=old_grid:
                    self.timing=(self.x,wall_time) if wall_time is not None else None
            zone = REGIONS.get(data.pop("region", ""), "Global")
            for metric, raw in data.items():
                v = float(raw)
                if isfinite(v):
                    key = (self.grid, self.axis, metric, zone)
                    self.series[key].append((self.x, v))
                    self.values[key] = v
                    if metric in ("repairs","floors","density_floors","W_caps","sigma_caps") and v>0 and key not in self.activations:
                        self.activations.add(key)
                        self.checks.append(("Activation",f"{number(self.x)} {self.axis} · {self.grid} · {zone} · "
                                            f"{LABEL.get(metric,metric)} · first cumulative value observed {number(v)}"))
            return
        check = re.match(r"\s*\[([^\]]+)\]\s*(.*)", line)
        if check:
            self.checks.append((check[1].strip(), check[2].strip()))
        # The original output remains available for tables without named columns.
        prefix = line.split("=", 1)[0].strip().split()
        context = " ".join(prefix[:-1]) or "Output"
        for metric, raw in FIELDS.findall(line):
            for i, part in enumerate(raw.split(",")):
                name = metric if "," not in raw else f"{metric} [{i+1}]"
                key = ("", "publication", name, context)
                seq = self.series[key]
                value = float(part)
                if isfinite(value):
                    seq.append((len(seq)+1, value))
                    self.values[key] = value
