"""Decode solver samples; keep reported aggregates separate from physical time."""
from collections import defaultdict
from math import isfinite
import re


NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
FIELDS = re.compile(r"([^\s=]+)\s*=\s*(" + NUMBER + r"(?:," + NUMBER + r")*)(?=\s|$)")
REGIONS = {"core": "Cœur", "surface": "Surface", "atmosphere": "Atmosphère"}
LABEL = {
    "poloidal": "Énergie poloïdale / initiale", "toroidal": "Énergie toroïdale / poloïdale initiale",
    "Qtheta": "Cellules par longueur d’onde MRI", "div": "Divergence maximale du champ",
    "rho_mean": "Densité moyenne", "p_mean": "Pression moyenne", "B_rms": "Champ magnétique RMS",
    "paired_rho_L1": "Écart relatif de densité", "paired_p_L1": "Écart relatif de pression",
    "paired_velocity_rms": "Écart RMS de vitesse / c", "paired_B_L2": "Écart relatif du champ",
    "steps": "Pas acceptés", "rho_L1": "Erreur relative de densité", "p_L1": "Erreur relative de pression",
    "ur_L1": "Erreur relative de vitesse radiale", "Mdot_Linf": "Erreur maximale du débit",
    "Mdot_spread": "Dispersion radiale du débit", "r_peak": "Rayon du maximum de pression [M]",
    "theta_peak": "Angle du maximum [rad]", "mass_residual": "Résidu de masse / M₀",
    "energy_residual": "Résidu énergétique / M₀c²", "floors": "Planchers thermiques",
    "repairs": "Réparations d’inversion", "floor_E/M0": "Énergie des planchers / M₀c²",
    "repair_E/M0": "Énergie des réparations / M₀c²", "added_E/M0": "Énergie ajoutée / M₀c²",
    "boundary_E/M0": "Énergie des frontières / M₀c²", "cells": "Cellules", "mode_gain": "Amplitude / graine",
    "peak_gain": "Amplification maximale", "density_floors": "Planchers de densité",
    "thermal_floors": "Planchers thermiques", "W_caps": "Plafonds de Lorentz", "sigma_caps": "Plafonds de magnétisation",
}
LIMITS = {
    "paired_rho_L1": "Cœur < 1 %", "paired_p_L1": "Cœur < 1 %",
    "paired_velocity_rms": "Cœur < 0,001 c", "paired_B_L2": "Diagnostic comparatif",
    "rho_mean": "Unités de densité du tore, moyenne en volume propre",
    "p_mean": "Unités du code, moyenne en volume propre", "B_rms": "Champ eulérien RMS en volume propre",
    "Qtheta": "Indicateur de résolution initiale",
}


def number(value):
    if value == 0:
        return "0"
    return (f"{value:.3e}" if abs(value) < .001 or abs(value) >= 1e6 else f"{value:.6g}").replace(".", ",")


class Record:
    def __init__(self):
        self.status = "En attente"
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
                                            f"{LABEL.get(metric,metric)} · premier cumul observé {number(v)}"))
            return
        check = re.match(r"\s*\[([^\]]+)\]\s*(.*)", line)
        if check:
            self.checks.append((check[1].strip(), check[2].strip()))
        # The original output remains available for tables without named columns.
        prefix = line.split("=", 1)[0].strip().split()
        context = " ".join(prefix[:-1]) or "Sortie"
        for metric, raw in FIELDS.findall(line):
            for i, part in enumerate(raw.split(",")):
                name = metric if "," not in raw else f"{metric} [{i+1}]"
                key = ("", "publication", name, context)
                seq = self.series[key]
                value = float(part)
                if isfinite(value):
                    seq.append((len(seq)+1, value))
                    self.values[key] = value
