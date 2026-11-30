"""Generates docs/assets/banner.svg, the README header.

The rings are the edge of the Kerr shadow (the critical curve) seen by a
distant observer in the equatorial plane, for a/M = 0, 0.5, 0.9 and 0.998.
They are computed from the spherical photon orbits (Bardeen 1973), in units
G = c = M = 1. Nothing in the figure is drawn by hand.

Run: python docs/assets/make_banner.py
"""
import os

import numpy as np

W, H = 1280, 400
CX, CY, SCALE = 300, 200, 27.0  # image centre and pixels per M


def photon_orbit_radius(a, sense):
    """Circular photon orbit radius: sense=-1 prograde, +1 retrograde."""
    return 2.0 * (1.0 + np.cos(2.0 / 3.0 * np.arccos(sense * a)))


def critical_curve(a, theta_obs):
    """Celestial coordinates (alpha, beta) of the shadow edge."""
    if a < 1e-6:
        t = np.linspace(0.0, 2.0 * np.pi, 240)
        return np.sqrt(27.0) * np.cos(t), np.sqrt(27.0) * np.sin(t)
    r1, r2 = photon_orbit_radius(a, -1.0), photon_orbit_radius(a, 1.0)
    r = r1 + (r2 - r1) * (0.5 - 0.5 * np.cos(np.linspace(0.0, np.pi, 500)))
    xi = -(r**3 - 3.0 * r**2 + a * a * r + a * a) / (a * (r - 1.0))
    eta = r**3 * (4.0 * a * a - r * (r - 3.0) ** 2) / (a * a * (r - 1.0) ** 2)
    s, c = np.sin(theta_obs), np.cos(theta_obs)
    beta2 = eta + a * a * c * c - xi * xi * (c / s) ** 2
    ok = beta2 >= 0.0
    alpha, beta = -xi[ok] / s, np.sqrt(beta2[ok])
    return (np.concatenate([alpha, alpha[::-1]]),
            np.concatenate([beta, -beta[::-1]]))


def svg_path(x, y):
    pts = [f"{CX + u * SCALE:.1f},{CY - v * SCALE:.1f}" for u, v in zip(x, y)]
    return "M" + " L".join(pts) + " Z"


def main():
    theta_obs = np.radians(90.0)
    spins = [(0.0, "#3b5b8c"), (0.5, "#5f86c4"), (0.9, "#c9a25a"), (0.998, "#ffd28a")]
    rings = []
    for a, colour in spins:
        last = a > 0.99
        glow = ' filter="url(#glow)"' if last else ""
        rings.append(
            f'<path d="{svg_path(*critical_curve(a, theta_obs))}" fill="none" '
            f'stroke="{colour}" stroke-width="{2.4 if last else 1.6}" '
            f'stroke-opacity="{1 if last else 0.55}"{glow}/>'
        )
    font = "'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif"
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="BlackHoleSim: analytic edges of the Kerr shadow for four spins">
<defs>
<radialGradient id="bg" cx="23%" cy="50%" r="80%"><stop offset="0" stop-color="#0d1424"/><stop offset="1" stop-color="#05070d"/></radialGradient>
<filter id="glow" x="-30%" y="-30%" width="160%" height="160%"><feGaussianBlur stdDeviation="3" result="b"/><feMerge><feMergeNode in="b"/><feMergeNode in="SourceGraphic"/></feMerge></filter>
</defs>
<rect width="{W}" height="{H}" fill="url(#bg)"/>
<line x1="{CX - 185}" y1="{CY}" x2="{CX + 185}" y2="{CY}" stroke="#ffffff" stroke-opacity="0.08" stroke-dasharray="2 5"/>
<line x1="{CX}" y1="{CY - 170}" x2="{CX}" y2="{CY + 170}" stroke="#ffffff" stroke-opacity="0.08" stroke-dasharray="2 5"/>
{"".join(rings)}
<g font-family="{font}" fill="#e8ecf4">
<text x="600" y="168" font-size="64" font-weight="300" letter-spacing="2">Black<tspan font-weight="600">Hole</tspan>Sim</text>
<text x="603" y="212" font-size="21" fill="#aab6cc" letter-spacing="0.5">Kerr ray tracing  ·  general-relativistic MHD</text>
<line x1="603" y1="240" x2="1180" y2="240" stroke="#c9a25a" stroke-opacity="0.5"/>
<text x="603" y="272" font-size="13" fill="#7f8ba3" letter-spacing="0.3">Left: edge of the Kerr shadow seen edge-on, a/M = 0, 0.5, 0.9, 0.998 (Bardeen 1973).</text>
<text x="603" y="292" font-size="13" fill="#7f8ba3" letter-spacing="0.3">Computed analytically from the spherical photon orbits, not drawn by hand.</text>
</g>
</svg>
'''
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "banner.svg")
    with open(out, "w", encoding="utf-8") as f:
        f.write(svg)


if __name__ == "__main__":
    main()
