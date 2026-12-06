"""Cross-check observed RAOBs using a Bolton LCL, ODE ascent and independent quadrature.

Source data are the 2026-12-05 12 UTC KLIX/KOUN soundings archived by the
Iowa Environmental Mesonet: https://mesonet.agron.iastate.edu/archive/raob/
Pass CSV paths from tests/fixtures or download equivalent full RAOB CSVs.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from metpy.calc import saturation_mixing_ratio, specific_humidity_from_mixing_ratio
from metpy.units import units
from wxanalysis.profiles import parcel_diagnostics


def observed(path):
    data = pd.read_csv(path, na_values="M").dropna(subset=["pressure_mb", "tmpc", "dwpc"])
    data = data.drop_duplicates("pressure_mb").sort_values("pressure_mb", ascending=False)
    pressure = data.pressure_mb.to_numpy() * 100
    temperature = data.tmpc.to_numpy() + 273.15
    dewpoint = data.dwpc.to_numpy() + 273.15
    ratio = saturation_mixing_ratio(pressure * units.Pa, dewpoint * units.K)
    humidity = specific_humidity_from_mixing_ratio(ratio).m
    return pressure, temperature, humidity, dewpoint


def independent(p, t, q, td):
    rd, cp, eps, lv = 287.04749, 1004.666, .6219569, 2.50084e6
    x = np.log(p[0] / p)
    tlcl = 1 / ((1 / (td[0] - 56)) + np.log(t[0] / td[0]) / 800) + 56
    lcl_x = -np.log(tlcl / t[0]) * cp / rd
    r0 = q[0] / (1 - q[0])

    def saturation_ratio(h, temp):
        return saturation_mixing_ratio(p[0] * np.exp(-h) * units.Pa, temp * units.K).m

    def derivative(h, temp):
        r = saturation_ratio(h, temp)
        return -(rd * temp + lv * r) / (cp + lv**2 * r * eps / (rd * temp**2))

    solution = solve_ivp(derivative, [lcl_x, x[-1]], [tlcl], dense_output=True, rtol=1e-9, atol=1e-9)
    assert solution.success

    def excess(h):
        if h <= lcl_x:
            parcel_t = t[0] * np.exp(-rd / cp * h)
            rp = r0
        else:
            parcel_t = solution.sol(h)[0]
            rp = saturation_ratio(h, parcel_t)
        env_t = np.interp(h, x, t)
        qe = np.interp(h, x, q)
        return parcel_t * (1 + rp / eps) / (1 + rp) - env_t * (1 + qe * (1 / eps - 1))

    dense = np.unique(np.r_[x, lcl_x, np.linspace(0, x[-1], 600)])
    roots = [brentq(excess, a, b) for a, b in zip(dense[:-1], dense[1:]) if excess(a) * excess(b) < 0]
    nodes = np.unique(np.r_[x[0], lcl_x, roots, x[-1]])
    buoyant = [(a, b) for a, b in zip(nodes[:-1], nodes[1:]) if a >= lcl_x and excess((a + b) / 2) > 0]
    pressure = lambda h: p[0] * np.exp(-h) / 100
    if not buoyant:
        return dict(lcl_hpa=pressure(lcl_x), lfc_hpa=None, el_hpa=None, cape_j_kg=0, cin_j_kg=0)
    first, last = buoyant[0][0], buoyant[-1][1]

    def area(a, b):
        return quad(excess, a, b, points=x[(x > a) & (x < b)], limit=200)[0] * rd

    cin = sum(area(a, b) for a, b in zip(nodes[:-1], nodes[1:]) if b <= first and excess((a+b)/2) < 0)
    return dict(lcl_hpa=pressure(lcl_x), lfc_hpa=pressure(first),
                el_hpa=None if last == x[-1] else pressure(last),
                cape_j_kg=sum(area(a, b) for a, b in buoyant), cin_j_kg=cin)


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        p, t, q, td = observed(Path(raw))
        print(raw, "n", len(p))
        print("WxAnalysis", parcel_diagnostics(p, t, q)["lowest_model_level"])
        print("Independent", independent(p, t, q, td))
