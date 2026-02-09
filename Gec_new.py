import pandas as pd
import numpy as np
import time

OMEGA_E = 7.2921150e-5

a_e = 6378137.0
f_e = 1 / 298.257223563
b_e = a_e * (1 - f_e)
ecc2 = 1 - (b_e / a_e) ** 2

last_row = 0
first_write = True

def ecef_to_llh(pos):
    x, y, z = pos
    lon = np.arctan2(y, x)
    r = np.sqrt(x**2 + y**2)
    lat = np.arctan2(z, r * (1 - ecc2))

    for _ in range(5):
        N = a_e / np.sqrt(1 - ecc2 * np.sin(lat)**2)
        h = r / np.cos(lat) - N
        lat = np.arctan2(z, r * (1 - ecc2 * N / (N + h)))

    return np.degrees(lat), np.degrees(lon), h


print("Live conversion started...")

while True:
    log = pd.read_csv("output_data.csv")

    if len(log) <= last_row:
    	time.sleep(0.5)
        continue

    new = log.iloc[last_row:]
    last_row = len(log)

    x = new["Sf posx"].to_numpy()
    y = new["Sf posy"].to_numpy()
    z = new["Sf posz"].to_numpy()
    t = new["Cumulative_timestep"].to_numpy()

    theta = OMEGA_E * t

    x_ecef =  np.cos(theta)*x + np.sin(theta)*y
    y_ecef = -np.sin(theta)*x + np.cos(theta)*y
    z_ecef =  z

    lat, lon, h = [], [], []

    for xi, yi, zi in zip(x_ecef, y_ecef, z_ecef):
        la, lo, al = ecef_to_llh((xi, yi, zi))
        lat.append(la)
        lon.append(lo)
        h.append(al)

    out = pd.DataFrame({
        "Time": t,
        "Latitude (deg)": lat,
        "Longitude (deg)": lon,
        "Sea_Corrected_Altitude (m)": h
    })

    out.to_csv(
        "Gec_new.csv",
        mode="w" if first_write else "a",
        header=first_write,
        index=False
    )

    first_write = False
    time.sleep(0.5)
