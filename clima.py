import numpy as np
import astro
from constants import (t0, l0, theta_0 as refugi_lat, refugi_lon, hour)

# Usarem la fórmula empírica de Kasten i Czeplak i les dades de nuvolositat de open-meteo
import requests
import pandas as pd


def simulacio_nuvols(rad, h=hour, anys_a_simular=1):

    r = requests.get("https://archive-api.open-meteo.com/v1/archive",
                    params={"latitude": np.degrees(refugi_lat), "longitude": np.degrees(refugi_lon),  
                            "start_date": f"{2025+1-anys_a_simular}-01-01",
                            "end_date": "2025-12-31",
                            "hourly": "cloud_cover",
                            "timezone": "UTC"},
                    timeout=60)
    r.raise_for_status()

    nuvols = pd.DataFrame(r.json()["hourly"])
    nuvols["time"] = pd.to_datetime(nuvols["time"])
    nuvols["f"] = 1 - 0.75 * (nuvols["cloud_cover"] / 100)**3.4

    # el 2027 no té 29 de febrer
    t = nuvols["time"].dt
    nuvols = nuvols[~((t.month == 2) & (t.day == 29))]

    escenaris = {any_: grup["f"].to_numpy() for any_, grup in nuvols.groupby(nuvols["time"].dt.year)}

    data_inici = pd.Timestamp("2027-01-01 00:00:00")
    hores = []
    for i in range(len(rad)):
        hores.append(data_inici + pd.to_timedelta(np.floor(i*h), unit="h"))

    print(hores)


if __name__ == "__main__":
    rad = np.genfromtxt("Resulats_rajos_sol.csv", delimiter=";")
    print(rad)