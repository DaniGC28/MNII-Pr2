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

    escenaris = {any_: grup.set_index("time")["f"] for any_, grup in nuvols.groupby(nuvols["time"].dt.year)}

    data_inici = pd.Timestamp("2027-01-01 00:00:00")

    t_hores = np.floor(np.arange(len(rad)) * h / hour + 1e-6)
    t_hores = t_hores % 8760      
    hores = pd.Timestamp("2027-01-01") + pd.to_timedelta(t_hores, unit="h")

    resultats = {}
    for any, f in escenaris.items():
        f_sim = f.copy()

        # Traslladem les dates de l'any meteorològic al 2027
        f_sim.index = f_sim.index.map(
            lambda t: t.replace(year=2027)
        )

        factors = f_sim.reindex(hores)
        if factors.isna().any():
            raise ValueError("Falten dades meteorològiques per alguna hora de la simulació")
        

        resultats[any] = rad * factors.to_numpy()

    return resultats


if __name__ == "__main__":
    print("running from file")
    potencia = np.loadtxt("Potencia.csv", delimiter=";")

    resultat = simulacio_nuvols(potencia, anys_a_simular=15)
    print(resultat)