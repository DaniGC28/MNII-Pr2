import numpy as np
import astro
from constants import (t0, l0, theta_0 as refugi_lat, refugi_lon)

# Usarem la fórmula empírica de Kasten i Czeplak i les dades de nuvolositat de open-meteo
import requests
import pandas as pd

r = requests.get("https://archive-api.open-meteo.com/v1/archive",
                 params={"latitude": np.degrees(refugi_lat), "longitude": np.degrees(refugi_lon),  
                         "start_date": "2021-01-01",
                         "end_date": "2025-12-31",
                         "hourly": "cloud_cover",
                         "timezone": "UTC"},
                 timeout=60)
r.raise_for_status()

nuvols = pd.DataFrame(r.json()["hourly"])
# nuvols["time"] = pd.to_datetime(nuvols["time"])

print(nuvols)