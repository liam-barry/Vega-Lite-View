import numpy as np
import pandas as pd
from matplotlib import cm
from colorspacious import cspace_convert

# Viridis (from matplotlib source in the link Sam gave)
viridis = cm.get_cmap('viridis', 256)(np.linspace(0, 1, 256))[:, :3]
pd.DataFrame(viridis, columns=['R','G','B']).to_csv('viridis_colormap.csv', index=False)

# Rainbow, custom per Homework instructions!!
X = np.linspace(0, 1, 256)
rainbow = np.stack([
    np.abs(2*X-1),
    np.sin(np.pi*X),
    np.cos(np.pi/2*X)
], axis=1)
pd.DataFrame(rainbow, columns=['R','G','B']).to_csv('rainbow_colormap.csv', index=False)

# Custom sequential example.
custom = np.stack([
    0.1 + 0.85*X**0.8,
    0.1 + 0.85*X**0.9,
    0.5 - 0.4*X**1.2
], axis=1).clip(0,1)
pd.DataFrame(custom, columns=['R','G','B']).to_csv('custom_colormap.csv', index=False)

def delta_e(colors):
    lab = cspace_convert(colors, "sRGB1", "CIELab")
    return np.linalg.norm(np.diff(lab, axis=0), axis=1) / (1/256), lab

def delta_l(lab):
    return np.abs(np.diff(lab[:,0])) / (1/256)

def to_deuteranopia(colors):
    return cspace_convert(
        colors, "sRGB1",
        {"name": "sRGB1+CVD", "cvd_type": "deuteranomaly", "severity": 100}
    )

csvs = {}
for name, arr in {"Viridis":viridis, "Rainbow":rainbow, "Custom":custom}.items():
    de, lab = delta_e(arr)
    de_deut, _ = delta_e(to_deuteranopia(arr))
    dl = delta_l(lab)
    csvs.setdefault('e', []).extend(zip(range(len(de)), [name]*len(de), de))
    csvs.setdefault('l', []).extend(zip(range(len(dl)), [name]*len(dl), dl))
    csvs.setdefault('ed', []).extend(zip(range(len(de_deut)), [name]*len(de_deut), de_deut))

pd.DataFrame(csvs['e'], columns=['Position','Colormap','Delta_E']).to_csv('delta_e_comparison.csv', index=False)
pd.DataFrame(csvs['l'], columns=['Position','Colormap','Delta_L']).to_csv('delta_l_comparison.csv', index=False)
pd.DataFrame(csvs['ed'], columns=['Position','Colormap','Delta_E_Deut']).to_csv('delta_e_deuteranopia.csv', index=False)
