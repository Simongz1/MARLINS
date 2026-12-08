import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

nhot= [100,200,300,400]
T_fields = []
areas = []
for hotspots in nhot:
    #read
    with np.load(f"../field_{hotspots}.npz") as data:
        print(data.files)
        T = data['T']
        area = data['burnt_area']
        T_fields.append(T)
        areas.append(area)

fig, ax = plt.subplots()

for i, area in enumerate(areas):
    print(f'drawing area {i}')
    ax.plot(area / (1000 * 500), label = f'area {i}')
ax.legend(frameon = False)
ax.set_xlabel('time (ns)')
ax.set_ylabel('$\lambda$')
plt.savefig('areas_NN.png', dpi = 350)
