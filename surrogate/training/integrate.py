import sys; sys.path.insert(0, "/path/to/1D_reactive_model/ml")
import numpy as np
from surrogate import KineticsSurrogate

model = KineticsSurrogate("increment_surrogate.pt", device="cuda")   # or "cpu"

# initial state: cell averages on a uniform grid
nx, ny, h = 200, 100, 500                     # cells and cell size (nm)
T = np.full((nx, ny), 300.0)
Y = np.zeros((3, nx, ny)); Y[0] = 1.0          # Y1, Y2, Y3
T[90:110, 40:60] = 1800.0                      # a hotspot

dt, t = 0.1, 0.0                               # ns
for step in range(200):
    T, Y = model.predict(T, Y, dt, h=h)        # h=(hx, hy) if the cells change shape
    t += dt
    print(f'running step {step}')
