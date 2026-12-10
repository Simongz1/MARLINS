import sys, numpy as np, torch
sys.path.insert(0, ".")
torch.set_num_threads(4)
from surrogate import KineticsSurrogate
for name in ("v2", "v4"):
    m = KineticsSurrogate(f"../models/increment_surrogate_{name}.pt")
    for (T0, rho, f, h, dt) in ((400, 1.0, 0.7, 1000.0, 1.0), (400, 0.9, 0.75, 2000.0, 2.0), (550, 1.0, 0.7, 4000.0, 5.0)):
        n = 60
        T = torch.full((n,), float(T0)); Y = torch.zeros(3, n); Y[0] = f
        T[:2] = 3800; Y[0, :2] = 0; Y[2, :2] = f
        r = torch.full((n,), rho)
        out = []
        steps = int(12 * h / 50 / dt)
        for k in range(steps + 1):
            if k % (steps // 6) == 0:
                b = Y[2] / f
                front = int((b > 0.5).sum())
                out.append(f"t={k*dt:5.0f}ns burnt cells {front:2d} Tmax ahead {float(T[front:front+3].max()):5.0f} cell{front} Y3/f {float(b[front]):.2f}")
            T, Y = m.predict(T, Y, dt, h=h, rho=r)
        print(f"{name} T0={T0} rho={rho} f={f} h={h:g} dt={dt:g}")
        for o in out: print("   ", o)
