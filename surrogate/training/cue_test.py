"""Which input sets the coarse front speed? Run a 1D front at f = 1 to steady state, then change one
input and measure the speed over the next steps: Y1 ahead of the front, burnt-side T, or both."""
import sys, numpy as np, torch
sys.path.insert(0, ".")
torch.set_num_threads(4)
from surrogate import KineticsSurrogate

def pos(Y, f, h):
    return float((Y[2] / f).sum()) * h

def run(model, T, Y, r, dt, n, h, f):
    p = [pos(Y, f, h)]
    for _ in range(n):
        T, Y = model.predict(T, Y, dt, h=h, rho=r)
        p.append(pos(Y, f, h))
    p = np.array(p)
    return T, Y, np.polyfit(np.arange(len(p))[n // 4:] * dt, p[n // 4:], 1)[0]

for name in ("v2", "v3"):
    model = KineticsSurrogate(f"../models/increment_surrogate_{name}.pt")
    for h, dt in ((1000.0, 2.0), (1000.0, 0.5), (4000.0, 5.0)):
        T0, rho, cells = 700.0, 0.9, 80
        r = torch.full((cells,), rho)
        T = torch.full((cells,), T0); Y = torch.zeros(3, cells); Y[0] = 1
        T[:2] = 3800; Y[0, :2] = 0; Y[2, :2] = 1
        n_cell = h / 115.0 / dt  # steps per cell at the f=1 speed
        T, Y, s_ref = run(model, T, Y, r, dt, int(25 * n_cell), h, 1.0)  # reach steady state
        Tb = float(T[:5].mean())
        out = [f"{name} h={h:g} dt={dt:g}: steady f=1 {s_ref:6.1f} m/s (burnt T {Tb:.0f})"]
        for label, y1, dT in (("Y1 ahead 0.75", 0.75, 0.0), ("burnt T -800 K", 1.0, -800.0), ("both", 0.75, -800.0)):
            T2, Y2 = T.clone(), Y.clone()
            ahead = Y2[2] < 0.01
            behind = Y2[2] > 0.99
            Y2[0, ahead] = y1
            T2[behind] += dT
            # measure as burnt length in units of the original reactive content (Y3 counts 1 per burnt cell)
            f_eff = torch.where(ahead, torch.tensor(y1), torch.tensor(1.0))
            p = [float((Y2[2] / f_eff).sum()) * h]
            for _ in range(int(8 * n_cell)):
                T2, Y2 = model.predict(T2, Y2, dt, h=h, rho=r)
                p.append(float((Y2[2] / f_eff).sum()) * h)
            p = np.array(p)
            k = len(p) // 4
            s = np.polyfit(np.arange(len(p))[k:] * dt, p[k:], 1)[0]
            out.append(f"{label}: {s / s_ref:5.2f}x")
        print("  ".join(out), flush=True)
